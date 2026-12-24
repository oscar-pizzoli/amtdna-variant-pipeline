"""
End-to-End Modular Ancient and Modern Mitochondrial DNA Analysis Pipeline Runner.

Orchestrates sequential execution of all 8 independent analytical blocks using src.modules:
1. Reference Genome Validation (src.modules.alignment.reference_manager)
2. Preprocessing & Discovery (src.modules.preprocessing)
3. Alignment & Deduplication (src.modules.alignment)
4. aDNA Damage Quantification & Rescaling (src.modules.damage)
5. Contamination Estimation & Gating (src.modules.contamination)
6. Dual-Stream Consensus & Heteroplasmy Calling (src.modules.consensus)
7. Phylogenetic Haplogrouping & Lineage Audit (src.modules.haplogrouping)
8. Forensic Synthesis & Root-of-Trust Packaging (src.modules.synthesis)
"""

from datetime import datetime, timezone
import json
import logging
import math
import os
from pathlib import Path
import re
import shutil
import sys
import time
from typing import Any, Dict, List, Optional, Tuple, Union
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]

# Module Imports (replacing legacy src.steps)
from src.modules.alignment.models import (
    AlignerType,
    AlignmentFilterPolicy,
    AlignmentMetrics,
    AlignmentOutputs,
    AlignmentResult,
    AlignmentStatus,
    DedupMode,
    MultiMappingPolicy,
    MultiMappingStrategy,
    ReferenceInfo,
)
from src.modules.alignment.reference_manager import ReferenceManager, ReferenceManagerError
from src.modules.alignment.orchestrator import AlignmentOrchestrator
from src.modules.preprocessing.discovery import SampleDiscoveryEngine
from src.modules.preprocessing.trimmer import PreprocessingEngine
from src.modules.preprocessing.orchestrator import PreprocessingOrchestrator
from src.modules.preprocessing.models import (
    DataType,
    OutputProfile,
    SampleRecord,
    ValidationStatus,
)
from src.modules.damage.models import (
    AuthenticationVerdict,
    DamagePolicy,
    DamageResult,
    LibraryTreatment,
)
from src.modules.damage.orchestrator import DamageOrchestrator
from src.modules.contamination.batch_runner import (
    ContaminationBatchRunner,
    ResourceAllocation,
)
from src.modules.contamination.models import (
    ContaminationCategory,
    ContaminationInputContext,
    ContaminationMethod,
    ContaminationOutputFiles,
    ContaminationPolicy,
    ContaminationResult,
    EstimationConfidence,
    ModelQualityDiagnostics,
)
from src.modules.contamination.orchestrator import ContaminationOrchestrator
from src.modules.contamination.qc_evaluator import ContaminationQCValidator
from src.modules.contamination.dissent_engine import DissentEngine
from src.modules.consensus.enums import GatingAction
from src.modules.consensus.models import ConsensusPolicy, ConsensusQC
from src.modules.consensus.orchestrator import ConsensusOrchestrator
from src.modules.haplogrouping.enums import (
    ContaminantAffinity,
    HaplogroupStatus,
    OverallValidationStatus,
)
from src.modules.haplogrouping.models import Block7Contract
from src.modules.haplogrouping.orchestrator import HaplogroupOrchestrator
from src.modules.synthesis.models import SampleMasterRecord
from src.modules.synthesis.orchestrator import SynthesisOrchestrator

from src.utils import (
    calculate_sha256,
    compute_composite_hash,
    compute_sample_input_hash,
    extract_input_paths,
    load_pipeline_config,
    PipelineConfig,
    resolve_path,
)
from src.pipeline.stage_tracker import StageTracker

logger = logging.getLogger("mtDNA_Pipeline.Runner")


class PipelineExecutionError(Exception):
    """Raised when an unrecoverable failure occurs in pipeline execution."""
    pass


class EndToEndPipelineRunner:
    """Master orchestrator executing the 8 modular pipeline analytical blocks."""

    project_root: Path = PROJECT_ROOT

    def __init__(
        self,
        config_path: Optional[Path] = None,
        cpu_fraction_override: Optional[float] = None,
        host_cores_override: Optional[int] = None,
        data_type_override: Optional[str] = None,
        cache_mode_override: Optional[str] = None,
    ) -> None:
        self.project_root: Path = PROJECT_ROOT
        self.config_path = config_path or (PROJECT_ROOT / "config" / "default_config.yaml")
        with open(self.config_path, "r", encoding="utf-8") as f:
            self.config = yaml.safe_load(f) or {}

        self.pipeline_config = PipelineConfig.from_yaml(self.config_path)

        # Configuration sections
        self.ref_cfg = self.config.get("reference", {})
        self.input_cfg = self.config.get("input", {})
        self.prep_cfg = self.config.get("preprocessing", {})
        self.aln_cfg = self.config.get("alignment", {})
        self.dedup_cfg = self.config.get("deduplication", {})
        self.filter_cfg = self.config.get("filtering", {})
        self.damage_cfg = self.config.get("damage", {})
        self.contam_cfg = self.config.get("contamination", {})
        self.cons_cfg = self.config.get("consensus", {})
        self.synth_cfg = self.config.get("synthesis", {})
        self.res_cfg = self.config.get("resources", {})
        self.out_cfg = self.config.get("output", {})

        # Override data format from CLI or fallback to YAML
        raw_type = data_type_override or self.input_cfg.get("data_type", "FASTQ")
        self.data_type = str(raw_type).upper()

        # Cache handling policy from YAML ('prompt', 'reuse', or 'overwrite')
        raw_cache_mode = cache_mode_override or self.out_cfg.get("cache_mode", "prompt")
        self.cache_mode = str(raw_cache_mode).lower()
        self.force_recompute: bool = (self.cache_mode == "overwrite")

        # Operational workspace vs final release deliverables
        self.results_dir = resolve_path(self.out_cfg.get("results_dir", "results"), PROJECT_ROOT / "results")
        self.operational_files_dir = resolve_path(
            self.out_cfg.get("operational_files_dir", "operational_files"),
            PROJECT_ROOT / "operational_files",
        )
        self.logs_dir = self.operational_files_dir / "logs"
        self.cache_dir = self.operational_files_dir / "cache"

        self.results_dir.mkdir(parents=True, exist_ok=True)
        self.operational_files_dir.mkdir(parents=True, exist_ok=True)
        self.logs_dir.mkdir(parents=True, exist_ok=True)
        self.cache_dir.mkdir(parents=True, exist_ok=True)

        # CPU resource allocation
        self.cpu_fraction = cpu_fraction_override or float(self.res_cfg.get("cpu_budget_fraction", 0.50))
        self.host_cores = host_cores_override or self.res_cfg.get("host_cores_override")

        self.resource_alloc = ContaminationBatchRunner.calculate_resource_allocation(
            threads_per_sample=int(self.contam_cfg.get("schmutzi", {}).get("threads", 4)),
            cpu_budget_fraction=self.cpu_fraction,
            host_cores_override=self.host_cores,
        )

        self.alignment_threads = int(self.aln_cfg.get("threads", self.resource_alloc.threads_per_schmutzi_instance))

        # Reference setup
        self.ref_fasta_path = resolve_path(self.ref_cfg.get("fasta_path"), PROJECT_ROOT / "data" / "reference" / "rCRS.fasta")
        self.expected_contig = self.ref_cfg.get("expected_contig", "NC_012920.1")
        self.expected_length = int(self.ref_cfg.get("expected_length", 16569))
        self.reference_info: Optional[ReferenceInfo] = None
        self.ref_sha256: str = ""

    def _resolve_path(self, path_str: Optional[str], default: Path) -> Path:
        return resolve_path(path_str, default)

    # --------------------------------------------------------------------------
    # Cache Policy Handling
    # --------------------------------------------------------------------------
    def handle_cache_policy(
        self,
        cache_mode: str = "prompt",
        target_sample_ids: Optional[List[str]] = None,
        target_sample_hashes: Optional[Dict[str, str]] = None,
    ) -> str:
        """Enforces cache policy ('prompt', 'reuse', or 'overwrite')."""
        detected_cache = StageTracker.inspect_operational_cache(
            self.operational_files_dir,
            target_sample_ids=target_sample_ids,
            target_sample_hashes=target_sample_hashes,
        )

        mode = str(cache_mode or "prompt").lower()

        if not detected_cache:
            logger.info("No pre-existing cache artifacts detected in operational_files/.")
            if mode == "overwrite":
                self.force_recompute = True
                return "overwrite"
            self.force_recompute = False
            return "reuse"

        if mode == "overwrite":
            logger.info(
                "Cache policy set to OVERWRITE: all stages will be recomputed fresh "
                "without deleting existing cache deliverables beforehand."
            )
            self.force_recompute = True
            return "overwrite"

        if mode == "reuse":
            logger.info(f"Cache policy set to REUSE: retaining cached artifacts for {len(detected_cache)} sample(s).")
            self.force_recompute = False
            return "reuse"

        if not sys.stdin.isatty():
            logger.info(f"Non-interactive terminal detected with {len(detected_cache)} cached sample(s); defaulting to REUSE.")
            self.force_recompute = False
            return "reuse"

        print("\n┌── ⚠️  Cached Stages Detected ────────────────────────────────┐")
        print(f"│ Location: {self.operational_files_dir}")
        for s_id, stages in detected_cache.items():
            stages_str = ", ".join(stages)
            h_suffix = ""
            if target_sample_hashes and s_id in target_sample_hashes:
                h_suffix = f" [{target_sample_hashes[s_id][:8]}]"
            print(f"│ • {s_id}{h_suffix}: [{stages_str}]")
        print("├── Options ───────────────────────────────────────────────────┤")
        print("│ [1] Reuse cache (Default)       [2] Overwrite cache          │")
        print("└──────────────────────────────────────────────────────────────┘")

        while True:
            try:
                user_choice = input("Select option [1/2] (Enter for 1): ").strip().lower()
            except EOFError:
                user_choice = "1"
            except KeyboardInterrupt:
                print("\nExecution aborted by user.")
                sys.exit(0)

            if user_choice in ("", "1", "reuse", "r", "u"):
                logger.info("User selected: REUSE existing cache.")
                self.force_recompute = False
                return "reuse"
            elif user_choice in ("2", "overwrite", "o", "purge", "p"):
                logger.info(
                    "User selected: OVERWRITE cache. Stages will be recomputed fresh "
                    "without upfront cache deletion."
                )
                self.force_recompute = True
                return "overwrite"
            else:
                print("Invalid choice. Please enter 1 (Reuse) or 2 (Overwrite). Press Ctrl+C to abort.")

    # --------------------------------------------------------------------------
    # Block Invocations (Direct Module Delegation)
    # --------------------------------------------------------------------------
    def validate_reference(self) -> ReferenceInfo:
        """Block 1: Reference Genome Validation."""
        logger.info("=" * 80)
        logger.info("▶ BLOCK 1: REFERENCE GENOME VALIDATION")
        logger.info("=" * 80)

        res = ReferenceManager.prepare_and_validate_reference(
            fasta_path=self.ref_fasta_path,
            expected_contig=self.expected_contig,
            strict_contig=True,
            expected_length=self.expected_length,
            allow_n=True,
            auto_index=self.ref_cfg.get("auto_index", True),
            log_dir=self.logs_dir / "reference",
        )

        if not res.is_valid:
            raise RuntimeError(f"Reference validation failed: {res.errors}")

        logger.info(
            f"✅ Reference verified: {res.reference_info.fasta_path.name} "
            f"({res.reference_info.contig_name}, {res.reference_info.length_bp} bp) "
            f"[SHA256: {res.reference_info.file_sha256[:12]}...]"
        )
        self.reference_info = res.reference_info
        self.ref_sha256 = self.reference_info.file_sha256 or calculate_sha256(self.ref_fasta_path)
        return self.reference_info

    def run_preprocessing_for_samples(
        self,
        raw_samples: List[SampleRecord],
    ) -> List[SampleRecord]:
        """Block 2: Preprocessing execution with StageTracker caching and contract emission."""
        processed_samples: List[SampleRecord] = []
        prep_cfg = self.prep_cfg

        for sample in raw_samples:
            s_id = sample.sample_id
            legacy_dir = self.operational_files_dir / "alignment" / s_id
            raw_paths = extract_input_paths(sample.inputs)
            s_hash = sample.inputs.sample_hash or compute_sample_input_hash(raw_paths)

            tracker = StageTracker.load_or_create(
                self.cache_dir,
                s_id,
                legacy_dir=legacy_dir,
                sample_hash=s_hash,
                force_recompute=self.force_recompute,
            )

            expected_settings = legacy_dir / "trimmed" / f"{s_id}.settings"
            base_prefix = legacy_dir / "trimmed" / s_id

            raw_input_meta = [(str(p), p.stat().st_size, p.stat().st_mtime) for p in raw_paths]
            prep_composite_hash = compute_composite_hash(prep_cfg, s_hash, raw_input_meta)

            is_paired = sample.inputs.is_paired

            if tracker.is_stage_valid("PREPROCESSING", [expected_settings], prep_composite_hash):
                processed, warnings, errors = PreprocessingEngine._locate_and_verify_outputs(
                    base_prefix=base_prefix,
                    is_paired=is_paired,
                    collapse_reads=bool(prep_cfg.get("collapse_reads", True)),
                    run_started_ts=0.0,
                    integrity_mode=self.pipeline_config.integrity_mode,
                )
                if not errors and processed.output_profile.value != "EMPTY":
                    logger.info(f"[{s_id}] Stage PREPROCESSING cached -> Profile: {processed.output_profile.value}")
                    sample.processed_reads = processed
                    sample.validation.status = ValidationStatus.PASS
                    if expected_settings.is_file():
                        sample.metrics = PreprocessingEngine.parse_adapterremoval_settings(
                            settings_file=expected_settings,
                            is_paired=is_paired,
                            warnings_list=sample.validation.warnings,
                        )
                        active_b2_outs = [
                            f for f in [
                                processed.merged_fastq,
                                processed.paired_r1_fastq,
                                processed.paired_r2_fastq,
                                processed.singleton_fastq,
                            ]
                            if f and f.is_file()
                        ]
                        gc_p, q20, q30, s_len = PreprocessingEngine.compute_post_trimming_qc(
                            active_b2_outs, quality_base=33, sample_reads=25000
                        )
                        sample.metrics.gc_content_pct = gc_p
                        sample.metrics.q20_rate_post = q20
                        sample.metrics.q30_rate_post = q30
                        if sample.metrics.mean_read_length_post is None:
                            sample.metrics.mean_read_length_post = s_len
                    self._ensure_block2_contract(s_id, sample)
                    processed_samples.append(sample)
                    continue

            t0 = time.perf_counter()
            processed_sample = PreprocessingEngine.process_sample(
                sample=sample,
                config=self.pipeline_config,
            )

            tracker.mark_success(
                "PREPROCESSING",
                time.perf_counter() - t0,
                {"settings": expected_settings},
                composite_hash=prep_composite_hash,
                metadata={"sample_hash": s_hash},
            )
            self._ensure_block2_contract(s_id, processed_sample, force_overwrite=True)
            processed_samples.append(processed_sample)

        logger.info(f"✅ Block 2 complete for {len(processed_samples)} sample(s).")
        return processed_samples

    def _ensure_block2_contract(
        self,
        sample_id: str,
        sample: SampleRecord,
        force_overwrite: bool = False,
    ) -> Path:
        """Serializes the Block 2 Contract (block2_contract.json)."""
        prep_dir = self.operational_files_dir / "preprocessing" / sample_id
        prep_dir.mkdir(parents=True, exist_ok=True)
        contract_path = prep_dir / f"{sample_id}.block2_contract.json"

        if not force_overwrite and contract_path.is_file() and contract_path.stat().st_size > 0:
            return contract_path

        pr = sample.processed_reads
        m = sample.metrics
        raw_reads = getattr(sample.inputs, "raw_reads_total", None) or (m.raw_total_reads if m else None)
        retained = getattr(pr, "retained_reads_total", None) or (m.surviving_original_reads if m else None)
        retention_frac = getattr(pr, "retention_fraction", None) or ((retained / raw_reads) if (raw_reads and retained and raw_reads > 0) else None)
        collapsed_frac = getattr(pr, "collapsed_fraction", None) or (m.merged_fraction_raw if m else None)
        out_prof = getattr(pr.output_profile, "value", str(pr.output_profile)) if pr and hasattr(pr, "output_profile") else "UNKNOWN"

        contract_data = {
            "sample_id": sample_id,
            "raw_reads_total": raw_reads,
            "clean_reads_total": retained,
            "retained_reads_total": retained,
            "retention_fraction": round(retention_frac, 4) if retention_frac is not None else None,
            "collapsed_fraction": round(collapsed_frac, 4) if collapsed_frac is not None else None,
            "output_profile": out_prof,
            "adapter_trimmed_reads_pct": getattr(m, "adapter_trimmed_reads_pct", None) if m else None,
            "q20_rate_post": getattr(m, "q20_rate_post", None) if m else None,
            "q30_rate_post": getattr(m, "q30_rate_post", None) if m else None,
            "gc_content_pct": getattr(m, "gc_content_pct", None) if m else None,
            "mean_read_length_pre": getattr(m, "mean_read_length_pre", None) if m else None,
            "mean_read_length_post": getattr(m, "mean_read_length_post", None) if m else None,
            "execution_time_seconds": 0.0,
        }

        with open(contract_path, "w", encoding="utf-8") as f:
            json.dump(contract_data, f, indent=2)
        return contract_path

    def run_alignment(self, sample: SampleRecord) -> AlignmentResult:
        """Block 3: BWA Alignment & Deduplication."""
        s_id = sample.sample_id
        legacy_dir = self.operational_files_dir / "alignment" / s_id
        s_hash = getattr(sample.inputs, "sample_hash", None)
        tracker = StageTracker.load_or_create(
            self.cache_dir,
            s_id,
            legacy_dir=legacy_dir,
            sample_hash=s_hash,
            force_recompute=self.force_recompute,
        )

        dedup_bam = legacy_dir / f"{s_id}.filtered.dedup.bam"
        b3_contract_json = legacy_dir / f"{s_id}.block3_contract.json"

        paths: List[Path] = []
        if hasattr(sample, "get_processed_paths"):
            paths = sample.get_processed_paths()
        else:
            if getattr(sample, "processed_reads", None):
                for p in (
                    getattr(sample.processed_reads, "merged_fastq", None),
                    getattr(sample.processed_reads, "singleton_fastq", None),
                    getattr(sample.processed_reads, "paired_r1_fastq", None),
                    getattr(sample.processed_reads, "paired_r2_fastq", None),
                ):
                    if p:
                        p_obj = Path(p)
                        if p_obj.is_file():
                            paths.append(p_obj)
            if not paths and getattr(sample, "inputs", None):
                for p in (
                    getattr(sample.inputs, "bam_path", None),
                    getattr(sample.inputs, "r1_path", None),
                    getattr(sample.inputs, "r2_path", None),
                ):
                    if p:
                        p_obj = Path(p)
                        if p_obj.is_file():
                            paths.append(p_obj)

        processed_input_meta = [(str(p), p.stat().st_size, p.stat().st_mtime) for p in paths if p.is_file()]
        aln_composite_hash = compute_composite_hash(
            self.aln_cfg,
            self.dedup_cfg,
            self.filter_cfg,
            self.reference_info.file_sha256,
            processed_input_meta,
        )

        if tracker.is_stage_valid("ALIGN_AND_DEDUP", [dedup_bam, b3_contract_json], aln_composite_hash):
            logger.info(f"[{s_id}] Stage ALIGN_AND_DEDUP cached -> Reusing {dedup_bam.name}")
            return AlignmentResult(
                sample_id=s_id,
                status=AlignmentStatus.PASS,
                outputs=AlignmentOutputs(dedup_bam=dedup_bam, filtered_bam=dedup_bam),
            )

        t0 = time.perf_counter()
        multimapping_policy = MultiMappingPolicy(
            min_mapq=int(self.filter_cfg.get("multimapping", {}).get("min_mapq", 30)),
            filter_unmapped=bool(self.filter_cfg.get("multimapping", {}).get("filter_unmapped", True)),
            filter_secondary=bool(self.filter_cfg.get("multimapping", {}).get("filter_secondary", True)),
            filter_supplementary=bool(self.filter_cfg.get("multimapping", {}).get("filter_supplementary", True)),
        )
        filter_policy = AlignmentFilterPolicy(
            multimapping=multimapping_policy,
            dedup_mode=DedupMode(self.dedup_cfg.get("mode", "both")),
            min_mean_depth=float(self.filter_cfg.get("thresholds", {}).get("min_mean_depth", 3.0)),
            min_breadth_3x_fraction=float(self.filter_cfg.get("thresholds", {}).get("min_breadth_3x_fraction", 0.80)),
            max_duplication_rate_fraction=float(self.filter_cfg.get("thresholds", {}).get("max_duplication_rate_fraction", 0.85)),
            min_mapping_rate_pct=float(self.filter_cfg.get("thresholds", {}).get("min_mapping_rate_pct", 0.10)),
        )

        aln_res = AlignmentOrchestrator.run_sample_alignment(
            sample=sample,
            reference_info=self.reference_info,
            output_dir=self.operational_files_dir / "alignment",
            log_dir=self.logs_dir / "alignment",
            threads=self.alignment_threads,
            policy=filter_policy,
            seed_length=int(self.aln_cfg.get("bwa_aln", {}).get("seed_length", 1000)),
            max_diff=float(self.aln_cfg.get("bwa_aln", {}).get("max_diff", 0.01)),
            max_gap_opens=int(self.aln_cfg.get("bwa_aln", {}).get("max_gap_opens", 2)),
        )

        target_bam = (
            (aln_res.outputs.dedup_bam if aln_res.outputs and aln_res.outputs.dedup_bam and aln_res.outputs.dedup_bam.is_file() else None)
            or (aln_res.outputs.filtered_bam if aln_res.outputs and aln_res.outputs.filtered_bam and aln_res.outputs.filtered_bam.is_file() else None)
            or dedup_bam
        )

        meta = {}
        if aln_res.metrics:
            m = aln_res.metrics
            cov = getattr(m, "coverage", None)
            dedup = getattr(m, "dedup_metrics", None)
            meta.update({
                "mean_depth": round(cov.mean_depth_post_dedup, 2) if cov else None,
                "coverage_breadth_1x": round(cov.breadth_1x_pct / 100.0, 4) if cov else None,
                "coverage_breadth_3x": round(cov.breadth_3x_pct / 100.0, 4) if cov else None,
                "coverage_breadth_5x": round(cov.breadth_5x_pct / 100.0, 4) if cov else None,
                "coverage_breadth_10x": round(cov.breadth_10x_pct / 100.0, 4) if cov else None,
                "duplication_rate": dedup.duplication_rate_reads if dedup else None,
                "mapped_reads_mt": m.retained_filtered_reads,
            })

        tracker.mark_success(
            "ALIGN_AND_DEDUP",
            time.perf_counter() - t0,
            {"filtered_bam": target_bam},
            composite_hash=aln_composite_hash,
            metadata=meta,
        )
        self._ensure_block3_contract(s_id, aln_res, force_overwrite=True)
        return aln_res

    def _ensure_block3_contract(
        self,
        sample_id: str,
        aln_res: AlignmentResult,
        force_overwrite: bool = False,
    ) -> Path:
        """Serializes the Block 3 Contract (block3_contract.json)."""
        aln_dir = self.operational_files_dir / "alignment" / sample_id
        aln_dir.mkdir(parents=True, exist_ok=True)
        contract_path = aln_dir / f"{sample_id}.block3_contract.json"

        if not force_overwrite and contract_path.is_file() and contract_path.stat().st_size > 0:
            return contract_path

        m = aln_res.metrics
        cov = getattr(m, "coverage", None) if m else None
        dedup = getattr(m, "dedup_metrics", None) if m else None

        mean_d = getattr(cov, "mean_depth_post_dedup", None) if cov else getattr(m, "mean_depth", None)
        b1x = (cov.breadth_1x_pct / 100.0) if cov and getattr(cov, "breadth_1x_pct", None) is not None else getattr(m, "coverage_breadth_1x", None)
        b3x = (cov.breadth_3x_pct / 100.0) if cov and getattr(cov, "breadth_3x_pct", None) is not None else getattr(m, "coverage_breadth_3x", None)
        b5x = (cov.breadth_5x_pct / 100.0) if cov and getattr(cov, "breadth_5x_pct", None) is not None else getattr(m, "coverage_breadth_5x", None)
        b10x = (cov.breadth_10x_pct / 100.0) if cov and getattr(cov, "breadth_10x_pct", None) is not None else getattr(m, "coverage_breadth_10x", None)
        dup_r = getattr(dedup, "duplication_rate_reads", None) if dedup else getattr(m, "duplication_rate", None)
        mapped_mt = getattr(m, "retained_filtered_reads", None) or getattr(m, "mapped_reads_raw", None) or getattr(m, "mapped_reads_mt", None)

        contract_data = {
            "sample_id": sample_id,
            "mapped_reads_mt": mapped_mt,
            "endogenous_dna_fraction": getattr(m, "endogenous_dna_fraction", None),
            "mean_depth": round(mean_d, 2) if mean_d is not None else None,
            "coverage_breadth_1x": round(b1x, 4) if b1x is not None else None,
            "coverage_breadth_3x": round(b3x, 4) if b3x is not None else None,
            "coverage_breadth_5x": round(b5x, 4) if b5x is not None else None,
            "coverage_breadth_10x": round(b10x, 4) if b10x is not None else None,
            "duplication_rate": round(dup_r, 4) if dup_r is not None else None,
            "execution_time_seconds": 0.0,
        }

        with open(contract_path, "w", encoding="utf-8") as f:
            json.dump(contract_data, f, indent=2)
        return contract_path

    def run_damage(self, sample_id: str, aln_res: AlignmentResult) -> Tuple[DamageResult, Path]:
        """Block 4: Damage Quantification & Rescaling."""
        legacy_dir = self.operational_files_dir / "alignment" / sample_id
        tracker = StageTracker.load_or_create(
            self.cache_dir,
            sample_id,
            legacy_dir=legacy_dir,
            force_recompute=self.force_recompute,
        )

        input_bam = (
            (aln_res.outputs.dedup_bam if aln_res.outputs and aln_res.outputs.dedup_bam and aln_res.outputs.dedup_bam.is_file() else None)
            or (aln_res.outputs.filtered_bam if aln_res.outputs and aln_res.outputs.filtered_bam and aln_res.outputs.filtered_bam.is_file() else None)
            or (legacy_dir / f"{sample_id}.filtered.dedup.bam")
        )

        b4_contract_json = self.operational_files_dir / "damage" / sample_id / f"{sample_id}.block4_contract.json"
        damage_json = self.operational_files_dir / "damage" / sample_id / f"{sample_id}.damage.json"
        damage_model_json = self.operational_files_dir / "damage" / sample_id / f"{sample_id}.damage_model.json"

        input_bam_sha = calculate_sha256(input_bam)
        damage_composite_hash = compute_composite_hash(
            self.damage_cfg,
            self.reference_info.file_sha256,
            input_bam_sha,
        )

        active_cache_json = damage_json if damage_json.is_file() else damage_model_json
        if tracker.is_stage_valid("DAMAGE_AUTHENTICATION", [active_cache_json, b4_contract_json], damage_composite_hash):
            logger.info(f"[{sample_id}] Stage DAMAGE_AUTHENTICATION cached -> Reusing {b4_contract_json.name}")
            with open(active_cache_json, "r", encoding="utf-8") as f:
                dam_res = DamageResult.from_dict(json.load(f))
            return dam_res, b4_contract_json

        t0 = time.perf_counter()
        raw_treatment = self.damage_cfg.get("library_treatment", "NONE")
        try:
            damage_lib_treatment = LibraryTreatment(raw_treatment)
        except ValueError:
            damage_lib_treatment = LibraryTreatment.NONE

        damage_policy = DamagePolicy(
            library_treatment=damage_lib_treatment,
            enable_rescaling=bool(self.damage_cfg.get("enable_rescaling", True)),
            enable_pmd_scoring=bool(self.damage_cfg.get("enable_pmd_scoring", True)),
            enable_pmd_filtering=bool(self.damage_cfg.get("enable_pmd_filtering", False)),
            pmd_threshold=float(self.damage_cfg.get("pmd_threshold", 3.0)),
        )

        dam_res = DamageOrchestrator.run_sample_damage_pipeline(
            sample_id=sample_id,
            reference_info=self.reference_info,
            output_dir=self.operational_files_dir / "damage",
            log_dir=self.logs_dir / "damage",
            policy=damage_policy,
            dedup_bam=input_bam,
            markdup_bam=aln_res.outputs.markdup_bam if aln_res.outputs else None,
            threads=self.alignment_threads,
        )

        self._ensure_block4_contract(
            b4_contract_json, sample_id, dam_res, input_bam, self.reference_info.file_sha256, force_overwrite=True
        )

        target_model_file = damage_json if damage_json.is_file() else (dam_res.outputs.damage_model_json or damage_model_json)
        tracker.mark_success(
            "DAMAGE_AUTHENTICATION",
            time.perf_counter() - t0,
            {"damage_json": target_model_file, "b4_contract": b4_contract_json},
            composite_hash=damage_composite_hash,
        )
        return dam_res, b4_contract_json

    def _ensure_block4_contract(
        self,
        contract_path: Path,
        sample_id: str,
        dam_res: DamageResult,
        input_bam: Path,
        ref_sha256: str,
        force_overwrite: bool = False,
    ) -> None:
        """Serializes the Block 4 Contract (block4_contract.json)."""
        contract_path.parent.mkdir(parents=True, exist_ok=True)
        if not force_overwrite and contract_path.is_file() and contract_path.stat().st_size > 0:
            return

        rescaling_performed = False
        rescaled_bam_str = None
        cand_rescaled = getattr(dam_res, "rescaled_bam", None)
        if not cand_rescaled and getattr(dam_res, "outputs", None):
            cand_rescaled = getattr(dam_res.outputs, "rescaled_bam", None)

        if cand_rescaled and Path(cand_rescaled).is_file():
            rescaling_performed = True
            rescaled_bam_str = str(cand_rescaled)

        auth_status = "AUTHENTICITY_UNSUPPORTED"
        prof = dam_res.profile
        if prof and prof.authentication_verdict:
            auth_status = prof.authentication_verdict.value

        rescaled_sha = calculate_sha256(rescaled_bam_str) if (rescaling_performed and rescaled_bam_str) else None
        filtered_sha = calculate_sha256(input_bam) if (input_bam and Path(input_bam).is_file()) else ""

        fl_med = prof.fragment_length.median_length if prof else None
        fl_mean = prof.fragment_length.mean_length if prof else None
        pmd_ge3 = prof.pmd_metrics.fraction_pmd_ge_3 if (prof and prof.pmd_metrics) else None
        c1 = prof.terminal_damage.c_to_t_5p_pos1 if prof else None
        g1 = prof.terminal_damage.g_to_a_3p_pos1 if prof else None

        contract_data = {
            "sample_id": sample_id,
            "authentication_status": auth_status,
            "rescaling_performed": rescaling_performed,
            "rescaled_bam": rescaled_bam_str,
            "rescaled_bam_sha256": rescaled_sha,
            "filtered_dedup_bam": str(input_bam),
            "filtered_dedup_bam_sha256": filtered_sha,
            "damage_model_id": getattr(dam_res, "damage_model_id", "model_ancient_v1"),
            "library_treatment": dam_res.policy.library_treatment.value if dam_res.policy else "NONE",
            "reference_sha256": ref_sha256,
            "median_fragment_length": round(fl_med, 1) if fl_med is not None else None,
            "mean_fragment_length": round(fl_mean, 1) if fl_mean is not None else None,
            "pmd_fraction_ge_3": round(pmd_ge3, 4) if pmd_ge3 is not None else None,
            "c_to_t_5p_rate_pos1": round(c1, 4) if c1 is not None else None,
            "g_to_a_3p_rate_pos1": round(g1, 4) if g1 is not None else None,
        }

        with open(contract_path, "w", encoding="utf-8") as f:
            json.dump(contract_data, f, indent=2)

    @staticmethod
    def extract_damage_verdict(dam_res: DamageResult, b4_contract_path: Path) -> str:
        """Extracts authenticity verdict prioritizing formal contract fallback."""
        verdict = "AUTHENTICITY_UNSUPPORTED"
        if dam_res.profile and dam_res.profile.authentication_verdict:
            verdict = dam_res.profile.authentication_verdict.value

        if verdict.upper() in ("INCONCLUSIVE", "AUTHENTICITY_UNSUPPORTED", "PASS", "WARN") and b4_contract_path.is_file():
            try:
                with open(b4_contract_path, "r", encoding="utf-8") as f:
                    c_data = json.load(f)
                    c_status = c_data.get("authentication_status")
                    if c_status:
                        verdict = str(c_status)
            except Exception:
                pass
        return verdict

    def run_contamination_and_report(
        self,
        unrescaled_bams: List[Tuple[str, Path, bool]],
    ) -> Tuple[Path, Path]:
        """Block 5: Two-Tier Contamination Estimation & Cohort Summary."""
        logger.info("=" * 80)
        logger.info("▶ BLOCK 5: TWO-TIER CONTAMINATION ESTIMATION & GATING")
        logger.info("=" * 80)

        contam_dir = self.operational_files_dir / "contamination"
        contam_dir.mkdir(parents=True, exist_ok=True)
        samples_to_run: List[Tuple[str, Path, bool]] = []

        for s_id, bam_path, is_ancient in unrescaled_bams:
            legacy_dir = self.operational_files_dir / "alignment" / s_id
            tracker = StageTracker.load_or_create(
                self.cache_dir,
                s_id,
                legacy_dir=legacy_dir,
                force_recompute=self.force_recompute,
            )
            b5_contract_path = contam_dir / s_id / f"{s_id}.block5_contract.json"
            bam_sha256 = calculate_sha256(bam_path)

            b5_composite_hash = compute_composite_hash(
                self.contam_cfg,
                self.reference_info.file_sha256,
                bam_sha256,
                is_ancient,
            )

            if tracker.is_stage_valid("CONTAMINATION_ESTIMATION", [b5_contract_path], b5_composite_hash):
                logger.info(f"[{s_id}] Stage CONTAMINATION_ESTIMATION cached -> Reusing {b5_contract_path.name}")
                continue

            samples_to_run.append((s_id, bam_path, is_ancient))

        if samples_to_run:
            logger.info(f"[*] Executing contamination estimation for {len(samples_to_run)} sample(s)...")
            for s_id, bam_path, is_ancient in samples_to_run:
                t0 = time.perf_counter()
                res = self._estimate_sample_contamination(s_id, bam_path, is_ancient, contam_dir)
                elapsed = time.perf_counter() - t0

                s_dir = self.operational_files_dir / "alignment" / s_id
                t = StageTracker.load_or_create(
                    self.cache_dir,
                    s_id,
                    legacy_dir=s_dir,
                    force_recompute=self.force_recompute,
                )
                contract_path = contam_dir / s_id / f"{s_id}.block5_contract.json"
                target_bam_sha = calculate_sha256(bam_path)

                self._ensure_block5_contract(
                    contract_path, res, self.reference_info.file_sha256, input_bam_sha256=target_bam_sha, force_overwrite=True
                )
                comp_hash = compute_composite_hash(
                    self.contam_cfg,
                    self.reference_info.file_sha256,
                    target_bam_sha,
                    is_ancient,
                )
                t.mark_success("CONTAMINATION_ESTIMATION", elapsed, {"contract": contract_path}, comp_hash)

        return self._export_contamination_cohort_summary(unrescaled_bams, contam_dir)

    def _estimate_sample_contamination(
        self,
        sample_id: str,
        input_bam: Path,
        is_ancient: bool,
        output_dir: Path,
    ) -> ContaminationResult:
        """Executes contamination estimation: DissentEngine for modern, Schmutzi/Dissent for ancient."""
        sample_out = output_dir / sample_id
        sample_log = self.logs_dir / "contamination" / sample_id
        sample_out.mkdir(parents=True, exist_ok=True)
        sample_log.mkdir(parents=True, exist_ok=True)

        threads = self.resource_alloc.threads_per_schmutzi_instance
        configured_db = self.contam_cfg.get("schmutzi", {}).get("database_path", "data/reference/schmutzi_db/197")
        db_path = resolve_path(configured_db, self.project_root / "data" / "reference" / "schmutzi_db" / "197", base_dir=self.project_root)
        context = ContaminationInputContext(
            sample_id=sample_id,
            input_bam_path=input_bam,
            reference_fasta_path=self.reference_info.fasta_path,
            reference_contig=self.reference_info.contig_name,
            reference_length_bp=self.reference_info.length_bp,
            contaminant_database_path=db_path if db_path.exists() else None,
            is_ancient=is_ancient,
        )
        orch = ContaminationOrchestrator(
            project_root=self.project_root,
            config=self.config,
        )
        orch.policy.allow_fallback_to_dissent = True
        orch.policy.schmutzi.threads = threads
        if db_path.exists():
            orch.policy.schmutzi.contaminant_database = db_path
        return orch.process_sample(context=context, output_dir=output_dir)

    def _ensure_block5_contract(
        self,
        contract_path: Path,
        result: ContaminationResult,
        ref_sha256: str,
        input_bam_sha256: str = "",
        force_overwrite: bool = False,
    ) -> None:
        """Serializes Block 5 Contract (block5_contract.json)."""
        contract_path.parent.mkdir(parents=True, exist_ok=True)
        if not force_overwrite and contract_path.is_file() and contract_path.stat().st_size > 0:
            return

        est = result.estimate
        diag = result.diagnostics

        frac = getattr(est, "contamination_fraction", None) or getattr(est, "point_estimate", 0.0)
        ci_low = getattr(est, "lower_bound_ci", None) or getattr(est, "ci_lower_95", frac)
        ci_high = getattr(est, "upper_bound_ci", None) or getattr(est, "ci_upper_95", frac)
        conf = getattr(est, "confidence", None)
        conf_val = getattr(conf, "value", str(conf)) if conf else "MEDIUM"

        cat = getattr(result, "category", None) or (
            getattr(result.gating, "contamination_category", None) if getattr(result, "gating", None) else None
        )
        cat_val = getattr(cat, "value", str(cat)) if cat else "LOW"

        gating_action = None
        if getattr(result, "gating", None):
            act = getattr(result.gating, "recommended_action", None)
            if act:
                gating_action = getattr(act, "value", str(act))

        if not gating_action:
            if cat_val == "LOW":
                gating_action = "STANDARD_CALLING"
            elif cat_val == "MODERATE":
                gating_action = "RESTRICT_HETEROPLASMY"
            elif cat_val == "ELEVATED":
                gating_action = "PMD_FILTERING_REQUIRED"
            elif cat_val == "HIGH":
                gating_action = "REJECT_CONTAMINATED"
            else:
                gating_action = "RESTRICT_HETEROPLASMY"

        method = getattr(result, "method_applied", None) or getattr(result.estimate, "method_used", None)
        method_val = getattr(method, "value", str(method)) if method else "DISSENT"

        c_hg = None
        if diag:
            c_hg = getattr(diag, "predicted_contaminant_haplogroup", None) or (
                diag.contaminant_haplogroups[0] if getattr(diag, "contaminant_haplogroups", None) else None
            )

        c_fa = None
        if result.outputs:
            c_fa = getattr(result.outputs, "contaminant_fasta", None) or getattr(result.outputs, "contaminant_consensus_fasta", None)

        contract_data = {
            "sample_id": result.sample_id,
            "method_applied": method_val,
            "contamination_category": cat_val,
            "recommended_action": gating_action,
            "downstream_gating": gating_action,
            "gating_action": gating_action,
            "contamination_fraction": frac,
            "contamination_ci_lower": ci_low,
            "contamination_ci_upper": ci_high,
            "estimation_confidence": conf_val,
            "informative_positions_evaluated": getattr(diag, "informative_positions_evaluated", 0) if diag else 0,
            "mcmc_iterations": getattr(diag, "mcmc_iterations", 0) or getattr(diag, "iterations_run", 0) if diag else 0,
            "converged": getattr(diag, "converged", True) or getattr(diag, "model_converged", True) if diag else True,
            "predicted_contaminant_haplogroup": c_hg,
            "contaminant_consensus_fasta": str(c_fa) if c_fa else None,
            "input_bam_sha256": input_bam_sha256,
            "reference_sha256": ref_sha256,
        }

        with open(contract_path, "w", encoding="utf-8") as f:
            json.dump(contract_data, f, indent=2)

    def _export_contamination_cohort_summary(
        self,
        unrescaled_bams: List[Tuple[str, Path, bool]],
        output_dir: Path,
    ) -> Tuple[Path, Path]:
        """Exports cohort summary TSV and JSON files for Block 5."""
        tsv_path = output_dir / "cohort_contamination_summary.tsv"
        json_path = output_dir / "cohort_contamination_summary.json"

        records = []
        for s_id, _, _ in unrescaled_bams:
            c_path = output_dir / s_id / f"{s_id}.block5_contract.json"
            if c_path.is_file():
                with open(c_path, "r", encoding="utf-8") as f:
                    records.append(json.load(f))

        with open(json_path, "w", encoding="utf-8") as f_j:
            json.dump({"total_samples": len(records), "samples": records}, f_j, indent=2)

        headers = [
            "sample_id", "method_applied", "contamination_category", "recommended_action",
            "contamination_fraction", "contamination_ci_lower", "contamination_ci_upper",
            "predicted_contaminant_haplogroup"
        ]
        with open(tsv_path, "w", encoding="utf-8") as f_t:
            f_t.write("\t".join(headers) + "\n")
            for r in records:
                row = [str(r.get(h, "")) for h in headers]
                f_t.write("\t".join(row) + "\n")

        return tsv_path, json_path

    def run_consensus(
        self,
        sample_id: str,
        b4_contract_path: Path,
        b5_contract_path: Path,
    ) -> Tuple[ConsensusQC, Path, Path, Path]:
        """Block 6: Consensus & Heteroplasmy Calling."""
        legacy_dir = self.operational_files_dir / "alignment" / sample_id
        tracker = StageTracker.load_or_create(
            self.cache_dir,
            sample_id,
            legacy_dir=legacy_dir,
            force_recompute=self.force_recompute,
        )

        block6_out = self.operational_files_dir / "consensus" / sample_id
        canonical_fa = block6_out / f"{sample_id}.consensus.fasta"
        vcf_gz = block6_out / f"{sample_id}.variants.vcf.gz"
        qc_json = block6_out / f"{sample_id}.consensus_qc.json"
        het_tsv = block6_out / f"{sample_id}.heteroplasmy.tsv"
        b6_contract_json = block6_out / f"{sample_id}.block6_contract.json"

        b4_sha256 = calculate_sha256(b4_contract_path)
        b5_sha256 = calculate_sha256(b5_contract_path)

        cons_composite_hash = compute_composite_hash(
            self.cons_cfg,
            self.reference_info.file_sha256,
            b4_sha256,
            b5_sha256,
        )

        expected_artifacts = [canonical_fa, vcf_gz, qc_json, b6_contract_json]

        if tracker.is_stage_valid("CONSENSUS_CALLING", expected_artifacts, cons_composite_hash):
            logger.info(f"[{sample_id}] Stage CONSENSUS_CALLING cached -> {canonical_fa.name}")
            with open(qc_json, "r", encoding="utf-8") as f:
                qc_dict = json.load(f)

            qc = ConsensusQC(
                sample_id=sample_id,
                input_bam_path=qc_dict.get("input_bam_path", ""),
                consensus_fasta_sha256=qc_dict.get("consensus_fasta_sha256", ""),
                mean_depth=qc_dict.get("mean_depth", 0.0),
                covered_positions_fraction=qc_dict.get("covered_positions_fraction", 0.0),
                n_fraction_canonical=qc_dict.get("n_fraction_canonical", 0.0),
                iupac_fraction=qc_dict.get("iupac_fraction", 0.0),
                heteroplasmy_sites_total=qc_dict.get("heteroplasmy_sites_total", 0),
                heteroplasmy_sites_pass=qc_dict.get("heteroplasmy_sites_pass", 0),
                heteroplasmy_sites_filtered=qc_dict.get("heteroplasmy_sites_filtered", 0),
                gating_action=GatingAction(qc_dict.get("gating_action", "RESTRICT_HETEROPLASMY")),
                execution_time_seconds=qc_dict.get("execution_time_seconds", 0.0),
            )
            return qc, canonical_fa, vcf_gz, b6_contract_json

        t0 = time.perf_counter()
        c_cfg = self.cons_cfg or {}
        policy = ConsensusPolicy(
            min_base_quality=int(c_cfg.get("min_base_quality", 20)),
            min_mapping_quality=int(c_cfg.get("min_mapping_quality", 30)),
            min_consensus_depth=int(c_cfg.get("min_consensus_depth", 5)),
            major_allele_fraction=float(c_cfg.get("major_allele_fraction", 0.70)),
            ambiguity_min_vaf=float(c_cfg.get("ambiguity_min_vaf", 0.10)),
            heteroplasmy_min_depth=int(c_cfg.get("heteroplasmy_min_depth", 10)),
            heteroplasmy_min_alt_reads=int(c_cfg.get("heteroplasmy_min_alt_reads", 2)),
            heteroplasmy_min_vaf=float(c_cfg.get("heteroplasmy_min_vaf", 0.10)),
            heteroplasmy_max_vaf=float(c_cfg.get("heteroplasmy_max_vaf", 0.90)),
            enable_indel_calling=bool(c_cfg.get("enable_indel_calling", True)),
        )
        orchestrator = ConsensusOrchestrator(policy=policy)
        resolution = orchestrator.resolve_inputs(
            sample_id=sample_id,
            block4_json_path=str(b4_contract_path),
            block5_json_path=str(b5_contract_path),
            reference_fasta_path=str(self.reference_info.fasta_path),
            target_contig=self.expected_contig,
        )

        qc = orchestrator.run(resolution, str(block6_out))
        elapsed = time.perf_counter() - t0

        input_bam_sha = calculate_sha256(resolution.bam_path)
        self._ensure_block6_contract(
            b6_contract_json,
            sample_id,
            canonical_fa,
            vcf_gz,
            qc,
            het_tsv,
            self.reference_info.file_sha256,
            input_bam_sha256=input_bam_sha,
            b4_contract_sha256=b4_sha256,
            b5_contract_sha256=b5_sha256,
            force_overwrite=True,
        )

        tracker.mark_success(
            "CONSENSUS_CALLING",
            elapsed,
            {
                "canonical_fasta": canonical_fa,
                "vcf": vcf_gz,
                "qc_json": qc_json,
                "b6_contract": b6_contract_json,
            },
            composite_hash=cons_composite_hash,
        )
        return qc, canonical_fa, vcf_gz, b6_contract_json

    def _ensure_block6_contract(
        self,
        contract_path: Path,
        sample_id: str,
        canonical_fa: Path,
        vcf_gz: Path,
        qc: ConsensusQC,
        het_tsv: Path,
        ref_sha256: str,
        input_bam_sha256: str = "",
        b4_contract_sha256: str = "",
        b5_contract_sha256: str = "",
        force_overwrite: bool = False,
    ) -> None:
        """Serializes Block 6 Contract (block6_contract.json)."""
        contract_path.parent.mkdir(parents=True, exist_ok=True)
        if not force_overwrite and contract_path.is_file() and contract_path.stat().st_size > 0:
            return

        contract_data = {
            "sample_id": sample_id,
            "consensus_fasta": str(canonical_fa),
            "consensus_fasta_sha256": calculate_sha256(canonical_fa),
            "variants_vcf": str(vcf_gz),
            "variants_vcf_sha256": calculate_sha256(vcf_gz),
            "mean_depth": qc.mean_depth,
            "covered_positions_fraction": qc.covered_positions_fraction,
            "n_fraction_canonical": qc.n_fraction_canonical,
            "iupac_fraction": qc.iupac_fraction,
            "heteroplasmy_sites_total": qc.heteroplasmy_sites_total,
            "heteroplasmy_sites_pass": qc.heteroplasmy_sites_pass,
            "heteroplasmy_sites_filtered": qc.heteroplasmy_sites_filtered,
            "gating_action": qc.gating_action.value if hasattr(qc.gating_action, "value") else str(qc.gating_action),
            "input_bam_sha256": input_bam_sha256,
            "b4_contract_sha256": b4_contract_sha256,
            "b5_contract_sha256": b5_contract_sha256,
            "reference_sha256": ref_sha256,
            "execution_time_seconds": qc.execution_time_seconds,
        }

        with open(contract_path, "w", encoding="utf-8") as f:
            json.dump(contract_data, f, indent=2)

    def _export_consensus_cohort_summary(
        self,
        cohort_qc: Dict[str, ConsensusQC],
        output_dir: Path,
    ) -> Tuple[Path, Path]:
        """Exports cohort summary TSV and JSON files for Block 6."""
        output_dir.mkdir(parents=True, exist_ok=True)
        tsv_path = output_dir / "cohort_consensus_summary.tsv"
        json_path = output_dir / "cohort_consensus_summary.json"

        records = [qc.to_dict() if hasattr(qc, "to_dict") else qc.__dict__ for qc in cohort_qc.values()]

        with open(json_path, "w", encoding="utf-8") as fj:
            json.dump({"total_samples": len(records), "samples": records}, fj, indent=2, default=str)

        headers = [
            "sample_id", "mean_depth", "covered_positions_fraction", "n_fraction_canonical",
            "iupac_fraction", "heteroplasmy_sites_total", "heteroplasmy_sites_pass",
            "heteroplasmy_sites_filtered", "gating_action"
        ]
        with open(tsv_path, "w", encoding="utf-8") as ft:
            ft.write("\t".join(headers) + "\n")
            for r in records:
                row = [str(r.get(h, "")) for h in headers]
                ft.write("\t".join(row) + "\n")

        return tsv_path, json_path

    def run_haplogroup(
        self,
        sample_id: str,
        canonical_fasta: Path,
        variants_vcf: Path,
        b4_contract_path: Path,
        b5_contract_path: Path,
        b6_contract_path: Path,
    ) -> Block7Contract:
        """Block 7: Haplogroup Assignment & Cross-Block Audit."""
        legacy_dir = self.operational_files_dir / "alignment" / sample_id
        tracker = StageTracker.load_or_create(
            self.cache_dir,
            sample_id,
            legacy_dir=legacy_dir,
            force_recompute=self.force_recompute,
        )

        block7_out = self.operational_files_dir / "haplogroup" / sample_id
        contract_json = block7_out / f"{sample_id}.block7_contract.json"
        hg_json = block7_out / f"{sample_id}.haplogroup.json"
        val_json = block7_out / f"{sample_id}.validation.json"

        fasta_sha = calculate_sha256(canonical_fasta)
        vcf_sha = calculate_sha256(variants_vcf)
        b6_sha = calculate_sha256(b6_contract_path)

        hg_composite_hash = compute_composite_hash(
            self.config.get("haplogroup", {}),
            self.reference_info.file_sha256,
            fasta_sha,
            vcf_sha,
            b6_sha,
        )

        if tracker.is_stage_valid("HAPLOGROUP_CLASSIFICATION", [contract_json], hg_composite_hash):
            logger.info(f"[{sample_id}] Stage HAPLOGROUP_CLASSIFICATION cached -> {contract_json.name}")
            with open(contract_json, "r", encoding="utf-8") as f:
                c_dict = json.load(f)

            return Block7Contract(
                sample_id=sample_id,
                primary_haplogroup=c_dict.get("primary_haplogroup", "UNKNOWN"),
                resolved_haplogroup=c_dict.get("resolved_haplogroup", "UNKNOWN"),
                quality_score=float(c_dict.get("quality_score", 0.0)),
                quality_margin=c_dict.get("quality_margin"),
                haplogroup_status=HaplogroupStatus(c_dict.get("haplogroup_status", "UNRESOLVED")),
                overall_validation_status=OverallValidationStatus(c_dict.get("overall_validation_status", "FAIL")),
                contaminant_affinity=ContaminantAffinity(c_dict.get("contaminant_affinity", "NOT_APPLICABLE")),
                contamination_fraction=c_dict.get("contamination_fraction"),
                fasta_sha256=c_dict.get("fasta_sha256", ""),
                execution_time_seconds=float(c_dict.get("execution_time_seconds", 0.0)),
            )

        t0 = time.perf_counter()
        orchestrator = HaplogroupOrchestrator(config=self.config)
        run_fn = getattr(orchestrator, "run_sample", None) or getattr(orchestrator, "run")
        contract = run_fn(
            sample_id=sample_id,
            consensus_fasta=canonical_fasta,
            sample_output_dir=block7_out,
            variants_vcf=variants_vcf,
            reference_info=self.reference_info,
            reference_fasta=self.reference_info.fasta_path,
            block4_contract_path=b4_contract_path,
            block5_contract_path=b5_contract_path,
            block6_contract_path=b6_contract_path,
        )
        elapsed = time.perf_counter() - t0

        tracker.mark_success(
            "HAPLOGROUP_CLASSIFICATION",
            elapsed,
            {
                "contract_json": contract_json,
                "haplogroup_json": hg_json,
                "validation_json": val_json,
            },
            composite_hash=hg_composite_hash,
        )
        return contract

    def _export_haplogroup_cohort_summary(
        self,
        cohort_contracts: Dict[str, Block7Contract],
        output_dir: Path,
    ) -> Tuple[Path, Path]:
        """Exports cohort summary TSV and JSON files for Block 7."""
        output_dir.mkdir(parents=True, exist_ok=True)
        tsv_path = output_dir / "cohort_haplogroup_summary.tsv"
        json_path = output_dir / "cohort_haplogroup_summary.json"

        headers = [
            "sample_id",
            "primary_haplogroup",
            "resolved_haplogroup",
            "quality_score",
            "quality_margin",
            "haplogroup_status",
            "overall_validation_status",
            "contaminant_affinity",
            "contamination_fraction",
            "fasta_sha256",
            "execution_time_seconds",
        ]

        records = [c.to_dict() if hasattr(c, "to_dict") else c.__dict__ for c in cohort_contracts.values()]

        with open(json_path, "w", encoding="utf-8") as fj:
            json.dump({"total_samples": len(records), "samples": records}, fj, indent=2, default=str)

        with open(tsv_path, "w", encoding="utf-8") as ft:
            ft.write("\t".join(headers) + "\n")
            for r in records:
                row = [str(r.get(h, "")) for h in headers]
                ft.write("\t".join(row) + "\n")

        return tsv_path, json_path

    def _write_execution_manifest(self, cohort_sample_ids: List[str]) -> Path:
        """
        Generate the cryptographic Root-of-Trust execution_manifest.json sealing all
        sample contracts produced during the current run before Block 8 synthesis.
        """
        now_utc = datetime.now(timezone.utc)
        run_id = f"RUN_COHORT_{now_utc.strftime('%Y%m%d_%H%M%S')}"
        samples_section: Dict[str, Any] = {}
        flat_contracts: Dict[str, str] = {}

        contract_subdirs = {
            "block2_contract": "preprocessing",
            "block3_contract": "alignment",
            "block4_contract": "damage",
            "block5_contract": "contamination",
            "block6_contract": "consensus",
            "block7_contract": "haplogroup",
        }

        for s_id in cohort_sample_ids:
            s_contracts: Dict[str, str] = {}
            for c_label, subdir in contract_subdirs.items():
                c_path = self.operational_files_dir / subdir / s_id / f"{s_id}.{c_label}.json"
                if c_path.is_file():
                    sha = calculate_sha256(c_path)
                    s_contracts[f"{c_label}_sha256"] = sha
                    flat_contracts[f"{s_id}_{c_label}_sha256"] = sha
            samples_section[s_id] = {"contracts": s_contracts}

        manifest_data = {
            "run_id": run_id,
            "project_name": self.config.get("project", {}).get("name", "ancient-modern-mtdna-pipeline"),
            "pipeline_version": self.config.get("project", {}).get("version", "1.2.0"),
            "reference_fasta_sha256": self.ref_sha256,
            "generated_at": now_utc.isoformat(),
            "cohort_samples": list(cohort_sample_ids),
            "samples": samples_section,
            "contracts": flat_contracts,
        }

        payload = json.dumps(manifest_data, indent=2) + "\n"
        op_manifest = self.operational_files_dir / "execution_manifest.json"
        res_manifest = self.results_dir / "execution_manifest.json"
        op_manifest.parent.mkdir(parents=True, exist_ok=True)
        res_manifest.parent.mkdir(parents=True, exist_ok=True)
        op_manifest.write_text(payload, encoding="utf-8")
        res_manifest.write_text(payload, encoding="utf-8")
        logger.info(f"🔒 Root of Trust manifest anchored: {res_manifest}")
        return res_manifest

    # --------------------------------------------------------------------------
    # Main Cohort Execution Loop
    # --------------------------------------------------------------------------
    def execute_cohort(self, input_dir: Path, cache_mode: Optional[str] = None) -> None:
        """Executes complete cohort analysis sequentially across all 8 pipeline blocks."""
        t_global0 = time.perf_counter()
        effective_cache_mode = (cache_mode or self.cache_mode).lower()

        print("=" * 115)
        print("🚀 EXECUTING COMPLETE MODULAR mtDNA PIPELINE (BLOCKS 1 -> 8)")
        print(f"[*] Total CPU Allocation : {self.resource_alloc.total_allocated_threads}/{self.resource_alloc.total_host_cores} cores ({self.resource_alloc.cpu_budget_fraction:.0%})")
        print(f"[*] Upstream Threads/Job : {self.alignment_threads} threads")
        print(f"[*] Schmutzi Workers     : {self.resource_alloc.max_schmutzi_workers} slots ({self.resource_alloc.threads_per_schmutzi_instance} threads/slot)")
        print(f"[*] Input Format         : {self.data_type}")
        print(f"[*] Cache Policy         : {effective_cache_mode.upper()}")
        print("=" * 115)

        # Step 1: Reference Genome Validation
        self.validate_reference()

        # Step 2: Discovery, Input Cryptographic Hashing & Preprocessing
        logger.info("=" * 80)
        logger.info("▶ BLOCK 2: DISCOVERY, INTEGRITY & PREPROCESSING")
        logger.info("=" * 80)

        discovered_samples = SampleDiscoveryEngine.build_sample_records(
            input_dir=input_dir,
            config=self.pipeline_config,
            integrity_mode=self.pipeline_config.integrity_mode,
        )
        if not discovered_samples:
            raise RuntimeError(f"No valid {self.data_type} sequencing samples discovered in {input_dir}")

        target_sample_ids = [s.sample_id for s in discovered_samples]
        target_sample_hashes = {
            s.sample_id: (s.inputs.sample_hash or compute_sample_input_hash(extract_input_paths(s.inputs)))
            for s in discovered_samples
        }

        # Pre-flight Cache Inspection with target sample IDs and hashes
        resolved_policy = self.handle_cache_policy(
            cache_mode=effective_cache_mode,
            target_sample_ids=target_sample_ids,
            target_sample_hashes=target_sample_hashes,
        )
        self.force_recompute = (resolved_policy == "overwrite")

        if self.force_recompute:
            for m_path in [
                self.operational_files_dir / "execution_manifest.json",
                self.results_dir / "execution_manifest.json",
            ]:
                if m_path.is_file():
                    try:
                        m_path.unlink()
                        logger.info(f"Purged stale execution manifest from prior run: {m_path}")
                    except OSError:
                        pass

        samples = self.run_preprocessing_for_samples(discovered_samples)
        cohort_sample_ids = [s.sample_id for s in samples]

        # Step 3 & 4: Alignment & Damage Profiling
        logger.info("=" * 80)
        logger.info("▶ BLOCKS 3 & 4: ALIGNMENT (bwa-aln) & aDNA DAMAGE PROFILING")
        logger.info("=" * 80)

        unrescaled_bams_for_block5: List[Tuple[str, Path, bool]] = []
        b4_contracts: Dict[str, Path] = {}
        sample_types: Dict[str, str] = {}
        failed_samples: Dict[str, str] = {}

        for sample in samples:
            s_id = sample.sample_id
            logger.info(f"[*] Processing Sample: {s_id}")

            try:
                aln_res = self.run_alignment(sample)
                final_bam = (
                    (aln_res.outputs.dedup_bam if aln_res.outputs and aln_res.outputs.dedup_bam and aln_res.outputs.dedup_bam.is_file() else None)
                    or (aln_res.outputs.filtered_bam if aln_res.outputs and aln_res.outputs.filtered_bam and aln_res.outputs.filtered_bam.is_file() else None)
                    or (self.operational_files_dir / "alignment" / s_id / f"{s_id}.filtered.dedup.bam")
                )

                dam_res, b4_contract = self.run_damage(s_id, aln_res)
                b4_contracts[s_id] = b4_contract

                verdict = self.extract_damage_verdict(dam_res, b4_contract)
                is_ancient = "AUTHENTIC_ANCIENT" in verdict.upper()
                sample_types[s_id] = "ANCIENT" if is_ancient else "MODERN"
                unrescaled_bams_for_block5.append((s_id, final_bam, is_ancient))

                logger.info(f"[{s_id}] Block 4 Verdict: {verdict} (Classified: {sample_types[s_id]})")
            except Exception as err:
                logger.critical(f"[{s_id}] Blocks 3/4 failure: {err}", exc_info=True)
                failed_samples[s_id] = f"Blocks 3/4: {err}"

        active_sample_ids = [sid for sid in cohort_sample_ids if sid not in failed_samples]
        if not active_sample_ids:
            raise PipelineExecutionError("All samples failed upstream pipeline stages.")

        # Step 5: Contamination Estimation
        tsv_contam, json_contam = self.run_contamination_and_report(unrescaled_bams_for_block5)

        # Step 6: Consensus & Heteroplasmy Calling
        logger.info("=" * 80)
        logger.info("▶ BLOCK 6: DUAL-STREAM CONSENSUS & HETEROPLASMY CALLING")
        logger.info("=" * 80)

        cohort_qc: Dict[str, ConsensusQC] = {}
        b6_contracts: Dict[str, Path] = {}
        consensus_fastas: Dict[str, Path] = {}
        variants_vcfs: Dict[str, Path] = {}

        for s_id in active_sample_ids:
            b4_c = b4_contracts[s_id]
            b5_c = self.operational_files_dir / "contamination" / s_id / f"{s_id}.block5_contract.json"

            logger.info(f"[*] Block 6 Calling: {s_id}")
            try:
                qc_res, can_fa, vcf_gz, b6_c = self.run_consensus(s_id, b4_c, b5_c)
                cohort_qc[s_id] = qc_res
                b6_contracts[s_id] = b6_c
                consensus_fastas[s_id] = can_fa
                variants_vcfs[s_id] = vcf_gz

                logger.info(
                    f"[{s_id}] Block 6 Complete -> Depth: {qc_res.mean_depth:.1f}x | "
                    f"Covered: {qc_res.covered_positions_fraction:.1%} | "
                    f"Het Sites (PASS/Total): {qc_res.heteroplasmy_sites_pass}/{qc_res.heteroplasmy_sites_total}"
                )
            except Exception as err:
                logger.critical(f"[{s_id}] Block 6 failed: {err}", exc_info=True)
                failed_samples[s_id] = f"Block 6: {err}"

        self._export_consensus_cohort_summary(cohort_qc, self.operational_files_dir / "consensus")

        # Step 7: Haplogrouping & Lineage Validation
        logger.info("=" * 80)
        logger.info("▶ BLOCK 7: HAPLOGROUPING & PHYLOGENETIC VALIDATION")
        logger.info("=" * 80)

        cohort_b7_contracts: Dict[str, Block7Contract] = {}
        b7_active_ids = [sid for sid in active_sample_ids if sid not in failed_samples]

        for s_id in b7_active_ids:
            logger.info(f"[*] Block 7 Classification: {s_id}")
            try:
                b7_contract = self.run_haplogroup(
                    sample_id=s_id,
                    canonical_fasta=consensus_fastas[s_id],
                    variants_vcf=variants_vcfs[s_id],
                    b4_contract_path=b4_contracts[s_id],
                    b5_contract_path=self.operational_files_dir / "contamination" / s_id / f"{s_id}.block5_contract.json",
                    b6_contract_path=b6_contracts[s_id],
                )
                cohort_b7_contracts[s_id] = b7_contract

                logger.info(
                    f"[{s_id}] Block 7 Assigned: Primary={b7_contract.primary_haplogroup} | "
                    f"Resolved={b7_contract.resolved_haplogroup} | "
                    f"Score={b7_contract.quality_score:.2f} | "
                    f"Status={b7_contract.haplogroup_status.value}"
                )
            except Exception as err:
                logger.critical(f"[{s_id}] Block 7 failed: {err}", exc_info=True)
                failed_samples[s_id] = f"Block 7: {err}"

        self._export_haplogroup_cohort_summary(cohort_b7_contracts, self.operational_files_dir / "haplogroup")

        # Anchor cryptographic Root-of-Trust manifest for Block 8 audit
        self._write_execution_manifest(cohort_sample_ids)

        # Step 8: Forensic Synthesis & Cohort Reporting
        logger.info("=" * 80)
        logger.info("▶ BLOCK 8: FORENSIC SYNTHESIS & COHORT REPORTING")
        logger.info("=" * 80)

        synth_orchestrator = SynthesisOrchestrator(
            results_dir=self.results_dir,
            reference_info=self.reference_info,
            operational_files_dir=self.operational_files_dir,
            config=self.synth_cfg,
        )
        cohort_deliverables = synth_orchestrator.run_cohort(cohort_sample_ids)

        elapsed = time.perf_counter() - t_global0

        print("\n" + "=" * 125)
        print(f"🎉 COMPLETE PIPELINE (BLOCKS 1 -> 8) FINISHED IN {elapsed:.2f}s")
        print("=" * 125)
        print(f"{'Sample ID':<16} | {'Type':<8} | {'Resolved HG':<12} | {'Score':<6} | {'Status':<6} | {'Diagnostic Warnings'}")
        print("-" * 125)

        master_records: Dict[str, Any] = {}
        if "cohort_master_json" in cohort_deliverables and cohort_deliverables["cohort_master_json"].is_file():
            try:
                with open(cohort_deliverables["cohort_master_json"], "r", encoding="utf-8") as jf:
                    m_dump = json.load(jf)
                    master_records = m_dump.get("samples", m_dump)
            except Exception as exc:
                logger.debug(f"Could not load cohort_master.json for summary banner: {exc}")

        for s_id in cohort_sample_ids:
            c7 = cohort_b7_contracts.get(s_id)
            s_master = master_records.get(s_id, {})
            if c7 or s_master:
                b_type = sample_types.get(s_id, "ANCIENT")
                rhg = (
                    s_master.get("haplogroup", {}).get("resolved_haplogroup")
                    or s_master.get("haplogroup", {}).get("primary_haplogroup")
                    or (c7.resolved_haplogroup if c7 else "UNKNOWN")
                )
                qscore_val = (
                    s_master.get("haplogroup", {}).get("quality_score")
                    if s_master.get("haplogroup", {}).get("quality_score") is not None
                    else (c7.quality_score if c7 else None)
                )
                qscore = f"{qscore_val:.2f}" if qscore_val is not None else "NA"

                # Overall status: prioritize Block 8 synthesized status if available, else Block 7
                ov_stat = (
                    s_master.get("overall_status")
                    or (c7.overall_validation_status.value if hasattr(c7.overall_validation_status, "value") else str(c7.overall_validation_status))
                )

                # Extract diagnostic warnings
                active_warns: List[str] = []
                for w in s_master.get("warnings", []):
                    if isinstance(w, dict):
                        sev = str(w.get("severity", "WARNING")).upper()
                        if sev in ("WARNING", "CRITICAL"):
                            code = w.get("code") or w.get("message")
                            if code:
                                active_warns.append(str(code))
                    elif isinstance(w, str) and w.upper() != "CLEAN":
                        active_warns.append(w)
                    elif hasattr(w, "code"):
                        active_warns.append(str(w.code))

                if not active_warns and c7:
                    for f in getattr(c7, "flags", []):
                        if isinstance(f, dict):
                            sev = str(f.get("severity", "WARNING")).upper()
                            if "WARNING" in sev or "CRITICAL" in sev:
                                code = f.get("code")
                                if code:
                                    active_warns.append(str(code))
                        elif hasattr(f, "code"):
                            active_warns.append(str(f.code.value if hasattr(f.code, "value") else f.code))

                unique_warns = list(dict.fromkeys(active_warns))
                w_str = "; ".join(unique_warns) if unique_warns else "Clean"
                print(f"{s_id:<16} | {b_type:<8} | {rhg:<12} | {qscore:<6} | {ov_stat:<6} | {w_str}")
            else:
                print(f"{s_id:<16} | {'FAILED':<8} | {'UNKNOWN':<12} | {'NA':<6} | {'FAIL':<6} | Pipeline processing error")

        if failed_samples:
            print("\n" + "!" * 125)
            print("⚠️ SAMPLES WITH UNRESOLVED FAILURES:")
            for f_id, f_err in failed_samples.items():
                print(f"    - {f_id}: {f_err}")
            print("!" * 125)
            raise PipelineExecutionError(
                f"Cohort execution completed with {len(failed_samples)} failed sample(s): {list(failed_samples.keys())}"
            )

        print("=" * 125)
        print("\n[*] Exported Master Deliverables (Block 8):")
        for label, path in cohort_deliverables.items():
            print(f"    - {label:<28}: {path}")
        print("=" * 125 + "\n")
