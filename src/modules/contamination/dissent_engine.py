"""Track B Engine: Direct allelic dissent and modern mtDNA heterogeneity screening."""

import csv
from dataclasses import dataclass
import json
import logging
from pathlib import Path
import time
from typing import Any, Dict, List, Optional, Set, Tuple

import numpy as np
import pysam

from src.modules.contamination.models import (
    ContaminationEstimate,
    ContaminationMethod,
    ContaminationOutputFiles,
    ModelQualityDiagnostics,
    WrappingMetadata,
)

logger = logging.getLogger("mtDNA_Pipeline.DissentEngine")

# Standard mitochondrial homopolymer, tandem repeat, and legacy assembly artifact regions
DEFAULT_MT_MASKED_REGIONS: Set[Tuple[int, int]] = {
    (303, 315),      # D-loop Poly-C tract (HVS-II)
    (513, 526),      # D-loop CA/AC repeat region
    (3105, 3108),    # rCRS legacy 3107 'N' phantom deletion site
    (16182, 16194),  # HVS-I Poly-C tract
}

# SAM flag filter mask: UNMAP (0x4) | SECONDARY (0x100) | QCFAIL (0x200) | DUP (0x400) | SUPPLEMENTARY (0x800)
DEFAULT_SAM_FLAG_FILTER: int = 0x4 | 0x100 | 0x200 | 0x400 | 0x800  # 3844

BASES: Tuple[str, ...] = ("A", "C", "G", "T")
BASE_TO_IDX: Dict[str, int] = {"A": 0, "C": 1, "G": 2, "T": 3}


class DissentExecutionError(Exception):
    """Raised when BAM reading, pileup generation, or dissent parsing encounters an unrecoverable failure."""
    pass


@dataclass
class DissentExecutionMetadata:
    """Audit metadata tracking dissent calculation parameters, filters, and execution runtimes."""

    min_base_quality: int = 30
    min_mapping_quality: int = 30
    min_depth_threshold: int = 10
    heterogeneity_vaf_noise_floor: float = 0.015
    is_targeted_scan: bool = False
    effective_min_dissenting_required: int = 3
    sam_flag_filter: int = DEFAULT_SAM_FLAG_FILTER
    total_positions_scanned: int = 0
    masked_positions_skipped: int = 0
    informative_positions_evaluated: int = 0
    dissenting_positions_count: int = 0
    multi_minor_positions_count: int = 0
    runtime_seconds: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        """Serializes dissent execution metadata to a dictionary."""
        return {
            "min_base_quality": self.min_base_quality,
            "min_mapping_quality": self.min_mapping_quality,
            "min_depth_threshold": self.min_depth_threshold,
            "heterogeneity_vaf_noise_floor": self.heterogeneity_vaf_noise_floor,
            "is_targeted_scan": self.is_targeted_scan,
            "effective_min_dissenting_required": self.effective_min_dissenting_required,
            "sam_flag_filter": self.sam_flag_filter,
            "total_positions_scanned": self.total_positions_scanned,
            "masked_positions_skipped": self.masked_positions_skipped,
            "informative_positions_evaluated": self.informative_positions_evaluated,
            "dissenting_positions_count": self.dissenting_positions_count,
            "multi_minor_positions_count": self.multi_minor_positions_count,
            "runtime_seconds": round(self.runtime_seconds, 2),
        }


class DissentEngine:
    """Calculates non-Bayesian allelic dissent and heterogeneity screening metrics across mtDNA sites."""

    @classmethod
    def is_masked_position(
        cls,
        pos_1based: int,
        masked_regions: Set[Tuple[int, int]],
    ) -> bool:
        """Checks if a 1-based genomic position falls within masked homopolymer/artifact regions."""
        for start, end in masked_regions:
            if start <= pos_1based <= end:
                return True
        return False

    @classmethod
    def calculate_effective_dissent_threshold(
        cls,
        num_evaluated: int,
        is_targeted: bool,
        base_min_dissenting: int = 3,
        genome_wide_dissent_rate_floor: float = 0.001,
    ) -> int:
        """Scales the required dissenting site count based on whether the scan is targeted or genome-wide."""
        if is_targeted:
            return max(base_min_dissenting, int(np.ceil(0.05 * num_evaluated))) if num_evaluated > 0 else base_min_dissenting
        return max(base_min_dissenting, int(np.ceil(genome_wide_dissent_rate_floor * num_evaluated)))

    @classmethod
    def evaluate_model_sufficiency(
        cls,
        num_evaluated: int,
        is_targeted: bool,
        target_set_size: Optional[int] = None,
        min_genome_wide_positions: int = 1000,
        min_targeted_positions: int = 10,
    ) -> bool:
        """Evaluates statistical validity and sufficiency of the evaluated position set."""
        if num_evaluated == 0:
            return False

        if is_targeted:
            expected = target_set_size if target_set_size is not None else min_targeted_positions
            required = min(min_targeted_positions, expected)
            return num_evaluated >= required

        return num_evaluated >= min_genome_wide_positions

    @classmethod
    def calculate_robust_point_estimate(
        cls,
        vafs_all: np.ndarray,
        vafs_dissenting: np.ndarray,
        effective_min_dissenting: int,
    ) -> float:
        """Calculates a continuous point estimate without step-function discontinuities."""
        if len(vafs_all) == 0:
            return 0.0

        n_dissent = len(vafs_dissenting)

        if n_dissent == 0:
            return float(np.mean(vafs_all))

        if n_dissent >= effective_min_dissenting:
            return float(np.median(vafs_dissenting))

        weight_dissent = n_dissent / float(effective_min_dissenting)
        base_estimate = float(np.mean(vafs_all))
        sparse_median = float(np.median(vafs_dissenting))

        interpolated_est = ((1.0 - weight_dissent) * base_estimate) + (weight_dissent * sparse_median)
        return float(interpolated_est)

    @classmethod
    def execute_dissent_screening(
        cls,
        sample_id: str,
        input_bam: Path,
        reference_fasta: Path,
        output_dir: Path,
        log_dir: Path,
        expected_contig: Optional[str] = None,
        min_base_qual: int = 30,
        min_mapq: int = 30,
        min_depth_per_site: int = 10,
        noise_vaf_floor: float = 0.015,
        base_min_dissenting_sites: int = 3,
        target_positions: Optional[Set[int]] = None,
        custom_masked_regions: Optional[Set[Tuple[int, int]]] = None,
        sam_flag_filter: int = DEFAULT_SAM_FLAG_FILTER,
    ) -> Tuple[ContaminationEstimate, ModelQualityDiagnostics, ContaminationOutputFiles, DissentExecutionMetadata]:
        """Scans BAM pileup with strict flag filters and homopolymer masking to quantify allelic heterogeneity."""
        if not input_bam.is_file() or input_bam.stat().st_size == 0:
            raise DissentExecutionError(f"Input BAM file not found or empty: {input_bam}")
        if not reference_fasta.is_file():
            raise DissentExecutionError(f"Reference FASTA missing: {reference_fasta}")

        out_sample_dir = output_dir / sample_id
        out_sample_dir.mkdir(parents=True, exist_ok=True)
        log_dir.mkdir(parents=True, exist_ok=True)

        dissent_tsv_path = out_sample_dir / f"{sample_id}.dissent.tsv"
        masked_regions = custom_masked_regions if custom_masked_regions is not None else DEFAULT_MT_MASKED_REGIONS
        is_targeted = target_positions is not None and len(target_positions) > 0

        logger.info(
            f"[{sample_id}] Starting Track B: Allelic Dissent & Heterogeneity Screening "
            f"(mode={'TARGETED' if is_targeted else 'GENOME_WIDE'}, min_BQ={min_base_qual}, "
            f"min_MAPQ={min_mapq}, min_depth={min_depth_per_site}x, flag_filter=0x{sam_flag_filter:X})..."
        )
        t0 = time.perf_counter()

        minor_vafs: List[float] = []
        informative_depths: List[int] = []
        multi_minor_positions = 0
        total_scanned_pos = 0
        skipped_masked_pos = 0

        try:
            with pysam.AlignmentFile(str(input_bam), "rb") as bam, pysam.FastaFile(str(reference_fasta)) as fa:
                target_contig = (
                    expected_contig if (expected_contig and expected_contig in bam.references) else bam.references[0]
                )
                target_contig_length = bam.get_reference_length(target_contig)

                with open(dissent_tsv_path, "w", newline="", encoding="utf-8") as tsv_f:
                    writer = csv.writer(tsv_f, delimiter="\t")
                    writer.writerow([
                        "pos",
                        "ref_base",
                        "depth_filtered",
                        "major_allele",
                        "major_count",
                        "minor_allele",
                        "minor_count",
                        "minor_vaf",
                        "is_informative",
                        "is_masked",
                    ])

                    # Inclusione di stepper="all" e limiti espliciti del contig per non escludere mate orfani
                    for col in bam.pileup(
                        contig=target_contig,
                        start=0,
                        stop=target_contig_length,
                        truncate=True,
                        stepper="all",
                        min_base_quality=min_base_qual,
                        min_mapping_quality=min_mapq,
                        flag_filter=sam_flag_filter,
                    ):
                        total_scanned_pos += 1
                        pos_1based = col.reference_pos + 1

                        if is_targeted and target_positions is not None and pos_1based not in target_positions:
                            continue

                        is_masked = cls.is_masked_position(pos_1based, masked_regions)
                        if is_masked:
                            skipped_masked_pos += 1
                            continue

                        ref_base = fa.fetch(target_contig, col.reference_pos, col.reference_pos + 1).upper()

                        base_counts = {"A": 0, "C": 0, "G": 0, "T": 0}
                        for read in col.pileups:
                            if not read.is_del and not read.is_refskip:
                                q_seq = read.alignment.query_sequence
                                if q_seq and read.query_position is not None:
                                    q_base = q_seq[read.query_position].upper()
                                    if q_base in base_counts:
                                        base_counts[q_base] += 1

                        depth = sum(base_counts.values())
                        if depth < min_depth_per_site:
                            writer.writerow([pos_1based, ref_base, depth, "N", 0, "N", 0, 0.0, False, is_masked])
                            continue

                        sorted_alleles = sorted(base_counts.items(), key=lambda x: x[1], reverse=True)
                        major_base, major_cnt = sorted_alleles[0]
                        minor_base, minor_cnt = sorted_alleles[1]

                        minor_vaf = float(minor_cnt / depth) if depth > 0 else 0.0
                        is_informative = minor_vaf >= noise_vaf_floor

                        if len(sorted_alleles) > 2 and (sorted_alleles[2][1] / depth) >= noise_vaf_floor:
                            multi_minor_positions += 1

                        minor_vafs.append(minor_vaf)
                        informative_depths.append(depth)

                        writer.writerow([
                            pos_1based,
                            ref_base,
                            depth,
                            major_base,
                            major_cnt,
                            minor_base,
                            minor_cnt,
                            round(minor_vaf, 5),
                            is_informative,
                            is_masked,
                        ])

        except Exception as exc:
            raise DissentExecutionError(f"Pileup profiling failed for {sample_id}: {exc}") from exc

        elapsed = time.perf_counter() - t0
        num_evaluated = len(informative_depths)

        if num_evaluated == 0:
            logger.warning(
                f"[{sample_id}] Zero positions satisfied minimum depth >= {min_depth_per_site}x "
                f"(masked positions skipped: {skipped_masked_pos})."
            )
            point_est = 0.0
            heterogeneity_frac = 0.0
            mean_cov = 0.0
            n_dissenting = 0
            effective_min_dissent = base_min_dissenting_sites
            has_multiple_contaminants = False
            model_converged = False
        else:
            vafs_arr = np.array(minor_vafs)
            mean_cov = float(np.mean(informative_depths))
            heterogeneity_frac = float(np.percentile(vafs_arr, 95))

            dissenting_arr = vafs_arr[vafs_arr >= noise_vaf_floor]
            n_dissenting = len(dissenting_arr)

            effective_min_dissent = cls.calculate_effective_dissent_threshold(
                num_evaluated=num_evaluated,
                is_targeted=is_targeted,
                base_min_dissenting=base_min_dissenting_sites,
            )

            point_est = cls.calculate_robust_point_estimate(
                vafs_all=vafs_arr,
                vafs_dissenting=dissenting_arr,
                effective_min_dissenting=effective_min_dissent,
            )

            multi_minor_fraction = multi_minor_positions / float(num_evaluated)
            has_multiple_contaminants = (multi_minor_fraction >= 0.01) and (multi_minor_positions >= 3)

            model_converged = cls.evaluate_model_sufficiency(
                num_evaluated=num_evaluated,
                is_targeted=is_targeted,
                target_set_size=len(target_positions) if target_positions else None,
            )

        estimate = ContaminationEstimate(
            point_estimate=point_est,
            ci_lower_95=None,
            ci_upper_95=None,
            method_used=ContaminationMethod.DISSENT_SCREENING,
            cont_deam_prior_estimate=None,
            log_likelihood=None,
            heterogeneity_fraction=heterogeneity_frac,
        )

        diagnostics = ModelQualityDiagnostics(
            mean_depth=mean_cov,
            informative_positions_evaluated=num_evaluated,
            ci_width=None,
            model_converged=model_converged,
            iterations_run=0,
            warn_contaminant_damage_pattern=False,
            possible_multiple_contaminants=has_multiple_contaminants,
            contaminant_haplogroups=[],
            wrapping=WrappingMetadata(),
        )

        outputs = ContaminationOutputFiles(
            schmutzi_ready_bam=None,
            schmutzi_ready_bai=None,
            dissent_tsv=dissent_tsv_path if dissent_tsv_path.is_file() else None,
        )

        metadata = DissentExecutionMetadata(
            min_base_quality=min_base_qual,
            min_mapping_quality=min_mapq,
            min_depth_threshold=min_depth_per_site,
            heterogeneity_vaf_noise_floor=noise_vaf_floor,
            is_targeted_scan=is_targeted,
            effective_min_dissenting_required=effective_min_dissent,
            sam_flag_filter=sam_flag_filter,
            total_positions_scanned=total_scanned_pos,
            masked_positions_skipped=skipped_masked_pos,
            informative_positions_evaluated=num_evaluated,
            dissenting_positions_count=n_dissenting,
            multi_minor_positions_count=multi_minor_positions,
            runtime_seconds=elapsed,
        )

        logger.info(
            f"[{sample_id}] Dissent Screening finished in {elapsed:.2f}s | "
            f"Evaluated: {num_evaluated:,} sites (mean depth={mean_cov:.1f}x, masked={skipped_masked_pos}, "
            f"mode={'TARGETED' if is_targeted else 'GENOME_WIDE'}) | "
            f"Dissenting sites: {n_dissenting}/{effective_min_dissent} req | Point Est: {point_est:.2%} | "
            f"Heterogeneity (p95): {heterogeneity_frac:.2%} | Sufficiency: {model_converged}"
        )

        return estimate, diagnostics, outputs, metadata

    @classmethod
    def load_panel_allele_frequencies(cls, panel_path: Path) -> Dict[int, Dict[str, Any]]:
        """Loads 1-based diagnostic panel sites and population allele frequencies from TSV."""
        if not panel_path.is_file():
            raise DissentExecutionError(f"Diagnostic panel file not found: {panel_path}")

        panel_sites: Dict[int, Dict[str, Any]] = {}
        try:
            with open(panel_path, "r", encoding="utf-8") as f:
                for line in f:
                    line_str = line.strip()
                    if not line_str or line_str.startswith("#"):
                        continue
                    parts = line_str.split("\t")
                    if not parts or not parts[0].isdigit():
                        continue
                    pos = int(parts[0])
                    ref_b = parts[1].upper() if len(parts) >= 2 and parts[1].upper() in BASE_TO_IDX else "N"
                    alt_b = parts[2].upper() if len(parts) >= 3 and parts[2].upper() in BASE_TO_IDX else "N"
                    freqs: List[float] = [0.0, 0.0, 0.0, 0.0]

                    parsed_breakdown = False
                    if len(parts) >= 7 and parts[6].strip().startswith("{"):
                        try:
                            bd = json.loads(parts[6])
                            if isinstance(bd, dict):
                                freqs = [max(0.0, float(bd.get(b, 0.0))) for b in BASES]
                                parsed_breakdown = sum(freqs) > 0.0
                        except (ValueError, TypeError, json.JSONDecodeError):
                            parsed_breakdown = False

                    if not parsed_breakdown:
                        maf = 0.0
                        if len(parts) >= 4:
                            try:
                                maf = float(np.clip(float(parts[3]), 0.0, 0.5))
                            except (ValueError, TypeError):
                                maf = 0.0
                        if ref_b in BASE_TO_IDX:
                            freqs[BASE_TO_IDX[ref_b]] = max(0.0, 1.0 - maf)
                        if alt_b in BASE_TO_IDX and alt_b != ref_b:
                            freqs[BASE_TO_IDX[alt_b]] = max(0.0, maf)

                    total_f = sum(freqs)
                    if total_f > 0.0:
                        freqs = [val / total_f for val in freqs]
                        panel_sites[pos] = {"ref": ref_b, "alt": alt_b, "freqs": freqs}
        except DissentExecutionError:
            raise
        except Exception as exc:
            raise DissentExecutionError(f"Failed loading diagnostic panel {panel_path}: {exc}") from exc

        return panel_sites

    @staticmethod
    def _log_binom_pmf(
        k_int: np.ndarray,
        n_int: np.ndarray,
        p: np.ndarray,
        lf: np.ndarray,
    ) -> np.ndarray:
        """Evaluates Binomial log-PMF using a precomputed log-factorial lookup table (pure NumPy)."""
        log_comb = lf[n_int] - lf[k_int] - lf[n_int - k_int]
        p_safe = np.clip(p, 1e-9, 1.0 - 1e-9)
        return log_comb + k_int * np.log(p_safe) + (n_int - k_int) * np.log(1.0 - p_safe)

    @classmethod
    def _log_folded_binom_pmf(
        cls,
        k_int: np.ndarray,
        n_int: np.ndarray,
        p: np.ndarray,
        lf: np.ndarray,
    ) -> np.ndarray:
        """Evaluates folded Binomial log-PMF for minor allele counts k <= floor(n/2)."""
        ll1 = cls._log_binom_pmf(k_int, n_int, p, lf)
        ll2 = cls._log_binom_pmf(n_int - k_int, n_int, p, lf)
        mx = np.maximum(ll1, ll2)
        ll_sum = mx + np.log(np.exp(ll1 - mx) + np.exp(ll2 - mx))
        return np.where(2 * k_int == n_int, ll1, ll_sum)

    @classmethod
    def execute_damage_aware_mixture_mle(
        cls,
        sample_id: str,
        input_bam: Path,
        reference_fasta: Path,
        panel_path: Path,
        output_dir: Path,
        log_dir: Path,
        expected_contig: Optional[str] = None,
        is_ancient: bool = True,
        end_trim_bp: int = 5,
        damage_trim_bp: int = 10,
        min_base_qual: int = 30,
        min_mapq: int = 30,
        min_depth_per_site: int = 10,
        noise_vaf_floor: float = 0.015,
        custom_masked_regions: Optional[Set[Tuple[int, int]]] = None,
        sam_flag_filter: int = DEFAULT_SAM_FLAG_FILTER,
    ) -> Tuple[ContaminationEstimate, ModelQualityDiagnostics, ContaminationOutputFiles, DissentExecutionMetadata]:
        """Estimates mtDNA contamination via damage-aware folded-binomial phylogenetic mixture MLE."""
        if not input_bam.is_file() or input_bam.stat().st_size == 0:
            raise DissentExecutionError(f"Input BAM file not found or empty: {input_bam}")
        if not reference_fasta.is_file():
            raise DissentExecutionError(f"Reference FASTA missing: {reference_fasta}")

        panel_sites = cls.load_panel_allele_frequencies(panel_path)
        if not panel_sites:
            raise DissentExecutionError(f"No valid diagnostic sites loaded from panel: {panel_path}")

        out_sample_dir = output_dir / sample_id
        out_sample_dir.mkdir(parents=True, exist_ok=True)
        log_dir.mkdir(parents=True, exist_ok=True)

        dissent_tsv_path = out_sample_dir / f"{sample_id}.dissent.tsv"
        masked_regions = custom_masked_regions if custom_masked_regions is not None else DEFAULT_MT_MASKED_REGIONS
        eff_end_trim = max(0, int(end_trim_bp)) if is_ancient else 0
        eff_dmg_trim = max(eff_end_trim, int(damage_trim_bp)) if is_ancient else 0

        logger.info(
            f"[{sample_id}] Starting Track B: Damage-Aware Phylogenetic Mixture MLE "
            f"(ancient={is_ancient}, end_trim={eff_end_trim}bp, dmg_mask={eff_dmg_trim}bp, "
            f"min_BQ={min_base_qual}, min_MAPQ={min_mapq}, min_depth={min_depth_per_site}x, "
            f"panel_sites={len(panel_sites)})..."
        )
        t0 = time.perf_counter()

        try:
            with pysam.AlignmentFile(str(input_bam), "rb") as bam, pysam.FastaFile(str(reference_fasta)) as fa:
                target_contig = (
                    expected_contig if (expected_contig and expected_contig in bam.references) else bam.references[0]
                )
                contig_len = bam.get_reference_length(target_contig)
                ref_contig = target_contig if target_contig in fa.references else fa.references[0]
                ref_seq = fa.fetch(ref_contig, 0, contig_len).upper()

                counts = np.zeros((contig_len, 4), dtype=np.int32)
                for read in bam.fetch(target_contig):
                    if read.flag & sam_flag_filter or read.mapping_quality < min_mapq:
                        continue
                    seq = read.query_sequence
                    quals = read.query_qualities
                    if not seq or quals is None:
                        continue
                    qlen = len(seq)
                    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
                        if rpos < 0 or rpos >= contig_len or quals[qpos] < min_base_qual:
                            continue
                        dist_l = qpos
                        dist_r = (qlen - 1) - qpos
                        if eff_end_trim > 0 and (dist_l < eff_end_trim or dist_r < eff_end_trim):
                            continue
                        b_idx = BASE_TO_IDX.get(seq[qpos].upper())
                        if b_idx is None:
                            continue
                        if eff_dmg_trim > eff_end_trim and rpos < len(ref_seq):
                            ref_b = ref_seq[rpos]
                            if (dist_l < eff_dmg_trim and ref_b == "C" and b_idx == 3) or (
                                dist_r < eff_dmg_trim and ref_b == "G" and b_idx == 0
                            ):
                                continue
                        counts[rpos, b_idx] += 1
        except Exception as exc:
            raise DissentExecutionError(f"Mixture MLE pileup extraction failed for {sample_id}: {exc}") from exc

        masked_arr = np.zeros(contig_len, dtype=bool)
        for start, end in masked_regions:
            s_idx = max(0, start - 1)
            e_idx = min(contig_len, end)
            if s_idx < e_idx:
                masked_arr[s_idx:e_idx] = True

        diag_positions = sorted(p for p in panel_sites if 1 <= p <= contig_len)
        diag_mask = np.zeros(contig_len, dtype=bool)
        for p in diag_positions:
            diag_mask[p - 1] = True

        depths = counts.sum(axis=1)
        major_idx = counts.argmax(axis=1)
        major_cnt = counts[np.arange(contig_len), major_idx]
        minor_cnt_all = depths - major_cnt

        # Estimate empirical substitution-class background error from non-diagnostic monomorphic sites
        mono_mask = (~masked_arr) & (~diag_mask) & (depths >= min_depth_per_site)
        mono_vaf = np.zeros(contig_len, dtype=np.float64)
        mono_vaf[mono_mask] = minor_cnt_all[mono_mask] / depths[mono_mask]
        bg_mask = mono_mask & ((minor_cnt_all < 2) | (mono_vaf < 0.03))

        if bg_mask.any():
            eps_global = float(np.clip(minor_cnt_all[bg_mask].sum() / max(1, depths[bg_mask].sum()), 1e-4, 0.03))
        else:
            eps_global = 0.001

        cg_bg = bg_mask & ((major_idx == 1) | (major_idx == 2))
        at_bg = bg_mask & ((major_idx == 0) | (major_idx == 3))
        eps_cg = (
            float(np.clip(minor_cnt_all[cg_bg].sum() / max(1, depths[cg_bg].sum()), 1e-4, 0.03))
            if cg_bg.any()
            else eps_global
        )
        eps_at = (
            float(np.clip(minor_cnt_all[at_bg].sum() / max(1, depths[at_bg].sum()), 1e-4, 0.03))
            if at_bg.any()
            else eps_global
        )

        # Write per-site diagnostic TSV preserving the 10-column DissentEngine schema
        valid_pos: List[int] = []
        valid_depths: List[int] = []
        valid_major: List[int] = []
        valid_counts: List[np.ndarray] = []
        valid_vafs: List[float] = []
        dissenting_count = 0
        multi_minor_positions = 0
        skipped_masked = 0

        try:
            with open(dissent_tsv_path, "w", newline="", encoding="utf-8") as tsv_f:
                writer = csv.writer(tsv_f, delimiter="\t")
                writer.writerow([
                    "pos",
                    "ref_base",
                    "depth_filtered",
                    "major_allele",
                    "major_count",
                    "minor_allele",
                    "minor_count",
                    "minor_vaf",
                    "is_informative",
                    "is_masked",
                ])

                for pos in diag_positions:
                    idx0 = pos - 1
                    is_masked = bool(masked_arr[idx0])
                    if is_masked:
                        skipped_masked += 1
                        continue
                    ref_base = ref_seq[idx0] if idx0 < len(ref_seq) else panel_sites[pos]["ref"]
                    row_cnt = counts[idx0]
                    depth = int(depths[idx0])
                    if depth < min_depth_per_site:
                        writer.writerow([pos, ref_base, depth, "N", 0, "N", 0, 0.0, False, False])
                        continue

                    order = np.argsort(row_cnt)[::-1]
                    maj_i = int(order[0])
                    min_i = int(order[1])
                    maj_c = int(row_cnt[maj_i])
                    min_c = int(row_cnt[min_i])
                    minor_vaf = float(min_c / depth) if depth > 0 else 0.0
                    is_informative = (minor_vaf >= noise_vaf_floor) and (min_c >= 2)
                    if is_informative:
                        dissenting_count += 1
                    if int(row_cnt[int(order[2])]) >= 2 and (int(row_cnt[int(order[2])]) / depth) >= noise_vaf_floor:
                        multi_minor_positions += 1

                    valid_pos.append(pos)
                    valid_depths.append(depth)
                    valid_major.append(maj_i)
                    valid_counts.append(row_cnt)
                    valid_vafs.append(minor_vaf)

                    writer.writerow([
                        pos,
                        ref_base,
                        depth,
                        BASES[maj_i],
                        maj_c,
                        BASES[min_i],
                        min_c,
                        round(minor_vaf, 5),
                        is_informative,
                        False,
                    ])
        except Exception as exc:
            raise DissentExecutionError(f"Failed writing mixture MLE TSV for {sample_id}: {exc}") from exc

        num_evaluated = len(valid_pos)
        mean_cov = float(np.mean(valid_depths)) if num_evaluated > 0 else 0.0
        heterogeneity_frac = float(np.percentile(valid_vafs, 95)) if num_evaluated > 0 else 0.0
        multi_minor_fraction = (multi_minor_positions / float(num_evaluated)) if num_evaluated > 0 else 0.0
        has_multiple_contaminants = (multi_minor_fraction >= 0.01) and (multi_minor_positions >= 3)

        if num_evaluated < 10:
            elapsed = time.perf_counter() - t0
            logger.warning(
                f"[{sample_id}] Mixture MLE evaluated only {num_evaluated} diagnostic sites "
                f"(< 10 required; mean depth={mean_cov:.1f}x)."
            )
            estimate = ContaminationEstimate(
                point_estimate=0.0,
                ci_lower_95=None,
                ci_upper_95=None,
                method_used=ContaminationMethod.DISSENT_SCREENING,
                cont_deam_prior_estimate=None,
                log_likelihood=None,
                heterogeneity_fraction=heterogeneity_frac,
            )
            diagnostics = ModelQualityDiagnostics(
                mean_depth=mean_cov,
                informative_positions_evaluated=num_evaluated,
                ci_width=None,
                model_converged=False,
                iterations_run=0,
                warn_contaminant_damage_pattern=False,
                possible_multiple_contaminants=has_multiple_contaminants,
                contaminant_haplogroups=[],
                wrapping=WrappingMetadata(),
            )
            outputs = ContaminationOutputFiles(
                schmutzi_ready_bam=None,
                schmutzi_ready_bai=None,
                dissent_tsv=dissent_tsv_path if dissent_tsv_path.is_file() else None,
            )
            metadata = DissentExecutionMetadata(
                min_base_quality=min_base_qual,
                min_mapping_quality=min_mapq,
                min_depth_threshold=min_depth_per_site,
                heterogeneity_vaf_noise_floor=noise_vaf_floor,
                is_targeted_scan=True,
                effective_min_dissenting_required=3,
                sam_flag_filter=sam_flag_filter,
                total_positions_scanned=len(diag_positions),
                masked_positions_skipped=skipped_masked,
                informative_positions_evaluated=num_evaluated,
                dissenting_positions_count=dissenting_count,
                multi_minor_positions_count=multi_minor_positions,
                runtime_seconds=elapsed,
            )
            return estimate, diagnostics, outputs, metadata

        d_depths = np.array(valid_depths, dtype=np.int64)
        k_poly = np.zeros(num_evaluated, dtype=np.int64)
        p_diff = np.zeros(num_evaluated, dtype=np.float64)
        eps_site = np.zeros(num_evaluated, dtype=np.float64)

        for j, pos in enumerate(valid_pos):
            freqs = panel_sites[pos]["freqs"]
            maj = valid_major[j]
            row_cnt = valid_counts[j]
            p_diff[j] = float(np.clip(1.0 - freqs[maj], 0.005, 0.995))
            poly_cnt = sum(int(row_cnt[b]) for b in range(4) if b != maj and freqs[b] > 0.0)
            k_poly[j] = min(poly_cnt, int(d_depths[j]) // 2)
            is_deam_prone = (maj == 1 and freqs[3] > 0.0) or (maj == 2 and freqs[0] > 0.0)
            eps_site[j] = eps_cg if is_deam_prone else eps_at

        max_n = int(d_depths.max())
        lf = np.concatenate([[0.0], np.cumsum(np.log(np.arange(1, max_n + 2, dtype=np.float64)))])
        c_grid = np.linspace(0.0, 0.50, 501)  # 0.1% resolution

        ll_same = cls._log_folded_binom_pmf(k_poly[None, :], d_depths[None, :], eps_site[None, :], lf)
        p_cont = c_grid[:, None] * (1.0 - eps_site[None, :]) + (1.0 - c_grid[:, None]) * eps_site[None, :]
        ll_diff = cls._log_folded_binom_pmf(k_poly[None, :], d_depths[None, :], p_cont, lf)

        term_same = np.log(1.0 - p_diff)[None, :] + ll_same
        term_diff = np.log(p_diff)[None, :] + ll_diff
        mx = np.maximum(term_same, term_diff)
        ll_total = (mx + np.log(np.exp(term_same - mx) + np.exp(term_diff - mx))).sum(axis=1)

        best_idx = int(np.argmax(ll_total))
        point_est = float(c_grid[best_idx])
        best_ll = float(ll_total[best_idx])
        in_ci = c_grid[ll_total >= best_ll - 1.92]
        ci_low = float(in_ci[0])
        ci_high = float(in_ci[-1])
        ci_width = max(0.0, ci_high - ci_low)
        elapsed = time.perf_counter() - t0

        estimate = ContaminationEstimate(
            point_estimate=point_est,
            ci_lower_95=ci_low,
            ci_upper_95=ci_high,
            method_used=ContaminationMethod.DISSENT_SCREENING,
            cont_deam_prior_estimate=None,
            log_likelihood=best_ll,
            heterogeneity_fraction=heterogeneity_frac,
        )

        diagnostics = ModelQualityDiagnostics(
            mean_depth=mean_cov,
            informative_positions_evaluated=num_evaluated,
            ci_width=ci_width,
            model_converged=True,
            iterations_run=len(c_grid),
            warn_contaminant_damage_pattern=False,
            possible_multiple_contaminants=has_multiple_contaminants,
            contaminant_haplogroups=[],
            wrapping=WrappingMetadata(),
        )

        outputs = ContaminationOutputFiles(
            schmutzi_ready_bam=None,
            schmutzi_ready_bai=None,
            dissent_tsv=dissent_tsv_path if dissent_tsv_path.is_file() else None,
        )

        metadata = DissentExecutionMetadata(
            min_base_quality=min_base_qual,
            min_mapping_quality=min_mapq,
            min_depth_threshold=min_depth_per_site,
            heterogeneity_vaf_noise_floor=noise_vaf_floor,
            is_targeted_scan=True,
            effective_min_dissenting_required=3,
            sam_flag_filter=sam_flag_filter,
            total_positions_scanned=len(diag_positions),
            masked_positions_skipped=skipped_masked,
            informative_positions_evaluated=num_evaluated,
            dissenting_positions_count=dissenting_count,
            multi_minor_positions_count=multi_minor_positions,
            runtime_seconds=elapsed,
        )

        logger.info(
            f"[{sample_id}] Mixture MLE finished in {elapsed:.2f}s | "
            f"Contamination: {point_est:.2%} (95% CI: [{ci_low:.2%}, {ci_high:.2%}], width={ci_width:.2%}, "
            f"sites={num_evaluated}/{len(diag_positions)}, mean depth={mean_cov:.1f}x, "
            f"eps_cg={eps_cg:.4f}, eps_at={eps_at:.4f}, dissent_sites={dissenting_count})"
        )

        return estimate, diagnostics, outputs, metadata

    @classmethod
    def run(
        cls,
        sample_id: str,
        input_bam: Path,
        reference_fasta: Path,
        output_dir: Path,
        policy: Optional[Any] = None,
        expected_contig: Optional[str] = None,
        log_dir: Optional[Path] = None,
        is_ancient: bool = True,
        panel_path: Optional[Path] = None,
        **kwargs: Any,
    ) -> Tuple[ContaminationEstimate, ModelQualityDiagnostics, Optional[Path]]:
        """Adapter matching the orchestrator interface: dispatches Mixture MLE when enabled or legacy dissent scan."""
        actual_log_dir = log_dir or (output_dir / sample_id / "logs")

        min_bq = getattr(policy, "min_base_quality", 30) if policy else 30
        min_mapq = getattr(policy, "min_mapping_quality", 30) if policy else 30
        min_depth = getattr(policy, "min_depth_per_site", 10) if policy else 10
        noise_floor = getattr(policy, "noise_vaf_floor", 0.015) if policy else 0.015
        base_min_dissent = getattr(policy, "base_min_dissenting_sites", 3) if policy else 3
        target_positions = getattr(policy, "target_positions", None) if policy else None

        use_mixture_mle = bool(getattr(policy, "use_mixture_mle", True)) if policy else False
        raw_panel = panel_path or (getattr(policy, "diagnostic_panel_path", None) if policy else None)
        resolved_panel = Path(raw_panel) if raw_panel else None
        end_trim_bp = int(getattr(policy, "end_trim_bp", 5)) if policy else 5
        damage_trim_bp = int(getattr(policy, "damage_trim_bp", 10)) if policy else 10

        if (
            use_mixture_mle
            and resolved_panel is not None
            and resolved_panel.is_file()
            and target_positions is None
        ):
            estimate, diagnostics, outputs, _ = cls.execute_damage_aware_mixture_mle(
                sample_id=sample_id,
                input_bam=input_bam,
                reference_fasta=reference_fasta,
                panel_path=resolved_panel,
                output_dir=output_dir,
                log_dir=actual_log_dir,
                expected_contig=expected_contig,
                is_ancient=is_ancient,
                end_trim_bp=end_trim_bp,
                damage_trim_bp=damage_trim_bp,
                min_base_qual=min_bq,
                min_mapq=min_mapq,
                min_depth_per_site=min_depth,
                noise_vaf_floor=noise_floor,
            )
            # Fall back to legacy genome-wide scan on short non-rCRS contigs with < 10 panel sites
            if diagnostics.informative_positions_evaluated >= 10:
                return estimate, diagnostics, outputs.dissent_tsv
            logger.info(
                f"[{sample_id}] Fewer than 10 panel sites evaluated ({diagnostics.informative_positions_evaluated}); "
                "falling back to genome-wide allelic dissent scan."
            )

        estimate, diagnostics, outputs, _ = cls.execute_dissent_screening(
            sample_id=sample_id,
            input_bam=input_bam,
            reference_fasta=reference_fasta,
            output_dir=output_dir,
            log_dir=actual_log_dir,
            expected_contig=expected_contig,
            min_base_qual=min_bq,
            min_mapq=min_mapq,
            min_depth_per_site=min_depth,
            noise_vaf_floor=noise_floor,
            base_min_dissenting_sites=base_min_dissent,
            target_positions=target_positions,
        )

        return estimate, diagnostics, outputs.dissent_tsv