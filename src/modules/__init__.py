"""
mtDNA Analysis Pipeline Analytical Modules.

Contains all 8 domain modules:
- alignment: Reference management, BWA mapping, deduplication, filtering, and QC
- preprocessing: Sample discovery, integrity verification, FASTQ trimming/merging
- damage: mapDamage2 estimation, quality rescaling, and PMD scoring
- contamination: FastScreen, Schmutzi MCMC Bayesian modeling, and DissentEngine
- consensus: Dual-stream pileup extraction, heteroplasmy calling, and consensus assembly
- haplogrouping: HaploGrep3 classification, Phylotree alignment, and cross-block audit
- synthesis: Forensic contract aggregation, provenance verification, and deliverable packaging
"""

from src.modules import (
    alignment,
    consensus,
    contamination,
    damage,
    haplogrouping,
    preprocessing,
    synthesis,
)

__all__ = [
    "alignment",
    "preprocessing",
    "damage",
    "contamination",
    "consensus",
    "haplogrouping",
    "synthesis",
]
