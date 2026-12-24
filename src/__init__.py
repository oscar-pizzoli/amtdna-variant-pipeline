"""
Mitochondrial DNA (mtDNA) Variant Calling, Authenticity and Haplogrouping Pipeline.

Modular architecture:
- utils: Unified configuration, logging, progress bars, and shared helpers
- modules.alignment: Reference genome verification & BWA mapping & deduplication
- modules.preprocessing: FASTQ discovery & integrity & adapter trimming
- modules.damage: aDNA damage quantification, rescaling & PMD scoring
- modules.contamination: Two-tier contamination estimation (Schmutzi / Dissent)
- modules.consensus: Dual-stream consensus assembly & heteroplasmy calling
- modules.haplogrouping: HaploGrep3 classification & phylogenetic audit
- modules.synthesis: Forensic synthesis, contract aggregation & cohort deliverables
"""

from src import modules, utils

__all__ = [
    "utils",
    "modules",
]
