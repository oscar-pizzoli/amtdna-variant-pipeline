"""
Block 8: Forensic Synthesis & Root-of-Trust Packaging Module.
Coordinates contract aggregation, provenance verification, release packaging,
and cohort-wide multi-FASTA / variant summary generation.
"""

from src.modules.synthesis.models import (
    CategorizedWarning,
    FinalVerificationReport,
    MacroComplexCoverageSummary,
    PackagingConfig,
    ProvenanceItem,
    ProvenanceStatus,
    SampleMasterRecord,
    SequencingQCSummary,
    WarningCategory,
    WarningSeverity,
)
from src.modules.synthesis.orchestrator import (
    SynthesisOrchestrator,
    SynthesisOrchestrationError,
)
from src.modules.synthesis.contract_aggregator import (
    ContractAggregator,
    ContractFileSet,
    ContractIngestionError,
)
from src.modules.synthesis.provenance_checker import (
    ProvenanceChecker,
    ProvenanceAuditError,
)
from src.modules.synthesis.coordinate_normalizer import (
    CanonicalMutation,
    CoordinateNormalizer,
    MutationType,
)
from src.modules.synthesis.mutation_cataloguer import (
    MutationCataloguer,
    MutationCatalogError,
)
from src.modules.synthesis.synthesis_packager import (
    SynthesisPackager,
    PackagingExecutionError,
)

__all__ = [
    "SynthesisOrchestrator",
    "SynthesisOrchestrationError",
    "ContractAggregator",
    "ContractFileSet",
    "ContractIngestionError",
    "ProvenanceChecker",
    "ProvenanceAuditError",
    "CoordinateNormalizer",
    "CanonicalMutation",
    "MutationType",
    "MutationCataloguer",
    "MutationCatalogError",
    "SynthesisPackager",
    "PackagingExecutionError",
    "SampleMasterRecord",
    "FinalVerificationReport",
    "ProvenanceItem",
    "ProvenanceStatus",
    "CategorizedWarning",
    "WarningCategory",
    "WarningSeverity",
    "SequencingQCSummary",
    "MacroComplexCoverageSummary",
    "PackagingConfig",
]
