# Author: Naveen Duhan
# Created: 2025-07-20

"""
CodonLens: Coding-sequence validation, codon-usage and multi-host adaptation analysis,
comparative and phylogenetic inference, and constrained synonymous sequence design.
"""

from .__version__ import __author__, __email__, __version__
from .aggregation import CDSAggregator, IsolateAnalysis
from .analyzer import AnalysisConfig, CodonAnalyzer, analyzer_from_reference_files
from .comparative import ComparativeAnalyzer
from .constants import OPTIMIZATION_PRESETS
from .exceptions import (
    AnalysisError,
    CodonLensError,
    OptionalDependencyError,
    ReferenceDataError,
    SequenceValidationError,
)
from .genetic_code import GeneticCode
from .metrics import (
    AdaptationMetrics,
    CodonUsageMetrics,
    CompositionMetrics,
    EvolutionaryMetrics,
    HostComparator,
    PairMetrics,
)
from .models import AnalysisResult, SequenceRecord, ValidationConfig, ValidationIssue, ValidationReport
from .optimizer import (
    CodonOptimizer,
    OptimizationCandidate,
    OptimizationConfig,
    OptimizationResult,
    five_prime_stem_score,
)
from .parsers import SequenceParser
from .phylo_visualization import ETE3TreePlotter
from .phylogenetics import (
    PhylogeneticAnalyzer,
    PhylogeneticComparator,
    PhylogenyResult,
    TemporalAnalyzer,
    TemporalSignalResult,
)
from .references import ReferenceManager, ReferenceProfile
from .reporting import ReportGenerator
from .validation import SequenceValidator
from .visualization import PlotManager, PublicationPlotManager


def main(argv=None):
    """
    Lazy package-level CLI entry point (`codonlens = "codonlens:main"`).

    Args:
        argv (list[str] | None): Command-line arguments to parse. Defaults to None, which reads sys.argv.

    Returns:
        int: Process exit status code returned by the CLI dispatcher.
    """

    from codonlens.cli import main as cli_main

    return cli_main(argv)


__all__ = [
    "OPTIMIZATION_PRESETS",
    "AdaptationMetrics",
    "AnalysisConfig",
    "AnalysisError",
    "AnalysisResult",
    "CDSAggregator",
    "CodonAnalyzer",
    "CodonLensError",
    "CodonOptimizer",
    "CodonUsageMetrics",
    "ComparativeAnalyzer",
    "CompositionMetrics",
    "ETE3TreePlotter",
    "EvolutionaryMetrics",
    "GeneticCode",
    "HostComparator",
    "IsolateAnalysis",
    "OptionalDependencyError",
    "OptimizationCandidate",
    "OptimizationConfig",
    "OptimizationResult",
    "PairMetrics",
    "PhylogeneticAnalyzer",
    "PhylogeneticComparator",
    "PhylogenyResult",
    "PlotManager",
    "PublicationPlotManager",
    "ReferenceDataError",
    "ReferenceManager",
    "ReferenceProfile",
    "ReportGenerator",
    "SequenceParser",
    "SequenceRecord",
    "SequenceValidationError",
    "SequenceValidator",
    "TemporalAnalyzer",
    "TemporalSignalResult",
    "ValidationConfig",
    "ValidationIssue",
    "ValidationReport",
    "__author__",
    "__email__",
    "__version__",
    "analyzer_from_reference_files",
    "five_prime_stem_score",
    "main",
]
