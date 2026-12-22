# Author: Naveen Duhan
# Created: 2025-07-20

"""
Exception hierarchy for sequence validation, reference loading, metric computation,
and optional runtime dependencies in CodonLens.
"""


class CodonLensError(Exception):
    """
    Base exception for all package-level failures in CodonLens.
    """


class SequenceValidationError(CodonLensError, ValueError):
    """
    Raised when an input coding sequence violates configured frame, boundary, or genetic-code checks.
    """


class ReferenceDataError(CodonLensError, ValueError):
    """
    Raised when a codon usage or tRNA reference table is missing, malformed, or incomplete.
    """


class AnalysisError(CodonLensError, ValueError):
    """
    Raised when a codon, evolutionary, or design calculation cannot be completed on the given inputs.
    """


class OptionalDependencyError(CodonLensError, ImportError):
    """
    Raised when a requested export, plotting, or phylogenetic step requires an uninstalled extra or binary.
    """
