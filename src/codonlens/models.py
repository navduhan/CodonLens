# Author: Naveen Duhan
# Created: 2025-07-20

"""
Core dataclasses for coding-sequence records, validation policies, diagnostic findings,
and per-sequence analysis outputs in CodonLens.
"""

from dataclasses import asdict, dataclass, field
from typing import Any, Literal


@dataclass
class SequenceRecord:
    """
    Container for one coding sequence and its associated sample or feature metadata.
    """

    identifier: str
    sequence: str
    description: str = ""
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self):
        """
        Convert the sequence record into a JSON-serializable dictionary.

        Returns:
            dict[str, Any]: Serialized sequence record fields.
        """

        return asdict(self)


@dataclass(init=False)
class ValidationConfig:
    """
    Configuration governing sequence normalization, translation-table resolution, and boundary checks.

    Reading frames use 0-based nucleotide offsets (0, 1, or 2). When genetic_code is left as None,
    table 1 is used by default while per-record transl_table qualifiers are honored automatically.
    Passing an explicit integer genetic_code enforces that table and flags conflicting transl_table
    annotations as errors unless respect_record_genetic_code=True is set.
    """

    reading_frame: Literal[0, 1, 2]
    genetic_code: int
    require_start: bool
    require_stop: bool
    ambiguous_policy: Literal["reject", "skip", "allow"]
    allow_partial: bool
    convert_rna: bool
    respect_record_genetic_code: bool

    def __init__(
        self,
        reading_frame=0,
        genetic_code=None,
        require_start=True,
        require_stop=True,
        ambiguous_policy="reject",
        allow_partial=False,
        convert_rna=True,
        respect_record_genetic_code=None,
    ):
        self.reading_frame = reading_frame
        if genetic_code is None:
            self.genetic_code = 1
            self.respect_record_genetic_code = (
                True if respect_record_genetic_code is None else bool(respect_record_genetic_code)
            )
        else:
            self.genetic_code = int(genetic_code)
            self.respect_record_genetic_code = (
                False if respect_record_genetic_code is None else bool(respect_record_genetic_code)
            )

        self.require_start = bool(require_start)
        self.require_stop = bool(require_stop)
        self.ambiguous_policy = ambiguous_policy
        self.allow_partial = bool(allow_partial)
        self.convert_rna = bool(convert_rna)


@dataclass
class ValidationIssue:
    """
    Single validation warning or error with an optional 0-based nucleotide coordinate.
    """

    code: str
    message: str
    severity: Literal["warning", "error"]
    position: int | None = None


@dataclass
class ValidationReport:
    """
    Normalized nucleotide sequence paired with all collected validation findings.
    """

    identifier: str
    normalized_sequence: str
    issues: list[ValidationIssue] = field(default_factory=list)
    genetic_code: int = 1
    reading_frame: int = 0

    @property
    def is_valid(self):
        """
        Return True when no error-level findings are present.

        Returns:
            bool: True when the report contains no error-level issues.
        """

        return not any(issue.severity == "error" for issue in self.issues)

    @property
    def errors(self):
        """
        Return all error-level validation issues.

        Returns:
            list[ValidationIssue]: All error-level validation issues.
        """

        return [issue for issue in self.issues if issue.severity == "error"]

    @property
    def warnings(self):
        """
        Return all warning-level validation issues.

        Returns:
            list[ValidationIssue]: All warning-level validation issues.
        """

        return [issue for issue in self.issues if issue.severity == "warning"]

    def to_dict(self):
        """
        Serialize the validation report to a JSON-ready dictionary.

        Returns:
            dict[str, Any]: Validity flag and all recorded issues in a JSON-serializable mapping.
        """

        return asdict(self) | {"is_valid": self.is_valid}


@dataclass
class AnalysisResult:
    """
    Complete validation, codon-usage, compositional, sliding-window, and host-comparison outputs
    for a single coding sequence or isolate CDS pool.
    """

    identifier: str
    validation: ValidationReport
    metrics: dict[str, Any]
    codon_counts: dict[str, int]
    rscu: dict[str, float]
    amino_acid_composition: dict[str, float]
    dinucleotide_frequencies: dict[str, float]
    dinucleotide_odds: dict[str, float | None]
    dinucleotide_bias: dict[str, str]
    trinucleotide_frequencies: dict[str, float]
    codon_pair_scores: dict[str, float] = field(default_factory=dict)
    sliding_windows: dict[str, list[dict[str, float]]] = field(default_factory=dict)
    host_comparisons: dict[str, dict[str, float]] = field(default_factory=dict)
    metadata: dict[str, Any] = field(default_factory=dict)
    positional_dinucleotide_odds: dict[str, dict[str, float | None]] = field(default_factory=dict)

    def to_dict(self):
        """
        Serialize nested result fields to a JSON-ready dictionary.

        Returns:
            dict[str, Any]: Identifier, metrics, validation report, and metadata in a JSON-serializable mapping.
        """

        return asdict(self)
