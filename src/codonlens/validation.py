# Author: Naveen Duhan
# Created: 2025-07-20

"""
Coding-sequence normalization and quality-control checks.

Validates alphabet integrity, RNA-to-DNA conversion, reading-frame offsets, triplet
divisibility, start/stop boundaries, internal stops, per-record transl_table qualifiers,
partial-CDS flags, and annotated /translation parity.
"""

import re
from typing import Literal, cast

from codonlens.exceptions import ReferenceDataError, SequenceValidationError
from codonlens.genetic_code import GeneticCode
from codonlens.models import SequenceRecord, ValidationConfig, ValidationIssue, ValidationReport

IUPAC_DNA = frozenset("ACGTRYSWKMBDHVN")


class SequenceValidator:
    """
    Validate and normalize coding-sequence records against a ValidationConfig policy.
    """

    def __init__(self, config=None):
        """
        Initialize the validator and cache its default NCBI translation table.

        Args:
            config (ValidationConfig | None): Validation settings (defaults to strict table 1).
        """

        self.config = config or ValidationConfig()
        self.genetic_code = GeneticCode.from_ncbi(self.config.genetic_code)

    def _resolve_genetic_code(self, record, issues):
        """
        Determine the active translation table from record metadata or validator settings.
        """

        raw_tt = record.metadata.get("transl_table")
        if raw_tt is None or str(raw_tt).strip() == "":
            return self.genetic_code

        try:
            annotated_table = int(str(raw_tt).strip())
            record_code = GeneticCode.from_ncbi(annotated_table)
        except (ValueError, ReferenceDataError):
            issues.append(
                ValidationIssue(
                    "invalid_genetic_code",
                    f"Sequence metadata specifies unsupported transl_table={raw_tt!r}.",
                    "error",
                )
            )
            return self.genetic_code

        if self.config.respect_record_genetic_code:
            return record_code

        if annotated_table != self.genetic_code.table_id:
            issues.append(
                ValidationIssue(
                    "genetic_code_mismatch",
                    f"Sequence specifies transl_table={annotated_table}, which conflicts with "
                    f"configured genetic code {self.genetic_code.table_id}.",
                    "error",
                )
            )
        return self.genetic_code

    def validate(self, record: SequenceRecord, *, raise_on_error: bool = False) -> ValidationReport:
        """
        Normalize one sequence record and evaluate all configured quality checks.

        Args:
            record (SequenceRecord): Input coding sequence and optional feature metadata.
            raise_on_error (bool): Raise SequenceValidationError when any error-level issue occurs.

        Returns:
            ValidationReport: Normalized sequence string and structured validation issues.
        """

        raw = re.sub(r"\s+", "", record.sequence).upper()
        issues: list[ValidationIssue] = []
        effective_code = self._resolve_genetic_code(record, issues)

        if not raw:
            issues.append(ValidationIssue("empty_sequence", "The sequence is empty.", "error"))
            return self._finish(
                record.identifier,
                raw,
                issues,
                raise_on_error,
                genetic_code=effective_code.table_id,
            )

        # Normalize RNA bases and check IUPAC nucleotide alphabet

        if "U" in raw:
            severity = cast(Literal["warning", "error"], "warning" if self.config.convert_rna else "error")
            msg = "RNA base U was detected." + (" It was converted to T." if self.config.convert_rna else "")
            issues.append(ValidationIssue("rna_input", msg, severity))
            if self.config.convert_rna:
                raw = raw.replace("U", "T")

        invalid = [(idx, base) for idx, base in enumerate(raw) if base not in IUPAC_DNA]
        for idx, base in invalid[:25]:
            issues.append(
                ValidationIssue("invalid_character", f"Unsupported nucleotide {base!r}.", "error", idx)
            )
        if len(invalid) > 25:
            issues.append(
                ValidationIssue(
                    "invalid_character_limit",
                    f"{len(invalid) - 25} additional invalid symbols were omitted.",
                    "error",
                )
            )

        # Check GenBank/GFF3 partial-boundary and pseudogene flags

        partial_5prime = bool(record.metadata.get("partial_5prime"))
        partial_3prime = bool(record.metadata.get("partial_3prime"))
        is_pseudo = bool(record.metadata.get("pseudo"))

        if is_pseudo:
            pseudo_sev = cast(Literal["warning", "error"], "warning" if self.config.allow_partial else "error")
            issues.append(
                ValidationIssue(
                    "pseudogene",
                    "Annotated feature is marked as /pseudo or /pseudogene.",
                    pseudo_sev,
                )
            )

        if partial_5prime:
            p5_sev = cast(
                Literal["warning", "error"],
                "error" if (self.config.require_start and not self.config.allow_partial) else "warning",
            )
            issues.append(
                ValidationIssue(
                    "partial_5prime",
                    "Annotated coding feature is 5'-partial; enable allow_partial/--partial for partial CDSs.",
                    p5_sev,
                    0,
                )
            )

        if partial_3prime:
            p3_sev = cast(
                Literal["warning", "error"],
                "error" if (self.config.require_stop and not self.config.allow_partial) else "warning",
            )
            issues.append(
                ValidationIssue(
                    "partial_3prime",
                    "Annotated coding feature is 3'-partial; enable allow_partial/--partial for partial CDSs.",
                    p3_sev,
                    len(raw),
                )
            )

        # Evaluate reading-frame offset, triplet divisibility, and IUPAC ambiguity

        framed = raw[self.config.reading_frame :]
        if self.config.reading_frame and len(raw) <= self.config.reading_frame:
            issues.append(
                ValidationIssue(
                    "invalid_reading_frame",
                    "The reading-frame offset removes the complete sequence.",
                    "error",
                )
            )

        remainder = len(framed) % 3
        if remainder:
            rem_sev = cast(Literal["warning", "error"], "warning" if self.config.allow_partial else "error")
            issues.append(
                ValidationIssue(
                    "incomplete_codon",
                    f"Sequence length in frame leaves {remainder} trailing nucleotide(s).",
                    rem_sev,
                    len(raw) - remainder,
                )
            )

        codons = [framed[idx : idx + 3] for idx in range(0, len(framed) - 2, 3)]
        ambiguous = [(idx, codon) for idx, codon in enumerate(codons) if set(codon) - set("ACGT")]
        for idx, codon in ambiguous:
            amb_sev = cast(
                Literal["warning", "error"],
                "error" if self.config.ambiguous_policy == "reject" else "warning",
            )
            action = {
                "reject": "rejected",
                "skip": "skipped",
                "allow": "accepted (excluded from unambiguous codon metrics)",
            }[self.config.ambiguous_policy]
            issues.append(
                ValidationIssue(
                    "ambiguous_codon",
                    f"Ambiguous codon {codon} will be {action}.",
                    amb_sev,
                    self.config.reading_frame + idx * 3,
                )
            )

        # Check start codon, terminal stop, internal stops, and annotated /translation parity

        if codons:
            if (
                self.config.require_start
                and not self.config.allow_partial
                and codons[0] not in effective_code.start_codons
            ):
                issues.append(
                    ValidationIssue(
                        "missing_start",
                        f"First codon {codons[0]} is not a start codon for genetic code "
                        f"{effective_code.table_id}.",
                        "error",
                        self.config.reading_frame,
                    )
                )

            if (
                self.config.require_stop
                and not self.config.allow_partial
                and codons[-1] not in effective_code.stop_codons
            ):
                issues.append(
                    ValidationIssue(
                        "missing_stop",
                        f"Final codon {codons[-1]} is not a stop codon for genetic code "
                        f"{effective_code.table_id}.",
                        "error",
                        self.config.reading_frame + (len(codons) - 1) * 3,
                    )
                )

            for idx, codon in enumerate(codons[:-1]):
                if codon in effective_code.stop_codons:
                    issues.append(
                        ValidationIssue(
                            "internal_stop",
                            f"Internal stop codon {codon} was found.",
                            "error",
                            self.config.reading_frame + idx * 3,
                        )
                    )

            expected_aa = record.metadata.get("translation")
            if (
                isinstance(expected_aa, str)
                and expected_aa
                and not invalid
                and not ambiguous
                and not is_pseudo
                and not record.metadata.get("has_translation_exception")
                and self.config.reading_frame == 0
            ):
                coding_codons = (
                    codons[:-1]
                    if (codons[-1] in effective_code.stop_codons and not partial_3prime)
                    else codons
                )
                actual_aa = "".join(effective_code.translate(codon) or "X" for codon in coding_codons)
                matches = len(actual_aa) == len(expected_aa) and (
                    actual_aa == expected_aa
                    or (
                        not partial_5prime
                        and bool(coding_codons)
                        and coding_codons[0] in effective_code.start_codons
                        and expected_aa.startswith("M")
                        and actual_aa[1:] == expected_aa[1:]
                    )
                )
                if not matches:
                    issues.append(
                        ValidationIssue(
                            "translation_mismatch",
                            f"Translated sequence (length {len(actual_aa)}) does not match annotated "
                            f"/translation qualifier (length {len(expected_aa)}) under genetic code "
                            f"{effective_code.table_id}.",
                            "error",
                        )
                    )

        return self._finish(
            record.identifier,
            raw,
            issues,
            raise_on_error,
            genetic_code=effective_code.table_id,
        )

    def _finish(self, identifier, sequence, issues, raise_on_error, *, genetic_code=None):
        """
        Construct a ValidationReport and raise SequenceValidationError if requested.
        """

        resolved_code = genetic_code if genetic_code is not None else self.config.genetic_code
        report = ValidationReport(identifier, sequence, issues, resolved_code, self.config.reading_frame)
        if raise_on_error and not report.is_valid:
            raise SequenceValidationError("; ".join(issue.message for issue in report.errors))
        return report
