# Author: Naveen Duhan
# Created: 2025-07-20

"""
Boundary-safe adjacent sense-codon pair frequencies, log-odds scores, and sequence
codon-pair bias (CPB) summaries.
"""

import math
from collections import Counter
from collections.abc import Iterable, Mapping

from codonlens.genetic_code import GeneticCode


class PairMetrics:
    """
    Count adjacent sense-codon pairs and compute log-odds codon-pair scores without
    crossing inter-ORF or stop-codon boundaries.
    """

    def __init__(self, genetic_code: GeneticCode | None = None):
        """
        Initialize codon-pair calculators for an active NCBI translation table.
        """

        self.genetic_code = genetic_code or GeneticCode.from_ncbi(1)

    def _split_segments(self, codon_segments: Iterable[Iterable[str]]) -> list[list[str]]:
        """
        Partition codon iterables into contiguous unambiguous sense-codon segments.
        """

        runs: list[list[str]] = []
        for codons in codon_segments:
            current: list[str] = []
            for raw_codon in codons:
                normalized = raw_codon.upper().replace("U", "T")
                if self.genetic_code.translate(normalized) in {None, "*"}:
                    if current:
                        runs.append(current)
                        current = []
                else:
                    current.append(normalized)
            if current:
                runs.append(current)
        return runs

    def frequencies(self, codons: Iterable[str]) -> dict[str, float]:
        """
        Compute adjacent sense-codon pair frequencies ('CODON1-CODON2') in one sequence.

        Args:
            codons (Iterable[str]): Sense codons of one coding sequence, in order.

        Returns:
            dict[str, float]: Mapping from 'CODON1-CODON2' to its relative frequency among all adjacent pairs.
        """

        return self.frequencies_many([codons])

    def frequencies_many(self, codon_segments: Iterable[Iterable[str]]) -> dict[str, float]:
        """
        Compute pooled adjacent sense-codon pair frequencies across multiple coding segments.

        Args:
            codon_segments (Iterable[Iterable[str]]): Sense codons per coding segment, counted without spanning
                segment boundaries.

        Returns:
            dict[str, float]: Mapping from codon pair to pooled relative frequency.
        """

        counts: Counter[str] = Counter()
        for values in self._split_segments(codon_segments):
            counts.update(f"{left}-{right}" for left, right in zip(values, values[1:], strict=False))
        total = sum(counts.values())
        return {pair: count / total for pair, count in sorted(counts.items())} if total else {}

    def scores(self, codons: Iterable[str], *, pseudocount: float = 1e-9) -> dict[str, float]:
        """
        Compute log observed/expected codon-pair scores within a single coding sequence.

        Args:
            codons (Iterable[str]): Sense codons of one coding sequence, in order.
            pseudocount (float): Value added to expected frequencies to avoid division by zero. Defaults to
                1e-9.

        Returns:
            dict[str, float]: Mapping from codon pair to its log observed/expected score.
        """

        return self.scores_many([codons], pseudocount=pseudocount)

    def scores_many(
        self,
        codon_segments: Iterable[Iterable[str]],
        *,
        pseudocount: float = 1e-9,
    ) -> dict[str, float]:
        """
        Compute pooled log observed/expected codon-pair scores across boundary-separated CDSs.

        Args:
            codon_segments (Iterable[Iterable[str]]): Sense codons per coding segment, counted without spanning
                segment boundaries.
            pseudocount (float): Value added to expected frequencies to avoid division by zero. Defaults to
                1e-9.

        Returns:
            dict[str, float]: Mapping from codon pair to its pooled log observed/expected score.
        """

        segments = self._split_segments(codon_segments)
        values = [codon for segment in segments for codon in segment]
        singles = Counter(values)
        pairs = self.frequencies_many(segments)
        total = len(values)
        return (
            {
                pair: math.log(
                    (observed + pseudocount)
                    / ((singles[left] / total) * (singles[right] / total) + pseudocount)
                )
                for pair, observed in pairs.items()
                for left, right in [pair.split("-")]
            }
            if total
            else {}
        )

    def bias(
        self,
        codons: Iterable[str],
        reference_scores: Mapping[str, float] | None = None,
    ) -> float:
        """
        Compute mean codon-pair score across one sequence using intrinsic or reference scores.

        Args:
            codons (Iterable[str]): Sense codons of one coding sequence, in order.
            reference_scores (Mapping[str, float] | None): External codon-pair scores. None derives scores from
                the sequence itself.

        Returns:
            float: Codon pair bias, the mean codon-pair score across the sequence.
        """

        return self.bias_many([codons], reference_scores)

    def bias_many(
        self,
        codon_segments: Iterable[Iterable[str]],
        reference_scores: Mapping[str, float] | None = None,
    ) -> float:
        """
        Compute mean codon-pair score across pooled coding segments without cross-ORF junctions.

        Args:
            codon_segments (Iterable[Iterable[str]]): Sense codons per coding segment, pooled without cross-ORF
                junctions.
            reference_scores (Mapping[str, float] | None): External codon-pair scores. None derives scores from
                the segments themselves.

        Returns:
            float: Codon pair bias pooled across all segments.
        """

        segments = self._split_segments(codon_segments)
        scores = (
            dict(reference_scores) if reference_scores is not None else self.scores_many(segments)
        )
        pairs = [
            f"{left}-{right}"
            for segment in segments
            for left, right in zip(segment, segment[1:], strict=False)
            if f"{left}-{right}" in scores
        ]
        return sum(scores[pair] for pair in pairs) / len(pairs) if pairs else 0.0
