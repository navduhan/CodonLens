# Author: Naveen Duhan
# Created: 2025-07-20

"""
Multi-host codon-usage similarity and distance calculators.

Compares query sense-codon profiles against one or more host references using CAI,
synonymous RCDI, 59-codon Similarity Index (SiD), RSCU Euclidean distance, cosine
similarity, Jensen-Shannon divergence, Pearson/Spearman correlation, and a bounded
four-metric composite adaptation score.
"""

import math
from collections.abc import Mapping, Sequence

from codonlens.genetic_code import GeneticCode
from codonlens.metrics.adaptation import AdaptationMetrics
from codonlens.metrics.usage import CodonUsageMetrics


def _pearson(left: Sequence[float], right: Sequence[float]) -> float:
    """
    Compute sample Pearson correlation coefficient without external dependencies.
    """

    if len(left) != len(right) or not left:
        return 0.0
    left_mean, right_mean = sum(left) / len(left), sum(right) / len(right)
    numerator = sum((a - left_mean) * (b - right_mean) for a, b in zip(left, right, strict=True))
    denominator = math.sqrt(
        sum((a - left_mean) ** 2 for a in left) * sum((b - right_mean) ** 2 for b in right)
    )
    return numerator / denominator if denominator else 0.0


def _ranks(values: Sequence[float]) -> list[float]:
    """
    Assign average 1-based tie-adjusted ranks to a numeric sequence.
    """

    ordered = sorted(range(len(values)), key=lambda idx: values[idx])
    ranks = [0.0] * len(values)
    start = 0
    while start < len(ordered):
        end = start + 1
        while end < len(ordered) and values[ordered[end]] == values[ordered[start]]:
            end += 1
        rank = (start + end - 1) / 2.0 + 1.0
        for idx in ordered[start:end]:
            ranks[idx] = rank
        start = end
    return ranks


class HostComparator:
    """
    Compare query codon usage against one or more host reference count/frequency profiles.
    """

    def __init__(self, genetic_code: GeneticCode | None = None):
        """
        Initialize shared codon-usage and adaptation calculators for host comparisons.
        """

        self.genetic_code = genetic_code or GeneticCode.from_ncbi(1)
        self.usage = CodonUsageMetrics(self.genetic_code)
        self.adaptation = AdaptationMetrics(self.genetic_code)

    def compare(self, codons: list[str], reference: Mapping[str, float]) -> dict[str, float]:
        """
        Compute multi-metric similarity and adaptation scores against a single host profile.

        Args:
            codons (list[str]): Sense codons of the query coding sequence.
            reference (Mapping[str, float]): Host reference codon frequency profile to score against.

        Returns:
            dict[str, float]: Similarity and adaptation scores (CAI, RCDI, SiD, and distance measures) against
                the host profile.
        """

        keys = sorted(codon for codon, aa in self.genetic_code.forward_table.items() if aa != "*")
        query_frequency = self.usage.frequencies(codons)
        reference_total = sum(max(0.0, float(reference.get(key, 0.0))) for key in keys)
        ref_frequency = {
            key: max(0.0, float(reference.get(key, 0.0))) / reference_total if reference_total else 0.0
            for key in keys
        }

        query = [query_frequency.get(key, 0.0) for key in keys]
        target = [ref_frequency[key] for key in keys]

        dot = sum(a * b for a, b in zip(query, target, strict=True))
        norm = math.sqrt(sum(a * a for a in query) * sum(b * b for b in target))
        cosine = dot / norm if norm else 0.0
        euclidean = math.sqrt(sum((a - b) ** 2 for a, b in zip(query, target, strict=True)))
        midpoint = [(a + b) / 2.0 for a, b in zip(query, target, strict=True)]

        def kl(values: Sequence[float], mean: Sequence[float]) -> float:
            """
            Compute the base-2 Kullback-Leibler divergence of values from mean.

            Args:
                values (Sequence[float]): Probability distribution of the query.
                mean (Sequence[float]): Reference distribution to measure divergence from.

            Returns:
                float: Kullback-Leibler divergence in bits, skipping non-positive entries.
            """
            return sum(
                val * math.log(val / avg, 2)
                for val, avg in zip(values, mean, strict=True)
                if val > 0 and avg > 0
            )

        jsd = (kl(query, midpoint) + kl(target, midpoint)) / 2.0
        weights = self.adaptation.weights_from_counts(reference)
        query_rscu = self.usage.rscu(codons)
        reference_rscu = self.usage.rscu_from_counts(reference)
        rscu_distance = math.sqrt(
            sum((query_rscu.get(key, 0.0) - reference_rscu.get(key, 0.0)) ** 2 for key in keys)
        )
        sid_similarity, sid_distance = self.sid(query_rscu, reference_rscu)
        pearson = _pearson(query, target)
        spearman = _pearson(_ranks(query), _ranks(target))
        cai = self.adaptation.cai(codons, weights)
        rcdi = self.adaptation.rcdi(codons, ref_frequency)
        composite = max(
            0.0,
            min(1.0, (cai + cosine + (pearson + 1.0) / 2.0 + (1.0 - min(1.0, jsd))) / 4.0),
        )

        return {
            "cai": cai,
            "rcdi": rcdi,
            "rscu_distance": rscu_distance,
            "sid_similarity": sid_similarity,
            "sid_distance": sid_distance,
            "cosine_similarity": cosine,
            "euclidean_distance": euclidean,
            "jensen_shannon_divergence": jsd,
            "pearson_correlation": pearson,
            "spearman_correlation": spearman,
            "composite_adaptation_score": composite,
        }

    def sid(
        self,
        query_rscu: Mapping[str, float],
        reference_rscu: Mapping[str, float],
    ) -> tuple[float, float]:
        """
        Compute Zhou et al. (2013) 59-degenerate-codon RSCU cosine similarity R and SiD = (1 - R) / 2.

        Args:
            query_rscu (Mapping[str, float]): RSCU values of the query sequence over the 59 degenerate codons.
            reference_rscu (Mapping[str, float]): RSCU values of the host reference over the same 59 degenerate
                codons.

        Returns:
            tuple[float, float]: Cosine similarity R and the derived similarity index SiD = (1 - R) / 2.
        """

        codons = sorted(
            codon
            for aa, family in self.genetic_code.synonymous_codons.items()
            if aa != "*" and len(family) > 1
            for codon in family
        )
        query = [float(query_rscu.get(codon, 0.0)) for codon in codons]
        target = [float(reference_rscu.get(codon, 0.0)) for codon in codons]
        numerator = sum(left * right for left, right in zip(query, target, strict=True))
        denominator = math.sqrt(sum(val * val for val in query) * sum(val * val for val in target))
        similarity = numerator / denominator if denominator else 0.0
        return similarity, (1.0 - similarity) / 2.0

    def compare_many(
        self,
        codons: list[str],
        references: Mapping[str, Mapping[str, float]],
    ) -> dict[str, dict[str, float]]:
        """
        Compare query codons against a dictionary of named host reference profiles.

        Args:
            codons (list[str]): Sense codons of the query coding sequence.
            references (Mapping[str, Mapping[str, float]]): Mapping from host name to that host's codon
                frequency profile.

        Returns:
            dict[str, dict[str, float]]: Mapping from host name to that host's similarity and adaptation scores.
        """

        return {name: self.compare(codons, ref) for name, ref in references.items()}
