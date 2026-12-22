# Author: Naveen Duhan
# Created: 2025-07-20

"""
Reference-dependent translational adaptation estimators.

Computes Sharp & Li CAI in log space with an explicit zero-count floor, sliding-window
and Monte Carlo expected CAI (eCAI), Puigbo synonymous RCDI, dos Reis tRNA Adaptation
Index (tAI) weights from anticodon or codon gene copy counts, and positional metagene
translation-ramp profiles.
"""

import math
import random
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from typing import Literal

from codonlens.exceptions import AnalysisError, ReferenceDataError
from codonlens.genetic_code import GeneticCode

_WC_COMPLEMENT: dict[str, str] = {"A": "T", "T": "A", "C": "G", "G": "C"}

_DEFAULT_TAI_S_VALUES: dict[str, float] = {
    "I:U": 0.0,
    "G:U": 0.41,
    "G:C": 0.0,
    "I:C": 0.28,
    "U:A": 0.0,
    "I:A": 0.9999,
    "C:G": 0.0,
    "U:G": 0.68,
    "L:A": 0.885,
}


def _quantile(sorted_vals: list[float], q: float) -> float:
    """
    Compute linear-interpolated quantile on a pre-sorted non-empty numeric list.
    """

    if len(sorted_vals) == 1:
        return sorted_vals[0]
    pos = q * (len(sorted_vals) - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi or sorted_vals[lo] == sorted_vals[hi]:
        return sorted_vals[lo]
    frac = pos - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


class AdaptationMetrics:
    """
    Calculators for CAI, sliding/simulated CAI, synonymous RCDI, tAI, and metagene ramps.
    """

    def __init__(self, genetic_code: GeneticCode | None = None, *, zero_floor: float = 0.01):
        """
        Initialize adaptation calculators for a translation table and zero-frequency floor.

        Args:
            genetic_code (GeneticCode | None): Translation table (defaults to table 1).
            zero_floor (float): Minimum relative adaptiveness weight in (0, 1] (default: 0.01).
        """

        if not 0 < zero_floor <= 1:
            raise ValueError("zero_floor must be in (0, 1].")
        self.genetic_code = genetic_code or GeneticCode.from_ncbi(1)
        self.zero_floor = zero_floor

    def weights_from_counts(self, counts: Mapping[str, int | float]) -> dict[str, float]:
        """
        Derive within-family relative adaptiveness weights w_c from sense-codon counts.

        Args:
            counts (Mapping[str, int | float]): Reference codon counts, typically from highly expressed genes.

        Returns:
            dict[str, float]: Mapping from codon to relative adaptiveness w_c, scaled to 1.0 for the most
                frequent codon in each family.
        """

        weights: dict[str, float] = {}
        for amino_acid, family in self.genetic_code.synonymous_codons.items():
            if amino_acid == "*":
                continue
            maximum = max(float(counts.get(codon, 0.0)) for codon in family)
            if maximum <= 0:
                weights.update({codon: self.zero_floor for codon in family})
            else:
                weights.update(
                    {
                        codon: max(float(counts.get(codon, 0.0)) / maximum, self.zero_floor)
                        for codon in family
                    }
                )
        return weights

    def cai(self, codons: Iterable[str], weights: Mapping[str, float]) -> float:
        """
        Compute classical Sharp & Li (1987) Codon Adaptation Index as a geometric mean.

        Args:
            codons (Iterable[str]): Sense codon triplets to score.
            weights (Mapping[str, float]): Relative adaptiveness weights per codon.

        Returns:
            float: Codon Adaptation Index, the geometric mean of the per-codon weights.
        """

        values: list[float] = []
        for raw_codon in codons:
            codon = raw_codon.upper().replace("U", "T")
            if self.genetic_code.translate(codon) in {None, "*"}:
                continue
            if codon not in weights:
                continue
            weight = float(weights[codon])
            if weight <= 0:
                raise ReferenceDataError(f"Codon {codon} has a non-positive reference weight.")
            values.append(math.log(weight))

        if not values:
            raise AnalysisError("No eligible sense codons were available for CAI calculation.")
        return math.exp(sum(values) / len(values))

    def sliding_cai(
        self,
        codons: list[str],
        weights: Mapping[str, float],
        *,
        window: int = 30,
        step: int = 1,
    ) -> list[dict[str, float]]:
        """
        Compute CAI across overlapping codon windows along a coding sequence.

        Args:
            codons (list[str]): Sense codons of the coding sequence, in order.
            weights (Mapping[str, float]): Relative adaptiveness weights per codon.
            window (int): Window width in codons. Defaults to 30.
            step (int): Codons advanced between windows. Defaults to 1.

        Returns:
            list[dict[str, float]]: One record per window giving its start codon index and local CAI.
        """

        if window < 1 or step < 1:
            raise ValueError("window and step must be positive integers.")
        if len(codons) < window:
            return [
                {
                    "start_codon": 1.0,
                    "end_codon": float(len(codons)),
                    "cai": self.cai(codons, weights),
                }
            ]
        return [
            {
                "start_codon": float(start + 1),
                "end_codon": float(start + window),
                "cai": self.cai(codons[start : start + window], weights),
            }
            for start in range(0, len(codons) - window + 1, step)
        ]

    def simulated_cai(
        self,
        codons: list[str],
        weights: Mapping[str, float],
        *,
        simulations: int = 1000,
        seed: int = 1,
    ) -> dict[str, float | list[float]]:
        """
        Estimate the null CAI distribution across amino-acid-preserving synonymous shuffles.

        Args:
            codons (list[str]): Sense codons of the observed coding sequence.
            weights (Mapping[str, float]): Relative adaptiveness weights per codon.
            simulations (int): Number of synonymous shuffles drawn. Defaults to 1000.
            seed (int): Random seed controlling the shuffles. Defaults to 1.

        Returns:
            dict[str, float | list[float]]: Observed CAI, null mean, empirical P value, and the 2.5th/97.5th
                percentile interval of the null distribution.
        """

        if simulations < 1:
            raise ValueError("simulations must be positive.")

        rng = random.Random(seed)
        translated = [self.genetic_code.translate(codon) for codon in codons]
        amino_acids = [aa for aa in translated if aa is not None and aa != "*"]
        values = [
            self.cai(
                [rng.choice(self.genetic_code.synonymous_codons[aa]) for aa in amino_acids],
                weights,
            )
            for _ in range(simulations)
        ]
        ordered = sorted(values)
        return {
            "mean": sum(values) / len(values),
            "ci_low": _quantile(ordered, 0.025),
            "ci_high": _quantile(ordered, 0.975),
            "values": values,
        }

    def rcdi(self, codons: Iterable[str], reference_frequencies: Mapping[str, float]) -> float:
        """
        Compute Puigbo et al. (2010) synonymous Relative Codon Deoptimization Index (RCDI).

        Args:
            codons (Iterable[str]): Sense codon triplets to score.
            reference_frequencies (Mapping[str, float]): Host reference codon frequencies.

        Returns:
            float: Relative Codon Deoptimization Index, 1.0 when query usage matches the reference.
        """

        query_counts = Counter(
            normalized
            for raw_codon in codons
            if self.genetic_code.translate(normalized := raw_codon.upper().replace("U", "T"))
            not in {None, "*"}
        )
        total_sense_codons = sum(query_counts.values())
        if not total_sense_codons:
            raise AnalysisError("RCDI requires at least one unambiguous sense codon.")

        ref_values: dict[str, float] = {}
        for raw_codon, val in reference_frequencies.items():
            key = raw_codon.upper().replace("U", "T")
            ref_values[key] = ref_values.get(key, 0.0) + max(0.0, float(val))

        score = 0.0
        for amino_acid, family in self.genetic_code.synonymous_codons.items():
            if amino_acid == "*":
                continue
            degeneracy = len(family)
            q_fam_total = sum(query_counts[codon] for codon in family)
            if q_fam_total == 0:
                continue
            r_fam_total = sum(ref_values.get(codon, 0.0) for codon in family)
            for codon in family:
                count = query_counts[codon]
                if count == 0:
                    continue
                c_fa = count / q_fam_total
                c_fh = (
                    max(ref_values.get(codon, 0.0) / r_fam_total, self.zero_floor / degeneracy)
                    if r_fam_total > 0
                    else 1.0 / degeneracy
                )
                score += (c_fa / c_fh) * (count / total_sense_codons)

        return score

    def tai(self, codons: Iterable[str], trna_weights: Mapping[str, float]) -> float:
        """
        Compute tRNA Adaptation Index (tAI) as a geometric mean over tRNA codon weights.

        Args:
            codons (Iterable[str]): Sense codon triplets to score.
            trna_weights (Mapping[str, float]): Per-codon tRNA availability weights.

        Returns:
            float: tRNA Adaptation Index, the geometric mean of the per-codon tRNA weights.
        """

        return self.cai(codons, trna_weights)

    def tai_weights_from_trna_counts(
        self,
        trna_counts: Mapping[str, int | float],
        *,
        kingdom: Literal["eukaryote", "bacteria"] = "eukaryote",
        input_key: Literal["anticodon", "codon"] = "anticodon",
        s_values: Mapping[str, float] | None = None,
    ) -> dict[str, float]:
        """
        Derive dos Reis et al. (2004) tAI codon weights from tRNA anticodon or codon gene counts.

        Args:
            trna_counts (Mapping[str, int | float]): Gene counts keyed by anticodon or codon.
            kingdom (Literal['eukaryote', 'bacteria']): Organism group selecting the default wobble penalties.
                Defaults to 'eukaryote'.
            input_key (Literal['anticodon', 'codon']): Whether trna_counts is keyed by 'anticodon' or 'codon'.
                Defaults to 'anticodon'.
            s_values (Mapping[str, float] | None): Wobble pairing penalties overriding the kingdom defaults.
                None uses the published values.

        Returns:
            dict[str, float]: Mapping from codon to its normalized tAI weight.
        """

        if kingdom not in {"eukaryote", "bacteria"}:
            raise ValueError(f"Unsupported kingdom: {kingdom!r}")
        if input_key not in {"anticodon", "codon"}:
            raise ValueError(f"Unsupported input_key: {input_key!r}")

        s_penalties = dict(_DEFAULT_TAI_S_VALUES)
        if s_values is not None:
            for key, raw_s in s_values.items():
                if key not in s_penalties:
                    raise ValueError(f"Unsupported wobble penalty key: {key!r}")
                s_val = float(raw_s)
                if not 0.0 <= s_val <= 1.0:
                    raise ValueError(f"Wobble penalty {key!r} must be in [0, 1].")
                s_penalties[key] = s_val

        # Normalize anticodon or codon gene copy counts into 5'->3' anticodon space

        ac_counts: dict[str, float] = {}
        valid_bases = set("ACGT")
        valid_wobble = set("ACGTIL")

        for raw_key, raw_count in trna_counts.items():
            count = float(raw_count)
            if count < 0.0:
                raise ReferenceDataError(f"Negative tRNA gene count for {raw_key!r}: {raw_count}")
            norm_key = raw_key.strip().upper().replace("U", "T")
            if input_key == "anticodon":
                if (
                    len(norm_key) != 3
                    or norm_key[0] not in valid_wobble
                    or set(norm_key[1:]) - valid_bases
                ):
                    raise ReferenceDataError(f"Invalid 5'->3' anticodon key: {raw_key!r}")
                ac_counts[norm_key] = ac_counts.get(norm_key, 0.0) + count
            else:
                if len(norm_key) != 3 or set(norm_key) - valid_bases:
                    raise ReferenceDataError(f"Invalid codon key: {raw_key!r}")
                if self.genetic_code.translate(norm_key) == "*":
                    continue
                anticodon = (
                    _WC_COMPLEMENT[norm_key[2]]
                    + _WC_COMPLEMENT[norm_key[1]]
                    + _WC_COMPLEMENT[norm_key[0]]
                )
                ac_counts[anticodon] = ac_counts.get(anticodon, 0.0) + count

        # Apply Watson-Crick and wobble pairing weights W_i across sense codons

        abs_weights: dict[str, float] = {}
        for codon, aa in sorted(self.genetic_code.forward_table.items()):
            if aa == "*":
                continue
            stem = _WC_COMPLEMENT[codon[1]] + _WC_COMPLEMENT[codon[0]]
            count_ai = ac_counts.get("A" + stem, 0.0) + ac_counts.get("I" + stem, 0.0)
            count_g = ac_counts.get("G" + stem, 0.0)
            count_c = ac_counts.get("C" + stem, 0.0)
            count_t = ac_counts.get("T" + stem, 0.0)
            third = codon[2]

            if third == "T":
                w_val = (1.0 - s_penalties["I:U"]) * count_ai + (1.0 - s_penalties["G:U"]) * count_g
            elif third == "C":
                w_val = (1.0 - s_penalties["G:C"]) * count_g + (1.0 - s_penalties["I:C"]) * count_ai
            elif third == "A":
                w_val = (1.0 - s_penalties["U:A"]) * count_t + (1.0 - s_penalties["I:A"]) * count_ai
                if kingdom == "bacteria" and codon == "ATA":
                    w_val += (1.0 - s_penalties["L:A"]) * (
                        ac_counts.get("LAT", 0.0) + ac_counts.get("CAT", 0.0)
                    )
            else:
                w_val = (1.0 - s_penalties["C:G"]) * count_c + (1.0 - s_penalties["U:G"]) * count_t
            abs_weights[codon] = w_val

        max_w = max(abs_weights.values(), default=0.0)
        if max_w <= 0.0:
            raise ReferenceDataError(
                "tRNA counts yielded no positive sense-codon adaptiveness weights."
            )

        positive_rel = {codon: w_val / max_w for codon, w_val in abs_weights.items() if w_val > 0.0}
        geo_mean = math.exp(sum(math.log(val) for val in positive_rel.values()) / len(positive_rel))
        zero_weight = max(geo_mean, self.zero_floor)
        return {
            codon: (positive_rel[codon] if abs_weights[codon] > 0.0 else zero_weight)
            for codon in sorted(abs_weights)
        }

    def metagene_profile(
        self,
        codon_sequences: Sequence[Sequence[str]],
        weights: Mapping[str, float] | None = None,
        *,
        max_codons: int = 50,
        metric: Literal["cai", "gc3"] = "cai",
        bootstrap: int = 200,
        seed: int = 1,
    ) -> list[dict[str, float]]:
        """
        Compute positional 5'->3' metagene CAI or GC3 ramp profiles with bootstrap intervals.

        Args:
            codon_sequences (Sequence[Sequence[str]]): Sense codons for each gene, aligned at the start codon.
            weights (Mapping[str, float] | None): Relative adaptiveness weights, required when metric is 'cai'.
            max_codons (int): Number of 5' codon positions profiled. Defaults to 50.
            metric (Literal['cai', 'gc3']): Quantity profiled at each position, 'cai' or 'gc3'. Defaults to
                'cai'.
            bootstrap (int): Bootstrap replicates used for the confidence interval. Defaults to 200.
            seed (int): Random seed controlling the bootstrap. Defaults to 1.

        Returns:
            list[dict[str, float]]: One record per codon position giving the mean metric value and its bootstrap
                interval.
        """

        if max_codons < 1:
            raise ValueError("max_codons must be a positive integer.")
        if bootstrap < 0:
            raise ValueError("bootstrap must be non-negative.")
        if metric not in {"cai", "gc3"}:
            raise ValueError(f"Unsupported metagene metric: {metric!r}")
        if metric == "cai" and weights is None:
            raise ValueError("weights are required when metric='cai'.")

        norm_weights: dict[str, float] = {}
        if metric == "cai" and weights is not None:
            norm_weights = {
                key.upper().replace("U", "T"): float(val) for key, val in weights.items()
            }

        profile: list[dict[str, float]] = []
        for pos in range(1, max_codons + 1):
            values: list[float] = []
            for seq in codon_sequences:
                if len(seq) < pos:
                    continue
                codon = seq[pos - 1].upper().replace("U", "T")
                if self.genetic_code.translate(codon) in {None, "*"}:
                    continue
                if metric == "cai":
                    if codon not in norm_weights:
                        continue
                    weight = norm_weights[codon]
                    if weight <= 0.0:
                        raise ReferenceDataError(
                            f"Codon {codon} has a non-positive reference weight."
                        )
                    values.append(weight)
                else:
                    values.append(1.0 if codon[2] in "GC" else 0.0)

            if not values:
                continue
            n = len(values)
            mean_val = sum(values) / n
            if n == 1 or bootstrap == 0:
                ci_low = mean_val
                ci_high = mean_val
            else:
                rng = random.Random(seed + pos)
                boot_means = sorted(sum(rng.choices(values, k=n)) / n for _ in range(bootstrap))
                ci_low = _quantile(boot_means, 0.025)
                ci_high = _quantile(boot_means, 0.975)

            profile.append(
                {
                    "position": float(pos),
                    "n": float(n),
                    "mean": mean_val,
                    "ci_low": ci_low,
                    "ci_high": ci_high,
                }
            )
        return profile
