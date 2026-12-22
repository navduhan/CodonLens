# Author: Naveen Duhan
# Created: 2025-07-20

"""
NCBI translation-table representation and synonymous codon-family partitions.

Standard genetic code 1 is bundled directly with zero external dependencies, while
non-standard NCBI tables (mitochondrial, plastid, mycoplasma, ciliate, and others)
are resolved from Biopython's codon-table registry when installed.
"""

from dataclasses import dataclass
from functools import cached_property

from codonlens.exceptions import ReferenceDataError

_BASES = "TCAG"
_AMINO_ACIDS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"

STANDARD_FORWARD_TABLE = {
    a + b + c: amino_acid
    for (a, b, c), amino_acid in zip(
        ((a, b, c) for a in _BASES for b in _BASES for c in _BASES),
        _AMINO_ACIDS,
        strict=True,
    )
}


@dataclass(frozen=True)
class GeneticCode:
    """
    DNA codon translation table with start/stop sets and synonymous family lookups.
    """

    table_id: int
    name: str
    forward_table: dict[str, str]
    start_codons: frozenset[str]
    stop_codons: frozenset[str]

    @classmethod
    def from_ncbi(cls, table_id=1):
        """
        Load a genetic code by its numeric NCBI translation-table identifier.

        Args:
            table_id (int): Numeric NCBI genetic code ID (default: 1).

        Returns:
            GeneticCode: Configured translation table instance.
        """

        if table_id == 1:
            stops = frozenset(codon for codon, aa in STANDARD_FORWARD_TABLE.items() if aa == "*")
            return cls(
                table_id=1,
                name="Standard",
                forward_table=dict(STANDARD_FORWARD_TABLE),
                start_codons=frozenset({"ATG", "TTG", "CTG"}),
                stop_codons=stops,
            )

        try:
            from Bio.Data import CodonTable
        except ImportError as exc:
            raise ReferenceDataError(
                f"Genetic code {table_id} requires Biopython; install CodonLens[io]."
            ) from exc

        try:
            source = CodonTable.unambiguous_dna_by_id[table_id]
        except KeyError as exc:
            raise ReferenceDataError(f"Unsupported NCBI genetic code: {table_id}") from exc

        table = dict(source.forward_table)
        table.update({codon: "*" for codon in source.stop_codons})
        return cls(
            table_id=table_id,
            name=source.names[0],
            forward_table=table,
            start_codons=frozenset(source.start_codons),
            stop_codons=frozenset(source.stop_codons),
        )

    @cached_property
    def synonymous_codons(self):
        """
        Map each translated amino acid (and '*') to its sorted tuple of codons.

        Returns:
            dict[str, tuple[str, ...]]: Mapping from each amino acid single-letter symbol (and '*' for stops) to
                its sorted tuple of encoding codons.
        """

        families: dict[str, list[str]] = {}
        for codon, amino_acid in self.forward_table.items():
            families.setdefault(amino_acid, []).append(codon)
        return {aa: tuple(sorted(codons)) for aa, codons in families.items()}

    @cached_property
    def synonymous_subfamilies(self):
        """
        Partition sense codons into 5'-dinucleotide subfamilies following Sun et al. (2013).

        Compound six-fold degenerate amino acids (such as Leu, Ser, and Arg under table 1)
        are split into their constituent two-fold and four-fold boxes for ENC estimation.

        Returns:
            dict[str, tuple[str, ...]]: Mapping from '<amino acid>_<5' dinucleotide>' subfamily keys to sorted
                tuples of sense codons. Under standard table 1 this yields 23 subfamilies covering all 61 sense
                codons.
        """

        subfams: dict[str, list[str]] = {}
        for codon, amino_acid in sorted(self.forward_table.items()):
            if amino_acid == "*":
                continue
            key = f"{amino_acid}_{codon[:2]}"
            subfams.setdefault(key, []).append(codon)
        return {key: tuple(sorted(codons)) for key, codons in sorted(subfams.items())}

    def translate(self, codon):
        """
        Translate a single DNA or RNA triplet, returning None for ambiguous triplets.

        Args:
            codon (str): Three-base DNA or RNA codon string.

        Returns:
            str | None: Single-letter amino acid, '*', or None.
        """

        return self.forward_table.get(codon.upper().replace("U", "T"))
