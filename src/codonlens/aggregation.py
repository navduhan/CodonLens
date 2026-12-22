# Author: Naveen Duhan
# Created: 2025-07-20

"""
Boundary-safe multi-ORF pooling across biological isolates.

Groups individual coding sequences by isolate identifier, computes per-gene metrics,
and aggregates codon, dinucleotide, and codon-pair counts without creating synthetic
junctions across reading-frame boundaries.
"""

from collections import defaultdict
from dataclasses import asdict, dataclass, field

from codonlens.analyzer import CodonAnalyzer
from codonlens.exceptions import AnalysisError
from codonlens.models import AnalysisResult, SequenceRecord


@dataclass
class IsolateAnalysis:
    """
    Aggregated genome-wide, per-gene, and optional focus-gene results for one isolate.
    """

    isolate_id: str
    genome_result: AnalysisResult
    gene_results: list[AnalysisResult]
    focus_gene_results: dict[str, list[AnalysisResult]] = field(default_factory=dict)

    def to_dict(self):
        """
        Convert isolate-level and gene-level results to a JSON-serializable dictionary.

        Returns:
            dict[str, Any]: Isolate-level and gene-level aggregation results in a JSON-serializable mapping.
        """

        return asdict(self)


class CDSAggregator:
    """
    Group CDS records by isolate metadata and compute per-gene plus boundary-safe genome metrics.
    """

    def __init__(self, analyzer: CodonAnalyzer):
        """
        Wrap an initialized CodonAnalyzer for isolate-grouped multi-CDS pooling.

        Args:
            analyzer (CodonAnalyzer): Configured analyzer instance.
        """

        self.analyzer = analyzer

    def analyze(
        self,
        records: list[SequenceRecord],
        *,
        isolate_key: str = "isolate",
        gene_key: str = "gene",
        focus_genes: tuple[str, ...] = (),
    ) -> list[IsolateAnalysis]:
        """
        Analyze multi-gene CDS collections grouped by isolate metadata.

        Args:
            records (list[SequenceRecord]): Input CDS records annotated with isolate and gene keys.
            isolate_key (str): Metadata field identifying the biological isolate.
            gene_key (str): Metadata field identifying the gene or ORF name.
            focus_genes (tuple[str, ...]): Optional subset of gene names to extract separately.

        Returns:
            list[IsolateAnalysis]: Sorted per-isolate genome and gene analysis bundles.
        """

        if not records:
            raise AnalysisError("No sequence records were provided for isolate aggregation.")

        # Partition CDS records by isolate identifier

        grouped: dict[str, list[SequenceRecord]] = defaultdict(list)
        for record in records:
            isolate = str(record.metadata.get(isolate_key, "")).strip()
            gene = str(record.metadata.get(gene_key, "")).strip()
            if not isolate:
                raise AnalysisError(f"Record {record.identifier!r} lacks metadata field {isolate_key!r}.")
            if not gene:
                raise AnalysisError(f"Record {record.identifier!r} lacks metadata field {gene_key!r}.")
            grouped[isolate].append(record)

        requested = {gene.casefold(): gene for gene in focus_genes}
        outputs: list[IsolateAnalysis] = []

        # Analyze individual ORFs and pool codon/junction statistics per isolate

        for isolate, members in sorted(grouped.items()):
            gene_results: list[AnalysisResult] = []
            focus_results: dict[str, list[AnalysisResult]] = {gene: [] for gene in focus_genes}

            for record in members:
                result = self.analyzer.analyze(record)
                gene = str(record.metadata[gene_key])
                result.metadata.update({"analysis_scope": "gene", "isolate": isolate, "gene": gene})
                gene_results.append(result)
                if gene.casefold() in requested:
                    focus_results[requested[gene.casefold()]].append(result)

            missing_focus = [gene for gene, res_list in focus_results.items() if not res_list]
            if missing_focus:
                raise AnalysisError(
                    f"Isolate {isolate!r} is missing focus gene(s): {', '.join(missing_focus)}"
                )

            shared_metadata = {
                key: value
                for key, value in members[0].metadata.items()
                if key != gene_key
                and all(key in member.metadata and member.metadata[key] == value for member in members[1:])
            }
            shared_metadata.update(
                {
                    "analysis_scope": "genome_wide_cds",
                    "isolate": isolate,
                    isolate_key: isolate,
                    "genes": [record.metadata[gene_key] for record in members],
                }
            )

            genome_result = self.analyzer.analyze_cds_collection(
                isolate,
                members,
                metadata=shared_metadata,
            )
            outputs.append(IsolateAnalysis(isolate, genome_result, gene_results, focus_results))

        return outputs
