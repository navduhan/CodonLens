# Author: Naveen Duhan
# Created: 2025-07-20

"""
Multi-format exporters for analysis summaries and designed candidate sequences.

Writes indented JSON, flattened CSV/TSV scalar tables, multi-sheet Excel workbooks,
self-contained HTML summaries, optional WeasyPrint PDFs, and ranked candidate FASTA files.
"""

import csv
import html
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

from codonlens.exceptions import OptionalDependencyError
from codonlens.models import AnalysisResult
from codonlens.optimizer import OptimizationResult


class ReportGenerator:
    """
    Export CodonLens analysis and sequence-design results across tabular and document formats.
    """

    def write_json(self, results: list[AnalysisResult], path: str | Path) -> Path:
        """
        Write nested AnalysisResult objects to an indented JSON file.

        Args:
            results (list[AnalysisResult]): Analysis results to serialize.
            path (str | Path): Destination JSON file path.

        Returns:
            Path: Path to the file that was written.
        """

        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(
            json.dumps([result.to_dict() for result in results], indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        return destination

    def write_table(
        self,
        results: list[AnalysisResult],
        path: str | Path,
        *,
        delimiter: str | None = None,
    ) -> Path:
        """
        Write one flattened scalar-metric row per sequence record in CSV or TSV format.

        Args:
            results (list[AnalysisResult]): Analysis results to flatten, one row per record.
            path (str | Path): Destination CSV or TSV file path.
            delimiter (str | None): Field delimiter. None infers it from the file extension.

        Returns:
            Path: Path to the file that was written.
        """

        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        separator = delimiter or ("\t" if destination.suffix.lower() == ".tsv" else ",")
        rows = [self._summary_row(result) for result in results]
        fields = sorted({key for row in rows for key in row})

        with destination.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter=separator, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        return destination

    def write_html(self, results: list[AnalysisResult], path: str | Path) -> Path:
        """
        Write a standalone HTML summary table without external CSS or template files.

        Args:
            results (list[AnalysisResult]): Analysis results to render.
            path (str | Path): Destination HTML file path.

        Returns:
            Path: Path to the file that was written.
        """

        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        rows = [self._summary_row(result) for result in results]
        fields = sorted({key for row in rows for key in row})
        header = "".join(f"<th>{html.escape(field)}</th>" for field in fields)
        body = "".join(
            "<tr>"
            + "".join(f"<td>{html.escape(str(row.get(field, '')))}</td>" for field in fields)
            + "</tr>"
            for row in rows
        )
        valid_count = sum(1 for res in results if res.validation.is_valid)

        document = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"><title>CodonLens report</title>
<style>
body {{ font-family: system-ui, -apple-system, sans-serif; margin: 2rem; color: #18212b; }}
table {{ border-collapse: collapse; width: 100%; font-size: 0.9rem; }}
th, td {{ border: 1px solid #ccd3da; padding: .45rem; text-align: right; }}
th {{ background: #edf3f7; }}
td:first-child, th:first-child {{ text-align: left; }}
.meta {{ margin-bottom: 1rem; color: #475569; }}
</style>
</head>
<body>
<h1>CodonLens analysis report</h1>
<p class="meta">Records analyzed: {len(results)} (valid: {valid_count})</p>
<table><thead><tr>{header}</tr></thead><tbody>{body}</tbody></table>
</body>
</html>"""
        destination.write_text(document, encoding="utf-8")
        return destination

    def write_excel(self, results: list[AnalysisResult], path: str | Path) -> Path:
        """
        Export multi-sheet Excel workbook containing Summary, Codon_counts, RSCU,
        Dinucleotide_OE, Dinucleotide_bias, Validation, and Hosts worksheets.

        Args:
            results (list[AnalysisResult]): Analysis results to export.
            path (str | Path): Destination XLSX workbook path.

        Returns:
            Path: Path to the workbook that was written.

        Raises:
            OptionalDependencyError: If openpyxl is not installed.
        """

        try:
            import pandas as pd
        except ImportError as exc:
            raise OptionalDependencyError("Excel reports require CodonLens[analysis,io].") from exc

        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)

        with pd.ExcelWriter(destination) as writer:
            pd.DataFrame([self._summary_row(res) for res in results]).to_excel(
                writer, sheet_name="Summary", index=False
            )
            pd.DataFrame([{"identifier": res.identifier, **res.codon_counts} for res in results]).to_excel(
                writer, sheet_name="Codon_counts", index=False
            )
            pd.DataFrame([{"identifier": res.identifier, **res.rscu} for res in results]).to_excel(
                writer, sheet_name="RSCU", index=False
            )
            pd.DataFrame(
                [{"identifier": res.identifier, **res.dinucleotide_odds} for res in results]
            ).to_excel(writer, sheet_name="Dinucleotide_OE", index=False)
            pd.DataFrame(
                [{"identifier": res.identifier, **res.dinucleotide_bias} for res in results]
            ).to_excel(writer, sheet_name="Dinucleotide_bias", index=False)

            validation_rows = [
                {"identifier": res.identifier, **asdict(issue)}
                for res in results
                for issue in res.validation.issues
            ]
            pd.DataFrame(validation_rows).to_excel(writer, sheet_name="Validation", index=False)

            host_rows = [
                {"identifier": res.identifier, "host": host, **metrics}
                for res in results
                for host, metrics in res.host_comparisons.items()
            ]
            pd.DataFrame(host_rows).to_excel(writer, sheet_name="Hosts", index=False)

        return destination

    def write_pdf(self, results: list[AnalysisResult], path: str | Path) -> Path:
        """
        Render the HTML summary report to PDF via WeasyPrint.

        Args:
            results (list[AnalysisResult]): Analysis results to render.
            path (str | Path): Destination PDF file path.

        Returns:
            Path: Path to the file that was written.

        Raises:
            OptionalDependencyError: If WeasyPrint is not installed.
        """

        try:
            from weasyprint import HTML
        except ImportError as exc:
            raise OptionalDependencyError("PDF reports require CodonLens[report].") from exc

        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        html_path = destination.with_suffix(".html")
        self.write_html(results, html_path)
        HTML(filename=str(html_path)).write_pdf(str(destination))
        return destination

    def write_optimized_fasta(self, result: OptimizationResult, path: str | Path) -> Path:
        """
        Write ranked synonymous sequence-design candidates to a multi-FASTA file.

        Args:
            result (OptimizationResult): Synonymous design result holding the ranked candidates.
            path (str | Path): Destination multi-FASTA file path.

        Returns:
            Path: Path to the file that was written.
        """

        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        lines = []
        for candidate in result.candidates:
            lines.extend(
                [
                    f">candidate_{candidate.rank} score={candidate.score:.6f} "
                    f"cai={candidate.cai:.6f} gc={candidate.gc:.6f}",
                    candidate.sequence,
                ]
            )
        destination.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return destination

    @staticmethod
    def _summary_row(result: AnalysisResult) -> dict[str, Any]:
        """
        Flatten scalar metrics, dinucleotide O/E ratios, and host scores into a single row dict.
        """

        row: dict[str, Any] = {"identifier": result.identifier, "valid": result.validation.is_valid}
        row.update(
            {
                key: val
                for key, val in result.metrics.items()
                if isinstance(val, (str, int, float, bool)) or val is None
            }
        )
        row.update({f"dinucleotide_oe.{pair}": val for pair, val in result.dinucleotide_odds.items()})
        row.update({f"dinucleotide_bias.{pair}": val for pair, val in result.dinucleotide_bias.items()})
        for host, metrics in result.host_comparisons.items():
            row.update({f"host.{host}.{key}": val for key, val in metrics.items()})
        return row
