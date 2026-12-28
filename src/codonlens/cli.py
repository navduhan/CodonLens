# Author: Naveen Duhan
# Created: 2025-07-20

"""
Command-line execution handlers for sequence analysis, multi-host comparison,
synonymous sequence design, phylogenetic inference, and reference profile management.
"""

import csv
import functools
import inspect
import json
import shlex
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from codonlens.__version__ import __version__
from codonlens.aggregation import CDSAggregator
from codonlens.analyzer import AnalysisConfig, analyzer_from_reference_files
from codonlens.arg_parser import build_parser as _build_arg_parser
from codonlens.comparative import ComparativeAnalyzer
from codonlens.constants import SUPPORTED_PLOT_FORMATS, SUPPORTED_REPORT_FORMATS
from codonlens.exceptions import CodonLensError, OptionalDependencyError, SequenceValidationError
from codonlens.genetic_code import GeneticCode
from codonlens.logger import setup_logging
from codonlens.metrics.adaptation import AdaptationMetrics
from codonlens.models import ValidationConfig
from codonlens.optimizer import CodonOptimizer, OptimizationConfig
from codonlens.parsers import SequenceParser
from codonlens.phylo_visualization import ETE4TreePlotter
from codonlens.phylogenetics import PhylogeneticAnalyzer, TemporalAnalyzer
from codonlens.references import ReferenceManager
from codonlens.reporting import ReportGenerator
from codonlens.visualization import PlotManager, PublicationPlotManager


@dataclass
class _TraitRecord:
    """
    Lightweight AnalysisResult-compatible trait carrier reconstructed from serialized JSON.
    """

    identifier: str
    metrics: dict[str, Any] = field(default_factory=dict)
    dinucleotide_odds: dict[str, Any] = field(default_factory=dict)
    metadata: dict[str, Any] = field(default_factory=dict)


def build_parser():
    """
    Build the top-level CLI parser bound to all CodonLens subcommand handlers.

    Returns:
        argparse.ArgumentParser: Configured parser ready for parse_args().
    """

    return _build_arg_parser(
        handlers={
            "analyze": _run_analyze,
            "compare": _run_analyze,
            "phylogeny": _run_phylogeny,
            "optimize": _run_optimize,
            "reference_list": _run_reference_list,
            "reference_build": _run_reference_build,
            "reference_show": _run_reference_show,
            "reference_trna": _run_reference_trna_weights,
        }
    )


def _sanitize_stem(raw_name):
    """
    Convert an arbitrary gene or sequence identifier into a filesystem-safe stem.
    """

    return "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in str(raw_name))


def _load_trait_records(path):
    """
    Load serialized AnalysisResult JSON records into lightweight trait carriers for tree heatmaps.

    Args:
        path (str | Path): Path to an analysis.json array file.

    Returns:
        list[_TraitRecord]: Reconstructed trait carriers keyed by sequence identifier.
    """

    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(payload, list) or not payload:
        raise ValueError("--trait-results must reference a non-empty JSON array of analysis results.")

    records = []
    for item in payload:
        if not isinstance(item, dict) or "identifier" not in item:
            raise ValueError("Each entry in --trait-results JSON must contain an 'identifier'.")
        records.append(
            _TraitRecord(
                identifier=str(item["identifier"]),
                metrics=dict(item.get("metrics") or {}),
                dinucleotide_odds=dict(item.get("dinucleotide_odds") or {}),
                metadata=dict(item.get("metadata") or {}),
            )
        )
    return records


def _run_phylogeny(args):
    """
    Run multiple-sequence alignment, ML tree inference, ETE 4 plotting, and optional clock analysis.

    Args:
        args (argparse.Namespace): Parsed command-line arguments for 'codonlens phylogeny'.

    Returns:
        int: Exit code (0 on success).
    """

    if args.temporal and not args.date_key:
        raise ValueError("--date-key is required with --temporal.")

    # Parse input sequences and optional metadata table

    seq_parser = SequenceParser()
    records = seq_parser.parse(args.input, fmt=args.format)
    if args.metadata:
        records = seq_parser.attach_metadata(
            records,
            args.metadata,
            identifier_column=args.metadata_id_column,
        )

    output = Path(args.output)
    logger = setup_logging(output / "codonlens.log", log_level=getattr(args, "log_level", "INFO"))
    logger.info(
        f"Starting CodonLens v{__version__} phylogeny | records={len(records)} | "
        f"align_mode={args.align_mode} | tree_method={args.tree_method}"
    )

    # Run alignment, optional trimAl filtering, and ML tree reconstruction

    run = PhylogeneticAnalyzer().run(
        records,
        output / "inference",
        name="phylogeny",
        align_method=args.align_method,
        align_mode=args.align_mode,
        tree_method=args.tree_method,
        trim=not args.no_trim,
        trim_required=not args.no_trim,
        model=args.model,
        bootstrap=args.bootstrap,
        threads=args.threads,
    )

    groups = {rec.identifier: str(rec.metadata.get(args.group_key, "Unknown")) for rec in records}
    plotter = ETE4TreePlotter()
    plt, _ = plotter._matplotlib()
    figures = output / "figures"

    tree_figure = plotter.tree(run.tree, groups=groups, title="Maximum-likelihood phylogeny")
    try:
        for suffix in ("png", "pdf"):
            plotter.save(tree_figure, figures / f"phylogeny.{suffix}", dpi=600)
    finally:
        plt.close(tree_figure)

    report: dict[str, Any] = {"phylogeny": run.to_dict()}
    dated_tree = None

    # Optional root-to-tip strict-clock regression and stratified date permutations

    if args.temporal:
        dates = {}
        for rec in records:
            try:
                dates[rec.identifier] = float(rec.metadata[args.date_key])
            except (KeyError, TypeError, ValueError):
                continue

        temporal = TemporalAnalyzer()
        strata = (
            {rec.identifier: str(rec.metadata.get(args.strata_key, "Unknown")) for rec in records}
            if args.strata_key
            else None
        )
        signal = temporal.temporal_signal(
            run.tree,
            dates,
            strata=strata,
            optimize_root=True,
            permutations=args.permutations,
            random_seed=args.seed,
        )
        dated_tree = temporal.date_tree(run.tree, signal)

        time_figure = plotter.tree(
            dated_tree,
            groups=groups,
            title="Exploratory strict-clock time tree",
            time_scaled=True,
        )
        signal_figure = plotter.temporal_signal(signal, groups=groups)
        trajectory_figure = plotter.lineage_through_time(
            {"All samples": temporal.lineage_through_time(dated_tree)}
        )
        try:
            for stem, figure in (
                ("time_tree", time_figure),
                ("temporal_signal", signal_figure),
                ("lineage_through_time", trajectory_figure),
            ):
                for suffix in ("png", "pdf"):
                    plotter.save(figure, figures / f"{stem}.{suffix}", dpi=600)
        finally:
            for figure in (time_figure, signal_figure, trajectory_figure):
                plt.close(figure)

        dated_tree.write(
            parser=1,
            props=["calendar_date", "observed_date", "fitted_date"],
            outfile=str(output / "inference" / "phylogeny.dated.nwk"),
            format_root_node=True,
        )
        report["temporal_signal"] = signal.to_dict()
        report["temporal_warning"] = (
            "Root-to-tip strict-clock and LTT outputs are exploratory, deterministic estimates."
        )

    # Optional coupled phylogeny and codon-trait heatmap figure

    if args.trait_results:
        trait_records = _load_trait_records(args.trait_results)
        effective_groups = dict(groups)
        for trait_rec in trait_records:
            is_unknown = effective_groups.get(trait_rec.identifier, "Unknown") == "Unknown"
            if is_unknown and args.group_key in trait_rec.metadata:
                effective_groups[trait_rec.identifier] = str(trait_rec.metadata[args.group_key])

        heatmap_fig = plotter.tree_with_heatmap(
            dated_tree if dated_tree is not None else run.tree,
            trait_records,
            groups=effective_groups,
            time_scaled=dated_tree is not None,
        )
        try:
            for suffix in ("png", "pdf"):
                plotter.save(heatmap_fig, figures / f"tree_with_heatmap.{suffix}", dpi=600)
        finally:
            plt.close(heatmap_fig)

        report["trait_heatmap"] = {
            "source": str(args.trait_results),
            "figures": ["figures/tree_with_heatmap.png", "figures/tree_with_heatmap.pdf"],
        }

    output.mkdir(parents=True, exist_ok=True)
    (output / "phylogeny.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    logger.info(f"Phylogenetic workflow finished: {output}")
    print(f"Phylogenetic analysis complete; results: {output}")
    return 0


def _run_analyze(args):
    """
    Execute coding-sequence analysis or multi-host comparison and write requested exports.

    Args:
        args (argparse.Namespace): Parsed command-line arguments for 'analyze' or 'compare'.

    Returns:
        int: Exit code (0 on success).
    """

    if getattr(args, "command", None) == "compare" and not args.host:
        raise ValueError("At least one --host profile is required for 'codonlens compare'.")
    if args.focus_gene and not args.aggregate_by:
        raise ValueError("--focus-gene requires --aggregate-by.")

    formats = {item.strip().lower() for item in args.formats.split(",") if item.strip()}
    unknown = formats - set(SUPPORTED_REPORT_FORMATS)
    if unknown:
        raise ValueError(f"Unsupported output formats: {', '.join(sorted(unknown))}")

    # Assemble validation and analysis configurations

    validation_kwargs = {
        "reading_frame": args.frame,
        "require_start": not args.no_require_start,
        "require_stop": not args.no_require_stop,
        "ambiguous_policy": args.ambiguous,
        "allow_partial": args.partial,
    }
    if args.genetic_code is not None:
        validation_kwargs["genetic_code"] = args.genetic_code

    config = AnalysisConfig(
        validation=ValidationConfig(**validation_kwargs),
        sliding_window=args.window,
        sliding_step=args.step,
        simulate_cai=args.simulate_cai,
        random_seed=args.seed,
        strict=not args.lenient,
        threads=args.threads,
    )
    analyzer = analyzer_from_reference_files(args.reference, args.host, config=config)

    # Parse input coding sequences and join sample metadata

    seq_parser = SequenceParser()
    if getattr(args, "gff", None):
        records = seq_parser.parse_gff_fasta(args.input, args.gff)
    else:
        records = seq_parser.parse(args.input, fmt=args.format)

    if not records:
        raise SequenceValidationError("No sequence records were found in input.")

    if args.metadata:
        records = seq_parser.attach_metadata(
            records,
            args.metadata,
            identifier_column=args.metadata_id_column,
        )

    output = Path(args.output)
    logger = setup_logging(output / "codonlens.log", log_level=getattr(args, "log_level", "INFO"))
    logger.info(f"Starting CodonLens v{__version__} {args.command} on {len(records)} sequence record(s)")

    reporter = ReportGenerator()
    focus_plot_targets = []

    # Run per-isolate boundary-safe aggregation or per-record batch analysis

    if args.aggregate_by:
        isolate_results = CDSAggregator(analyzer).analyze(
            records,
            isolate_key=args.aggregate_by,
            gene_key=args.gene_key,
            focus_genes=tuple(args.focus_gene),
        )
        output.mkdir(parents=True, exist_ok=True)
        genome_results = [item.genome_result for item in isolate_results]
        gene_results = [gene_res for item in isolate_results for gene_res in item.gene_results]

        _write_result_set(reporter, genome_results, output / "genome_wide", formats)
        _write_result_set(reporter, gene_results, output / "per_gene", formats)

        for focus_gene in args.focus_gene:
            focused = [gene_res for item in isolate_results for gene_res in item.focus_gene_results[focus_gene]]
            focus_output = output / f"focus_{_sanitize_stem(focus_gene)}"
            _write_result_set(reporter, focused, focus_output, formats)
            focus_plot_targets.append((focus_output, focused))

        (output / "aggregation.json").write_text(
            json.dumps([item.to_dict() for item in isolate_results], indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        results = genome_results
        analyzed_message = f"Aggregated {len(gene_results)} CDS(s) across {len(genome_results)} isolate(s)"
    else:
        results = analyzer.analyze_many(records, threads=args.threads)
        output.mkdir(parents=True, exist_ok=True)
        _write_result_set(reporter, results, output, formats)
        analyzed_message = f"Analyzed {len(results)} sequence(s)"

    # Export static publication plots and optional interactive HTML figures

    if args.plots:
        plot_formats = {item.strip().lower() for item in args.plot_formats.split(",") if item.strip()}
        _write_plots(
            results,
            output / ("genome_wide" if args.aggregate_by else ""),
            group_key=args.plot_group_key,
            formats=plot_formats,
            rscu_preference_threshold=args.rscu_preference_threshold,
            upset_max_intersections=args.upset_max_intersections,
        )
        for focus_output, focused in focus_plot_targets:
            _write_plots(
                focused,
                focus_output,
                group_key=args.plot_group_key,
                formats=plot_formats,
                rscu_preference_threshold=args.rscu_preference_threshold,
                upset_max_intersections=args.upset_max_intersections,
            )

    (output / "command.txt").write_text(
        " ".join(shlex.quote(item) for item in sys.argv) + "\n",
        encoding="utf-8",
    )
    (output / "config.json").write_text(
        json.dumps(asdict(config), indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    logger.info(f"{analyzed_message}; outputs saved to {output}")
    print(f"{analyzed_message}; results: {output}")
    return 0


def _write_result_set(reporter, results, output, formats):
    """
    Write one result collection across all selected tabular and report formats.
    """

    output.mkdir(parents=True, exist_ok=True)
    writers = {
        "json": lambda: reporter.write_json(results, output / "analysis.json"),
        "csv": lambda: reporter.write_table(results, output / "summary.csv"),
        "tsv": lambda: reporter.write_table(results, output / "summary.tsv"),
        "xlsx": lambda: reporter.write_excel(results, output / "analysis.xlsx"),
        "html": lambda: reporter.write_html(results, output / "report.html"),
        "pdf": lambda: reporter.write_pdf(results, output / "report.pdf"),
    }
    for output_format in sorted(formats):
        writers[output_format]()


def _write_plots(
    results,
    output,
    *,
    group_key="genotype",
    formats=None,
    rscu_preference_threshold=1.6,
    upset_max_intersections=20,
):
    """
    Render static Matplotlib figures (600 DPI) and optional interactive Plotly HTML files.
    """

    selected_formats = formats or {"png"}
    unknown_formats = selected_formats - set(SUPPORTED_PLOT_FORMATS)
    if unknown_formats:
        raise ValueError(f"Unsupported plot formats: {', '.join(sorted(unknown_formats))}")

    output.mkdir(parents=True, exist_ok=True)
    generated = {}
    skipped = {}

    # Optional self-contained interactive Plotly HTML outputs

    if "html" in selected_formats:
        interactive = PlotManager()
        interactive_figures = {
            "rscu_heatmap_interactive": interactive.rscu_heatmap(results),
            "enc_gc3_interactive": interactive.enc_gc3(results),
            "neutrality_interactive": interactive.neutrality(results),
            "parity_rule_2_interactive": interactive.parity_rule_2(results),
        }
        if len(results) >= 3:
            try:
                interactive_figures["coa_interactive"] = interactive.coa_biplot(results, group_key=group_key)
            except (ValueError, OptionalDependencyError) as exc:
                skipped["coa_interactive"] = str(exc)
        else:
            skipped["coa_interactive"] = "Correspondence analysis requires at least three sequences."

        for res in results:
            if res.sliding_windows.get("cai"):
                stem = f"{_sanitize_stem(res.identifier)}_sliding_cai_interactive"
                interactive_figures[stem] = interactive.sliding_cai(res)

        for stem, figure in interactive_figures.items():
            destination = interactive.save(figure, output / f"{stem}.html")
            generated[stem] = [destination.name]

    # Static 600-DPI Matplotlib publication plots

    static_formats = selected_formats - {"html"}
    if static_formats:
        publication = PublicationPlotManager()
        try:
            intersections = publication.codon_preference_intersections(
                results,
                group_key=group_key,
                threshold=rscu_preference_threshold,
            )
        except ValueError as exc:
            intersections = None
            skipped["codon_preference_upset"] = str(exc)

        if intersections is not None:
            tsv_path = output / "codon_preference_intersections.tsv"
            with tsv_path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(["rank", "size", "groups", "codons", "group_key", "rscu_threshold"])
                for item in intersections["intersections"]:
                    writer.writerow(
                        [
                            item["rank"],
                            item["size"],
                            ";".join(item["groups"]),
                            ";".join(item["codons"]),
                            group_key,
                            rscu_preference_threshold,
                        ]
                    )

        figure_builders = {
            "rscu_heatmap": lambda: publication.rscu_heatmap(results, group_key=group_key),
            "rscu_profiles": lambda: publication.rscu_profiles(results, group_key=group_key),
            "rscu_similarity_heatmap": lambda: publication.rscu_similarity_heatmap(
                results, group_key=group_key
            ),
            "evolutionary_diagnostics": lambda: publication.evolutionary_diagnostics(
                results, group_key=group_key
            ),
            "composition_overview": lambda: publication.composition_overview(results, group_key=group_key),
            "dinucleotide_profiles": lambda: publication.dinucleotide_profiles(results, group_key=group_key),
            "dinucleotide_heatmap": lambda: publication.dinucleotide_heatmap(results, group_key=group_key),
            "positional_dinucleotides": lambda: publication.positional_dinucleotides(
                results, group_key=group_key
            ),
        }

        if intersections is not None:
            figure_builders["codon_preference_upset"] = lambda: publication.codon_preference_upset(
                results,
                group_key=group_key,
                threshold=rscu_preference_threshold,
                max_intersections=upset_max_intersections,
            )

        if len(results) >= 3:
            figure_builders["rscu_pca_biplot"] = lambda: publication.rscu_pca_biplot(
                results, group_key=group_key
            )
            figure_builders["coa_biplot"] = lambda: publication.coa_biplot(results, group_key=group_key)
            figure_builders["rscu_clustermap"] = lambda: publication.rscu_clustermap(
                results, group_key=group_key
            )
            figure_builders["metric_correlation_heatmap"] = (
                lambda: publication.metric_correlation_heatmap(results)
            )
        else:
            skipped["rscu_pca_biplot"] = "RSCU PCA requires at least three sequences."
            skipped["coa_biplot"] = "Correspondence analysis requires at least three sequences."
            skipped["rscu_clustermap"] = "RSCU clustermap requires at least three sequences."
            skipped["metric_correlation_heatmap"] = "Metric correlations require at least three sequences."

        if any(res.sliding_windows.get("cai") for res in results):
            figure_builders["metagene_ramp"] = lambda: publication.metagene_ramp(results, group_key=group_key)
        else:
            skipped["metagene_ramp"] = "Metagene ramp requires sliding-window CAI profiles."

        if len(results) >= 8:
            figure_builders["optimal_codon_volcano"] = lambda: publication.optimal_codon_volcano(
                ComparativeAnalyzer().identify_optimal_codons(results)
            )
        else:
            skipped["optimal_codon_volcano"] = "Optimal codon volcano requires at least eight sequences."

        if any(res.host_comparisons for res in results):
            figure_builders["host_adaptation_landscape"] = lambda: publication.host_adaptation_landscape(
                results, group_key=group_key
            )
        else:
            skipped["host_adaptation_landscape"] = "No host references were supplied."

        for res in results:
            if res.sliding_windows.get("cai"):
                stem = f"{_sanitize_stem(res.identifier)}_sliding_cai"
                figure_builders[stem] = functools.partial(publication.sliding_cai, res)

        plt, _ = publication._matplotlib()
        for stem, build_figure in figure_builders.items():
            try:
                figure = build_figure()
            except (ValueError, OptionalDependencyError) as exc:
                skipped[stem] = str(exc)
                continue
            try:
                generated[stem] = []
                for suffix in sorted(static_formats):
                    destination = publication.save(figure, output / f"{stem}.{suffix}", dpi=600)
                    generated[stem].append(destination.name)
            finally:
                plt.close(figure)

    (output / "plot_manifest.json").write_text(
        json.dumps(
            {
                "group_key": group_key,
                "formats": sorted(selected_formats),
                "generated": generated,
                "skipped": skipped,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )


def _build_optimization_config(args):
    """
    Assemble an OptimizationConfig from command-line flags and optional named presets.
    """

    field_names = set(getattr(OptimizationConfig, "__dataclass_fields__", {}).keys())
    from_preset_fn = getattr(OptimizationConfig, "from_preset", None)

    if args.preset and callable(from_preset_fn):
        preset_kwargs = {
            "candidates": args.candidates,
            "iterations": args.iterations,
            "seed": args.seed,
        }
        if args.target_gc is not None:
            preset_kwargs["target_gc"] = args.target_gc
        if args.target_cpg is not None:
            preset_kwargs["target_cpg"] = args.target_cpg
        if args.target_upa is not None:
            preset_kwargs["target_upa"] = args.target_upa
        if args.penalize_5prime_structure:
            preset_kwargs["penalize_5prime_structure"] = True

        sig = inspect.signature(from_preset_fn)
        accepts_var_kw = any(p.kind == inspect.Parameter.VAR_KEYWORD for p in sig.parameters.values())
        filtered_kwargs = (
            preset_kwargs
            if accepts_var_kw
            else {k: v for k, v in preset_kwargs.items() if k in sig.parameters}
        )
        config = from_preset_fn(args.preset, **filtered_kwargs)
        if args.direction != "optimize":
            config.direction = args.direction
        if args.avoid_motif:
            config.avoid_motifs = tuple(dict.fromkeys((*config.avoid_motifs, *args.avoid_motif)))
        if args.preserve_motif:
            config.preserve_motifs = tuple(dict.fromkeys((*config.preserve_motifs, *args.preserve_motif)))
        if args.remove_site:
            config.remove_restriction_sites = tuple(
                dict.fromkeys((*config.remove_restriction_sites, *args.remove_site))
            )
        if args.add_site:
            config.add_restriction_sites = tuple(
                dict.fromkeys((*config.add_restriction_sites, *args.add_site))
            )
        if args.penalize_5prime_structure and hasattr(config, "penalize_5prime_structure"):
            config.penalize_5prime_structure = True
        return config

    kwargs = {
        "direction": args.direction,
        "candidates": args.candidates,
        "iterations": args.iterations,
        "seed": args.seed,
        "target_gc": args.target_gc,
        "gc_tolerance": args.gc_tolerance,
        "avoid_motifs": tuple(args.avoid_motif),
        "preserve_motifs": tuple(args.preserve_motif),
        "remove_restriction_sites": tuple(args.remove_site),
        "add_restriction_sites": tuple(args.add_site),
        "max_homopolymer": args.max_homopolymer,
        "target_cpg": args.target_cpg,
        "target_upa": args.target_upa,
    }
    if "penalize_5prime_structure" in field_names:
        kwargs["penalize_5prime_structure"] = bool(args.penalize_5prime_structure)
    return OptimizationConfig(**kwargs)


def _run_optimize(args):
    """
    Run constrained synonymous sequence design for a single input coding sequence.

    Args:
        args (argparse.Namespace): Parsed command-line arguments for 'codonlens optimize'.

    Returns:
        int: Exit code (0 on success).
    """

    if args.direction == "harmonize" and not args.donor_reference:
        raise ValueError("--donor-reference is required for --direction harmonize.")

    manager = ReferenceManager()
    profile = manager.load(args.reference)
    donor_profile = manager.load(args.donor_reference, replace=True) if args.donor_reference else None

    records = SequenceParser().parse(args.input)
    if len(records) != 1:
        raise ValueError("Optimization accepts exactly one sequence per invocation.")

    # Reconcile translation table across sequence metadata, CLI flags, and reference profiles

    raw_tt = records[0].metadata.get("transl_table")
    annotated_tt = int(str(raw_tt).strip()) if raw_tt is not None and str(raw_tt).strip() != "" else None
    if args.genetic_code is not None:
        if annotated_tt is not None and annotated_tt != args.genetic_code:
            raise SequenceValidationError(
                f"Sequence specifies transl_table={annotated_tt}, which conflicts with "
                f"--genetic-code {args.genetic_code}."
            )
        effective_code = args.genetic_code
    else:
        effective_code = annotated_tt if annotated_tt is not None else profile.genetic_code

    if profile.genetic_code != effective_code:
        raise ValueError(
            f"Reference {profile.name!r} uses genetic code {profile.genetic_code}, "
            f"which conflicts with sequence genetic code {effective_code}."
        )
    if donor_profile is not None and donor_profile.genetic_code != effective_code:
        raise ValueError(
            f"Donor reference {donor_profile.name!r} uses genetic code {donor_profile.genetic_code}, "
            f"which conflicts with sequence genetic code {effective_code}."
        )

    # Execute stochastic synonymous candidate search and write outputs

    output = Path(args.output)
    logger = setup_logging(output / "codonlens.log", log_level=getattr(args, "log_level", "INFO"))
    config = _build_optimization_config(args)
    optimizer = CodonOptimizer(
        profile.counts,
        genetic_code=effective_code,
        donor_counts=donor_profile.counts if donor_profile is not None else None,
    )
    result = optimizer.optimize(records[0].sequence, config)

    output.mkdir(parents=True, exist_ok=True)
    (output / "optimization.json").write_text(
        json.dumps(result.to_dict(), indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    ReportGenerator().write_optimized_fasta(result, output / "optimized.fasta")

    if args.plots:
        pub = PublicationPlotManager()
        plt, _ = pub._matplotlib()
        summary_fig = pub.optimization_summary(result)
        try:
            for suffix in ("png", "pdf"):
                pub.save(summary_fig, output / f"optimization_summary.{suffix}", dpi=600)
        finally:
            plt.close(summary_fig)

    (output / "command.txt").write_text(
        " ".join(shlex.quote(item) for item in sys.argv) + "\n",
        encoding="utf-8",
    )
    logger.info(f"Generated {len(result.candidates)} candidate(s) in {output}")
    print(f"Generated {len(result.candidates)} candidate(s); results: {output}")
    return 0


def _run_reference_list(args):
    """
    Print the bundled reference profile catalog as formatted JSON.
    """

    print(json.dumps(ReferenceManager().list(), indent=2))
    return 0


def _run_reference_build(args):
    """
    Build and save a JSON reference profile from CDS sequences, Kazusa, or CoCoPUTs tables.
    """

    manager = ReferenceManager()
    if args.input_format == "kazusa":
        effective_code = args.genetic_code if args.genetic_code is not None else 1
        profile = manager.from_kazusa(
            args.name,
            args.input,
            genetic_code=effective_code,
            version=args.reference_version,
            source=args.source,
        )
        summary_msg = f"Built Kazusa reference {profile.name!r}: {args.output}"
    elif args.input_format == "cocoputs":
        effective_code = args.genetic_code if args.genetic_code is not None else 1
        profile = manager.from_cocoputs(
            args.name,
            args.input,
            species=args.species,
            genetic_code=effective_code,
            version=args.reference_version,
            source=args.source,
        )
        summary_msg = f"Built CoCoPUTs reference {profile.name!r}: {args.output}"
    else:
        records = SequenceParser().parse(args.input)
        if args.genetic_code is not None:
            effective_code = args.genetic_code
        else:
            annotated_codes = {
                int(str(rec.metadata["transl_table"]).strip())
                for rec in records
                if rec.metadata.get("transl_table") is not None
                and str(rec.metadata.get("transl_table")).strip() != ""
            }
            if len(annotated_codes) > 1:
                raise SequenceValidationError(
                    "Cannot build one reference profile from sequences with conflicting transl_table values: "
                    f"{sorted(annotated_codes)}."
                )
            effective_code = next(iter(annotated_codes)) if annotated_codes else 1

        profile = manager.from_sequences(
            args.name,
            records,
            genetic_code=effective_code,
            version=args.reference_version,
            source=args.source,
        )
        summary_msg = f"Built reference {profile.name!r} from {len(records)} sequence(s): {args.output}"

    manager.save(profile.name, args.output)
    print(summary_msg)
    return 0


def _read_two_column_counts(path):
    """
    Parse a headered or headerless two-column CSV/TSV of anticodon or codon gene counts.
    """

    source_path = Path(path)
    delimiter = "," if source_path.suffix.lower() == ".csv" else "\t"
    counts: dict[str, float] = {}

    with source_path.open(encoding="utf-8", newline="") as handle:
        rows = [
            row
            for row in csv.reader(handle, delimiter=delimiter)
            if row and any(cell.strip() for cell in row)
        ]

    if not rows:
        raise ValueError("tRNA count table is empty.")

    start_idx = 0
    if len(rows[0]) >= 2:
        try:
            float(rows[0][1])
        except ValueError:
            start_idx = 1

    for row in rows[start_idx:]:
        if len(row) < 2:
            raise ValueError(f"Expected at least two columns in tRNA count table row: {row!r}")
        key = row[0].strip().upper()
        if not key:
            continue
        counts[key] = counts.get(key, 0.0) + float(row[1].strip())

    if not counts:
        raise ValueError("No valid tRNA or codon counts were found in input table.")
    return counts


def _run_reference_trna_weights(args):
    """
    Derive tAI codon adaptation weights from a two-column tRNA count table and export JSON.
    """

    counts = _read_two_column_counts(args.input)
    adaptation = AdaptationMetrics(GeneticCode.from_ncbi(args.genetic_code))
    weights = adaptation.tai_weights_from_trna_counts(
        counts,
        kingdom=args.kingdom,
        input_key=args.input_key,
    )
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(weights, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote tRNA adaptation weights ({len(weights)} codons): {destination}")
    return 0


def _run_reference_show(args):
    """
    Load, validate, and print a reference profile as formatted JSON.
    """

    manager = ReferenceManager()
    profile = manager.load(args.input)
    print(json.dumps(profile.to_dict(), indent=2, sort_keys=True))
    return 0


def main(argv=None):
    """
    Parse command-line arguments, execute the selected subcommand, and report user errors cleanly.

    Args:
        argv (list[str] | None): Optional CLI token list (defaults to sys.argv[1:]).

    Returns:
        int: Process exit status code.
    """

    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.handler(args))
    except (CodonLensError, OSError, ValueError) as exc:
        parser.exit(2, f"codonlens: error: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
