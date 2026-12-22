# Author: Naveen Duhan
# Created: 2025-07-20

"""
Command-line argument parser definitions for CodonLens subcommands.
"""

import argparse

from codonlens.__version__ import __author__, __version__
from codonlens.constants import (
    OPTIMIZATION_DIRECTIONS,
    OPTIMIZATION_PRESETS,
    SUPPORTED_INPUT_FORMATS,
)


def _add_analysis_arguments(parser):
    """
    Attach shared sequence-analysis and plotting options to analyze and compare subparsers.

    Args:
        parser (argparse.ArgumentParser): Subparser receiving analysis flags.
    """

    # Input files, metadata, and aggregation options

    parser.add_argument("input", help="FASTA, GenBank, CSV/TSV, ZIP, or raw coding sequence.")
    parser.add_argument("--format", choices=SUPPORTED_INPUT_FORMATS, help="Explicit input format override.")
    parser.add_argument("--gff", help="GFF3 annotation file when input is a genome FASTA.")
    parser.add_argument("--threads", type=int, default=1, help="Worker processes for batch execution.")
    parser.add_argument("--metadata", help="CSV or TSV sample metadata joined by sequence identifier.")
    parser.add_argument("--metadata-id-column", default="identifier", help="Metadata ID column name.")
    parser.add_argument(
        "--aggregate-by",
        help="Metadata column grouping CDS records per isolate for boundary-safe genome pooling.",
    )
    parser.add_argument("--gene-key", default="gene", help="Metadata column containing gene names.")
    parser.add_argument(
        "--focus-gene",
        action="append",
        default=[],
        help="Gene name to export separately alongside genome-wide aggregation (repeatable).",
    )

    # Reference profiles, output formats, and figure generation

    parser.add_argument("--reference", help="Target codon reference profile (JSON, CSV, or TSV).")
    parser.add_argument(
        "--host",
        action="append",
        default=[],
        help="Host reference profile for multi-host comparison (repeatable).",
    )
    parser.add_argument("--output", "-o", default="codonlens_results", help="Output directory.")
    parser.add_argument(
        "--formats",
        default="json,csv,html",
        help="Comma-separated report formats from json,csv,tsv,xlsx,html,pdf.",
    )
    parser.add_argument(
        "--plots",
        action="store_true",
        help="Generate static 600-DPI figures and optional self-contained HTML plots.",
    )
    parser.add_argument(
        "--plot-formats",
        default="png",
        help="Comma-separated figure extensions from png,pdf,svg,tif,tiff,html.",
    )
    parser.add_argument(
        "--plot-group-key",
        default="genotype",
        help="Metadata column used to stratify publication plots.",
    )
    parser.add_argument(
        "--rscu-preference-threshold",
        type=float,
        default=1.6,
        help="Group-mean RSCU cutoff for preferred-codon UpSet intersections.",
    )
    parser.add_argument(
        "--upset-max-intersections",
        type=int,
        default=20,
        help="Maximum preferred-codon intersections shown in the UpSet plot.",
    )

    # Genetic code, validation rules, and sliding-window options

    parser.add_argument(
        "--genetic-code",
        type=int,
        default=None,
        help="NCBI translation table ID (defaults to sequence annotation or table 1).",
    )
    parser.add_argument("--frame", type=int, choices=(0, 1, 2), default=0, help="0-based reading frame offset.")
    parser.add_argument("--partial", action="store_true", help="Permit partial coding sequences.")
    parser.add_argument(
        "--no-require-start",
        action="store_true",
        help="Do not require a start codon at 5' end.",
    )
    parser.add_argument("--no-require-stop", action="store_true", help="Do not require a terminal stop codon.")
    parser.add_argument(
        "--ambiguous",
        choices=("reject", "skip", "allow"),
        default="reject",
        help="Policy for IUPAC-ambiguous codons.",
    )
    parser.add_argument("--window", type=int, default=30, help="Sliding-window width in codons.")
    parser.add_argument("--step", type=int, default=1, help="Sliding-window stride in codons.")
    parser.add_argument("--simulate-cai", type=int, default=0, help="Monte Carlo synonymous shuffles for eCAI.")
    parser.add_argument("--seed", type=int, default=1, help="Random seed for simulations.")
    parser.add_argument(
        "--lenient",
        action="store_true",
        help="Record validation failures in the output report instead of aborting.",
    )
    parser.add_argument("--log-level", default="INFO", help="Logging threshold (DEBUG, INFO, WARNING, ERROR).")


def build_parser(handlers=None):
    """
    Construct the top-level CodonLens CLI parser and all subcommand parsers.

    Args:
        handlers (dict | None): Optional mapping from subcommand keys to execution callables.

    Returns:
        argparse.ArgumentParser: Configured command-line argument parser.
    """

    dispatch = handlers or {}

    parser = argparse.ArgumentParser(
        prog="codonlens",
        description=(
            "CodonLens: Coding-sequence validation, codon-usage and host-adaptation metrics, "
            "comparative statistics, phylogenetics, and constrained synonymous sequence design."
        ),
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"CodonLens {__version__} ({__author__})",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    # Subcommand: analyze & compare

    analyze = subparsers.add_parser(
        "analyze",
        help="Validate and analyze a coding sequence or batch sequence file.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    _add_analysis_arguments(analyze)
    if "analyze" in dispatch:
        analyze.set_defaults(handler=dispatch["analyze"])

    compare = subparsers.add_parser(
        "compare",
        help="Compare coding sequences against one or more host reference profiles.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    _add_analysis_arguments(compare)
    if "compare" in dispatch:
        compare.set_defaults(handler=dispatch["compare"])

    # Subcommand: phylogeny

    phylogeny = subparsers.add_parser(
        "phylogeny",
        help="Align coding sequences, infer a maximum-likelihood tree, and run temporal diagnostics.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    phylogeny.add_argument("input", help="Input FASTA or supported sequence file.")
    phylogeny.add_argument("--format", choices=SUPPORTED_INPUT_FORMATS, help="Explicit input format override.")
    phylogeny.add_argument("--metadata", help="CSV or TSV sample metadata joined by identifier.")
    phylogeny.add_argument("--metadata-id-column", default="identifier", help="Metadata ID column name.")
    phylogeny.add_argument("--group-key", default="group", help="Metadata column used to color tree tips.")
    phylogeny.add_argument("--date-key", help="Metadata column containing decimal sampling years.")
    phylogeny.add_argument("--temporal", action="store_true", help="Fit root-to-tip strict-clock diagnostics.")
    phylogeny.add_argument(
        "--permutations",
        type=int,
        default=0,
        help="Number of date-randomization permutations for --temporal.",
    )
    phylogeny.add_argument(
        "--strata-key",
        help="Metadata column used to stratify date permutations within clades or genotypes.",
    )
    phylogeny.add_argument("--seed", type=int, default=1, help="Random seed for temporal permutations.")
    phylogeny.add_argument("--output", "-o", default="codonlens_phylogeny", help="Output directory.")
    phylogeny.add_argument("--tree-method", choices=("iqtree", "fasttree"), default="iqtree")
    phylogeny.add_argument(
        "--align-method",
        choices=("auto", "linsi", "einsi", "fftnsi", "fftns"),
        default="auto",
    )
    phylogeny.add_argument(
        "--align-mode",
        choices=("nucleotide", "codon", "protein"),
        default="nucleotide",
        help="Alignment coordinate space for MAFFT.",
    )
    phylogeny.add_argument(
        "--trait-results",
        help="Serialized analysis.json file used to render tree_with_heatmap figures.",
    )
    phylogeny.add_argument("--model", default="MFP", help="IQ-TREE substitution model or ModelFinder mode.")
    phylogeny.add_argument("--bootstrap", type=int, default=1000, help="Ultrafast bootstrap replicates.")
    phylogeny.add_argument("--threads", type=int, default=1, help="CPU threads passed to external binaries.")
    phylogeny.add_argument("--no-trim", action="store_true", help="Skip trimAL alignment trimming.")
    phylogeny.add_argument("--log-level", default="INFO", help="Logging threshold.")
    if "phylogeny" in dispatch:
        phylogeny.set_defaults(handler=dispatch["phylogeny"])

    # Subcommand: optimize

    optimize = subparsers.add_parser(
        "optimize",
        help="Design ranked synonymous coding sequences under multi-objective constraints.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    optimize.add_argument("input", help="Input FASTA file or raw coding sequence.")
    optimize.add_argument("--reference", required=True, help="Target reference profile (JSON, CSV, or TSV).")
    optimize.add_argument("--output", "-o", default="codonlens_optimization", help="Output directory.")
    optimize.add_argument("--direction", choices=OPTIMIZATION_DIRECTIONS, default="optimize")
    optimize.add_argument(
        "--donor-reference",
        help="Donor organism reference profile required for --direction harmonize.",
    )
    optimize.add_argument(
        "--preset",
        choices=tuple(OPTIMIZATION_PRESETS.keys()),
        help="Named sequence-design preset.",
    )
    optimize.add_argument(
        "--penalize-5prime-structure",
        action="store_true",
        help="Penalize base-pairing stem potential across the 5' translation-initiation window.",
    )
    optimize.add_argument(
        "--plots",
        action="store_true",
        help="Render optimization_summary.png and optimization_summary.pdf.",
    )
    optimize.add_argument("--candidates", type=int, default=5, help="Number of ranked candidate sequences.")
    optimize.add_argument("--iterations", type=int, default=5000, help="Stochastic search iterations.")
    optimize.add_argument("--seed", type=int, default=1, help="Random seed for candidate search.")
    optimize.add_argument(
        "--genetic-code",
        type=int,
        default=None,
        help="NCBI translation table ID (defaults to sequence annotation or reference table).",
    )
    optimize.add_argument("--target-gc", type=float, help="Target fractional GC content (0.0 to 1.0).")
    optimize.add_argument(
        "--gc-tolerance",
        type=float,
        default=0.05,
        help="Allowed GC deviation around target.",
    )
    optimize.add_argument("--avoid-motif", action="append", default=[], help="Forbidden motif (repeatable).")
    optimize.add_argument("--preserve-motif", action="append", default=[], help="Required motif (repeatable).")
    optimize.add_argument("--remove-site", action="append", default=[], help="Restriction site to eliminate.")
    optimize.add_argument(
        "--add-site",
        action="append",
        default=[],
        help="Restriction site to retain/introduce.",
    )
    optimize.add_argument("--max-homopolymer", type=int, default=6, help="Maximum identical-base run length.")
    optimize.add_argument("--target-cpg", type=float, help="Target CpG observed/expected ratio.")
    optimize.add_argument("--target-upa", type=float, help="Target UpA observed/expected ratio.")
    optimize.add_argument("--log-level", default="INFO", help="Logging threshold.")
    if "optimize" in dispatch:
        optimize.set_defaults(handler=dispatch["optimize"])

    # Subcommand: reference

    reference = subparsers.add_parser("reference", help="Build, inspect, or convert codon reference profiles.")
    reference_sub = reference.add_subparsers(dest="reference_command", required=True)

    reference_list = reference_sub.add_parser("list", help="List bundled codon usage profiles as JSON.")
    if "reference_list" in dispatch:
        reference_list.set_defaults(handler=dispatch["reference_list"])

    reference_build = reference_sub.add_parser(
        "build",
        help="Build a versioned JSON reference profile from CDS, Kazusa, or CoCoPUTs tables.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    reference_build.add_argument("input", help="Input CDS FASTA/GenBank, Kazusa text, or CoCoPUTs TSV.")
    reference_build.add_argument("--name", required=True, help="Profile identifier.")
    reference_build.add_argument("--output", "-o", required=True, help="Destination JSON path.")
    reference_build.add_argument(
        "--input-format",
        choices=("cds", "kazusa", "cocoputs"),
        default="cds",
        help="Source format for reference construction.",
    )
    reference_build.add_argument("--species", help="Species filter when parsing CoCoPUTs tables.")
    reference_build.add_argument("--source", default="user CDS set", help="Provenance label.")
    reference_build.add_argument("--reference-version", default="1", help="Profile version tag.")
    reference_build.add_argument(
        "--genetic-code",
        type=int,
        default=None,
        help="NCBI translation table ID (defaults to sequence annotation or table 1).",
    )
    if "reference_build" in dispatch:
        reference_build.set_defaults(handler=dispatch["reference_build"])

    reference_show = reference_sub.add_parser("show", help="Validate and print a reference profile as JSON.")
    reference_show.add_argument("input", help="Reference profile path or bundled profile name.")
    if "reference_show" in dispatch:
        reference_show.set_defaults(handler=dispatch["reference_show"])

    reference_trna = reference_sub.add_parser(
        "trna-weights",
        help="Derive tAI wobble-adaptation weights from a 2-column anticodon or codon count table.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    reference_trna.add_argument("input", help="Two-column CSV or TSV of anticodon or codon gene copy counts.")
    reference_trna.add_argument("--output", "-o", required=True, help="Destination JSON weights file.")
    reference_trna.add_argument(
        "--kingdom",
        choices=("eukaryote", "bacteria"),
        default="eukaryote",
        help="s_ij wobble-pairing parameter set.",
    )
    reference_trna.add_argument(
        "--input-key",
        choices=("anticodon", "codon"),
        default="anticodon",
        help="Identifier type in column 1.",
    )
    reference_trna.add_argument("--genetic-code", type=int, default=1, help="NCBI translation table ID.")
    if "reference_trna" in dispatch:
        reference_trna.set_defaults(handler=dispatch["reference_trna"])

    return parser
