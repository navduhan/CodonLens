# Author: Naveen Duhan
# Created: 2025-07-20

"""
Shared constants, supported export formats, and named sequence-design presets for CodonLens.
"""

from typing import Any

STANDARD_BASES = ("A", "C", "G", "T")

DINUCLEOTIDES = tuple(f"{b1}{b2}" for b1 in STANDARD_BASES for b2 in STANDARD_BASES)

SUPPORTED_REPORT_FORMATS = ("json", "csv", "tsv", "xlsx", "html", "pdf")

SUPPORTED_PLOT_FORMATS = ("png", "pdf", "svg", "tif", "tiff", "html")

SUPPORTED_INPUT_FORMATS = ("fasta", "genbank", "csv", "tsv", "zip")

OPTIMIZATION_DIRECTIONS = ("optimize", "deoptimize", "match", "harmonize")

OPTIMIZATION_PRESETS: dict[str, dict[str, Any]] = {
    "ecoli_expression": {
        "direction": "optimize",
        "target_gc": 0.52,
        "gc_tolerance": 0.10,
        "remove_restriction_sites": ("GAATTC", "GGATCC", "AAGCTT", "CTCGAG", "CATATG"),
        "avoid_motifs": ("AGGAGG", "TAAGGAG"),
        "max_homopolymer": 6,
        "penalize_5prime_structure": True,
    },
    "mammalian_mrna": {
        "direction": "optimize",
        "target_gc": 0.56,
        "gc_tolerance": 0.10,
        "avoid_motifs": ("AATAAA", "ATTAAA", "ATTTA"),
        "max_homopolymer": 5,
        "target_upa": 0.45,
        "penalize_5prime_structure": True,
    },
    "golden_gate": {
        "direction": "optimize",
        "remove_restriction_sites": ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG", "GAAGAC", "GTCTTC"),
        "max_homopolymer": 6,
    },
    "viral_cpg_deoptimize": {
        "direction": "match",
        "target_cpg": 0.25,
        "target_upa": 0.50,
        "max_homopolymer": 6,
    },
}

OPTIMIZATION_DEFAULTS: dict[str, Any] = {
    "direction": "optimize",
    "candidates": 5,
    "iterations": 5000,
    "seed": 1,
    "target_gc": None,
    "gc_tolerance": 0.05,
    "avoid_motifs": (),
    "preserve_motifs": (),
    "remove_restriction_sites": (),
    "add_restriction_sites": (),
    "max_homopolymer": 6,
    "target_cpg": None,
    "target_upa": None,
    "cai_weight": 1.0,
    "gc_weight": 1.0,
    "motif_penalty": 10.0,
    "pair_weight": 0.0,
    "penalize_5prime_structure": False,
    "five_prime_window_nt": 42,
    "max_5prime_stem_score": 12.0,
    "structure_weight": 0.15,
}
