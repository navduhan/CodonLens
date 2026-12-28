# CodonLens

CodonLens is a Python library and command-line package (`codonlens` / `CodonLens`) for coding-sequence validation, boundary-safe isolate CDS pooling, codon-usage and multi-host adaptation estimation, comparative statistics, phylogenetic clock diagnostics, and constrained synonymous sequence design.

```{image} assets/codonlens_graphical_abstract.png
:alt: CodonLens workflow across sequence validation, codon-usage estimation, synonymous design, comparative statistics, and phylogenetics
:align: center
:width: 100%
```

Every output records validation diagnostics, translation-table resolution, reference provenance, software versions, input SHA-256 checksums, and random seeds.

## Installation

Install the zero-dependency core analysis library and CLI from GitHub:

```bash
python -m pip install git+https://github.com/navduhan/CodonLens.git
```

Install all optional scientific, plotting, and phylogenetic Python dependencies:

```bash
python -m pip install "CodonLens[all] @ git+https://github.com/navduhan/CodonLens.git"
```

For local development:

```bash
git clone https://github.com/navduhan/CodonLens.git
cd CodonLens
python -m pip install --editable ".[dev,all]"
```

Phylogenetic workflows invoke `mafft`, `trimal`, `iqtree3` (or `iqtree`), or `fasttree` on `PATH`; `environment.yml` installs those external binaries together with `CodonLens`.

```{toctree}
:maxdepth: 2
:caption: User guide

getting_started
input_validation
metrics
interpretation
cli
```

```{toctree}
:maxdepth: 2
:caption: Developer reference

api
```

## Project information

- **Author:** Naveen Duhan
- **Version:** 1.0.0
- **License:** MIT
- **Source code:** [github.com/navduhan/CodonLens](https://github.com/navduhan/CodonLens)
- **Issue tracker:** [GitHub Issues](https://github.com/navduhan/CodonLens/issues)
