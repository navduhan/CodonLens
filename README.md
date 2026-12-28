# CodonLens

[![Version](https://img.shields.io/badge/version-1.0.0-0f2744.svg)](https://github.com/navduhan/CodonLens)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-d93829.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-0f2744.svg)](https://opensource.org/licenses/MIT)

CodonLens analyzes coding-sequence usage, multi-host translational adaptation, evolutionary selection regimes, and synonymous sequence designs from nucleotide FASTA, GenBank, GFF3 + genome FASTA, CSV/TSV, or ZIP inputs. Standard codon-usage scripts frequently corrupt results silently when INSDC `/transl_table` or `/codon_start` qualifiers are dropped, when discordant GFF3 CDS splice phases are concatenated without verification, or when multi-ORF genomes are pooled across reading-frame boundaries without resetting terminal stop codons. Short coding regions (`<=100` codons), duplicate isolates across cross-validation folds, and clade-confounded heterochronous sampling dates introduce further statistical distortion. CodonLens combines annotation-aware reading-frame and translation-table guards, boundary-safe isolate CDS pooling, small-sample and background-corrected estimators, multi-constraint synonymous design, leakage-resistant comparative statistics, and phylogenetic temporal diagnostics in one Python library and command-line package (`codonlens` / `CodonLens`).

![CodonLens workflow](docs/assets/codonlens_graphical_abstract.png)

## Core Subsystems

- **Validation and boundary-safe pooling (`SequenceParser`, `SequenceValidator`, `CDSAggregator`):** Enforces INSDC `/transl_table` (`1`–`33`), `/codon_start` (`1`, `2`, `3`), `/translation` parity, `<`/`>` partial feature bounds, and multi-exon GFF3 splice-phase continuity (`(prev.phase - prev_len) % 3`). Isolate-level pooling resets reading frames and strips terminal stops per ORF so cross-gene junctions never contaminate dinucleotide O/E ratios or codon-pair scores.
- **Intrinsic, compositional, and host-adaptation estimators (`CodonAnalyzer`):** Computes Sharp & Li `CAI` (with configurable zero-count floor and Monte Carlo `eCAI`), Puigbò synonymous `RCDI`, dos Reis `tAI` from GtRNAdb anticodon copy counts, `RSCU`, Wright `ENC`, Novembre background-corrected `ENC'` ($N'_c$), Sun pseudocount-weighted 5'-box `ENC`, `FOP`, `CBI`, `ICDI`, `GRAVY`, aromaticity, positional `GC1`/`GC2`/`GC3`/`GC3s`, frame-specific (`pos12`, `pos23`, `pos31`) 16-dinucleotide O/E ratios with synonymous permutation nulls, Nei–Gojobori pairwise/sliding $d_N/d_S$ ($\omega$), and multi-host 59-codon `SiD`, cosine, Euclidean, and Jensen–Shannon distances.
- **Constrained synonymous sequence design (`CodonOptimizer`):** Generates ranked synonymous candidates for `optimize`, `deoptimize`, `match` (largest-remainder host apportionment), and two-species Angov `harmonize` while preserving 100% amino-acid identity across target `GC` bands, `CpG`/`UpA` O/E targets, forbidden motifs and Type II/IIS restriction sites, homopolymer limits, and weighted Nussinov 5'-initiation stem-loop penalties (`ecoli_expression`, `mammalian_mrna`, `golden_gate`, and `viral_cpg_deoptimize` presets).
- **Comparative inference and phylogenetics (`ComparativeAnalyzer`, `PhylogeneticAnalyzer`, `TemporalAnalyzer`):** Runs estimand-locked paired and two-sample tests (`mean` vs `distribution`) with percentile bootstrap intervals, Benjamini–Hochberg FDR, $\Delta\text{RSCU}$ optimal-codon discovery, standardized PCA, correspondence analysis (COA), SHA-256 duplicate-grouped or sequence-identity-clustered (`cluster_sequences_by_identity`) `StratifiedGroupKFold` shrinkage LDA, nucleotide/codon-threaded/protein MAFFT + trimAl + IQ-TREE 3 / FastTree inference, Robinson–Foulds topology comparisons, $O(N^2)$ root-to-tip clock regression with clade-stratified date permutations, and 600-DPI headless ETE 4 + Matplotlib figures.

## Installation

### Using `uv` (recommended)

```bash
uv sync --all-extras
uv run codonlens --version
```

### Using `pip`

```bash
# Dependency-free core analysis and CLI directly from GitHub
pip install git+https://github.com/navduhan/CodonLens.git

# Full scientific stack (NumPy, SciPy, pandas, scikit-learn, Biopython, ETE 4, Matplotlib, Plotly)
pip install "CodonLens[all] @ git+https://github.com/navduhan/CodonLens.git"
```

### Conda environment for external phylogenetic binaries

Phylogenetic alignment and tree inference call `mafft`, `trimal`, `iqtree3` (or `iqtree2` / `iqtree`), and `FastTree` on `PATH`:

```bash
conda env create -f environment.yml
conda activate codonlens
```

### Platform support

- **Core engine and Python scientific stack (`analysis`, `io`, `plot`, `interactive`, `report`):** Cross-platform pure Python on Linux (`x86_64`, `aarch64`), macOS (`arm64`, `x86_64`), and Windows under Python $\ge 3.10$.
- **Tree manipulation (`phylo`):** Uses `ete4` (`ETE 4`) natively across Python $\ge 3.10$ without legacy `cgi` shims or Qt display servers.
- **External alignment and ML tree binaries (`mafft`, `trimal`, `iqtree3`/`iqtree`, `FastTree`):** Supported natively on Linux and macOS (and on Windows via WSL2 or Conda/Bioconda).

## Command-Line Usage

```bash
# Analyze a multi-FASTA against target and host references with 600-DPI publication plots
codonlens analyze coding_sequences.fasta \
  --reference human_reference.json \
  --host human_reference.json \
  --host swine_reference.json \
  --formats json,csv,xlsx,html \
  --plots \
  --plot-formats png,pdf,svg,tiff \
  --output results_out

# Boundary-safe genome-wide CDS aggregation from genome FASTA + GFF3 across 4 worker processes
codonlens analyze genome.fna \
  --gff annotations.gff3 \
  --metadata sample_metadata.tsv \
  --aggregate-by isolate \
  --gene-key gene \
  --focus-gene ORF5 \
  --threads 4 \
  --plots \
  --output isolate_out

# Two-species Angov codon harmonization with 5'-initiation secondary-structure penalty
codonlens optimize egfp.fasta \
  --direction harmonize \
  --donor-reference aequorea_reference.json \
  --reference ecoli_reference.json \
  --penalize-5prime-structure \
  --remove-site GAATTC \
  --remove-site GGATCC \
  --candidates 10 \
  --plots \
  --output egfp_harmonized

# Codon-threaded ML phylogeny with clade-stratified root-to-tip date permutations and trait heatmap
codonlens phylogeny coding_sequences.fasta \
  --metadata sample_metadata.tsv \
  --align-mode codon \
  --group-key genotype \
  --temporal \
  --date-key collection_year \
  --permutations 1000 \
  --strata-key genotype \
  --trait-results isolate_out/genome_wide/analysis.json \
  --output phylo_out

# Build reference profiles from CDS FASTA, Kazusa, CoCoPUTs, or GtRNAdb anticodon counts
codonlens reference build host_cds.fasta --name sus_scrofa -o sus_scrofa_reference.json
codonlens reference trna-weights gtrnadb_anticodons.tsv --kingdom eukaryote -o human_tai_weights.json
```

## Command-Line Options (`analyze` / `compare`)

| Option | Default | Description |
| :--- | :--- | :--- |
| `input` | required | Input FASTA, GenBank, CSV/TSV, ZIP archive, or raw coding sequence |
| `-o, --output` | `codonlens_results` | Output directory for tables, JSON, logs, and figures |
| `--format` | inferred | Explicit input format (`fasta`, `genbank`, `csv`, `tsv`, `zip`) |
| `--gff` | off | GFF3 annotation file paired with a genome FASTA input |
| `--metadata` | off | CSV or TSV sample metadata joined by `--metadata-id-column` (`identifier`) |
| `--aggregate-by` | off | Metadata column grouping CDSs per isolate for boundary-safe pooling |
| `--gene-key` | `gene` | Metadata column containing gene or ORF names |
| `--focus-gene` | off | Gene name exported separately alongside genome-wide pooling (repeatable) |
| `--reference` | off | Target codon reference profile (`.json`, `.csv`, or `.tsv`) |
| `--host` | off | Host reference profile for multi-host comparison (repeatable) |
| `--formats` | `json,csv,html` | Comma-separated subset of `json,csv,tsv,xlsx,html,pdf` |
| `--plots` | off | Render 600-DPI Matplotlib publication plots and `plot_manifest.json` |
| `--plot-formats` | `png` | Comma-separated subset of `png,pdf,svg,tif,tiff,html` |
| `--plot-group-key` | `genotype` | Metadata column used to stratify publication figures |
| `--genetic-code` | auto / `1` | NCBI translation table ID (honors record `transl_table` when omitted) |
| `--frame` | `0` | 0-based reading-frame offset (`0`, `1`, or `2`) |
| `--partial` | off | Allow partial coding sequences without start/stop errors |
| `--ambiguous` | `reject` | Policy for IUPAC-ambiguous codons (`reject`, `skip`, or `allow`) |
| `--window`, `--step` | `30`, `1` | Sliding-window width and stride in codons for positional CAI |
| `--simulate-cai` | `0` | Number of synonymous Monte Carlo shuffles for expected CAI (`eCAI`) |
| `--threads` | `1` | Parallel worker processes for batch sequence analysis |
| `--lenient` | off | Record validation errors in output tables instead of aborting |

## Python API

```python
from codonlens import (
    AnalysisConfig,
    CDSAggregator,
    CodonAnalyzer,
    CodonOptimizer,
    ComparativeAnalyzer,
    OptimizationConfig,
    ReferenceManager,
    SequenceParser,
)

records = SequenceParser().parse("isolate_cds.gb")
host_ref = ReferenceManager().load("sus_scrofa_reference.json")

analyzer = CodonAnalyzer(AnalysisConfig(threads=4), reference=host_ref, hosts={"swine": host_ref})
isolates = CDSAggregator(analyzer).analyze(records, isolate_key="isolate", gene_key="gene")
genome_results = [item.genome_result for item in isolates]

optimal = ComparativeAnalyzer().identify_optimal_codons(genome_results, score_key="enc_sun")
design = CodonOptimizer(host_ref.counts).optimize(
    records[0].sequence,
    OptimizationConfig.from_preset("mammalian_mrna", candidates=5, seed=42),
)
```

## Output Files (`<output>/`)

- `analysis.json`, `summary.csv`, `summary.tsv`, and `analysis.xlsx`: full nested JSON records, flattened scalar tables, and multi-sheet Excel workbooks (`Summary`, `Codon_counts`, `RSCU`, `Dinucleotide_OE`, `Dinucleotide_bias`, `Validation`, `Hosts`).
- `report.html` and optional `report.pdf`: standalone summary report.
- `aggregation.json`, `genome_wide/`, `per_gene/`, and `focus_<gene>/`: isolate-pooled and gene-resolved outputs when `--aggregate-by` is active.
- `rscu_clustermap.*`, `coa_biplot.*`, `rscu_pca_biplot.*`, `evolutionary_diagnostics.*`, `positional_dinucleotides.*`, `codon_preference_upset.*`, `optimal_codon_volcano.*`, `metagene_ramp.*`, `host_adaptation_landscape.*`, and `plot_manifest.json`: 600-DPI figures written when `--plots` is enabled.
- `optimization.json`, `optimized.fasta`, and `optimization_summary.{png,pdf}`: ranked synonymous sequence candidates and trade-off diagnostics from `codonlens optimize`.
- `phylogeny.json`, `inference/phylogeny.treefile`, `inference/phylogeny.dated.nwk`, and `figures/{phylogeny,time_tree,temporal_signal,lineage_through_time,tree_with_heatmap}.{png,pdf}`: phylogenetic and strict-clock outputs from `codonlens phylogeny`.
- `config.json`, `command.txt`, and `codonlens.log`: serialized configuration, exact CLI invocation, and timestamped execution log.

## License

MIT License (`MIT`). Developed by Naveen Duhan, Department of Veterinary and Biomedical Sciences, South Dakota State University.
