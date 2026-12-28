# Author: Naveen Duhan
# Created: 2025-07-20

"""
Multiple-sequence alignment, maximum-likelihood phylogenetic inference, root-to-tip
temporal clock diagnostics, and Robinson-Foulds topology comparisons.

Wraps MAFFT (nucleotide, codon-threaded, or protein space), trimAl filtering, and
IQ-TREE 3 / FastTree tree reconstruction, alongside O(N^2) tree-traversal root-to-tip
regression with clade-stratified date-randomization permutations via ETE 4.
"""

import math
import random
import shutil
import subprocess
import tempfile
from collections import defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Literal

from codonlens.exceptions import OptionalDependencyError
from codonlens.genetic_code import GeneticCode
from codonlens.models import SequenceRecord


@dataclass
class PhylogenyResult:
    """
    File paths, substitution model, and executed command history from a tree-inference run.
    """

    input_fasta: str
    alignment: str
    tree: str
    method: str
    model: str
    commands: list[list[str]]
    trimmed_alignment: str | None = None
    report: str | None = None

    def to_dict(self) -> dict[str, Any]:
        """
        Convert run metadata to a JSON-serializable dictionary.

        Returns:
            dict[str, Any]: Alignment paths, tree path, inferred model, and command vectors in a JSON-
                serializable mapping.
        """

        return asdict(self)


@dataclass
class TemporalSignalResult:
    """
    Root-to-tip strict-clock regression parameters, permutation p-values, and tip residuals.
    """

    rate: float
    intercept: float
    root_date: float
    r_value: float
    r_squared: float
    p_value: float
    p_value_kind: str
    regression_p_value_unadjusted: float
    permutation_p_value: float | None
    permutations: int
    random_seed: int | None
    standard_error: float
    sample_dates: dict[str, float]
    root_to_tip: dict[str, float]
    fitted_distances: dict[str, float]
    residuals: dict[str, float]
    rooting: str = "midpoint"
    outgroup_leaves: list[str] | None = None

    def to_dict(self) -> dict[str, Any]:
        """
        Convert regression diagnostics to a JSON-serializable dictionary.

        Returns:
            dict[str, Any]: Slope, intercept, R-squared, root date, and permutation diagnostics in a JSON-
                serializable mapping.
        """

        return asdict(self)


class PhylogeneticAnalyzer:
    """
    Coordinate MAFFT alignment, codon back-threading, trimAl filtering, and IQ-TREE 3 / FastTree runs.
    """

    def __init__(
        self,
        *,
        mafft: str = "mafft",
        iqtree: str | None = None,
        fasttree: str | None = None,
        trimal: str = "trimal",
    ):
        self.mafft = mafft
        self.iqtree = (
            iqtree
            or shutil.which("iqtree3")
            or shutil.which("iqtree2")
            or shutil.which("iqtree")
            or "iqtree"
        )
        self.fasttree = (
            fasttree or shutil.which("FastTree") or shutil.which("fasttree") or "FastTree"
        )
        self.trimal = trimal

    @staticmethod
    def write_fasta(records: Iterable[SequenceRecord], destination: str | Path) -> Path:
        """
        Write three or more uniquely identified non-empty sequence records to wrapped FASTA.

        Args:
            records (Iterable[SequenceRecord]): Sequence records to stage; at least three unique non-empty
                records are required.
            destination (str | Path): Destination FASTA file path.

        Returns:
            Path: Path to the staged FASTA file.

        Raises:
            AnalysisError: If fewer than three usable records are supplied or identifiers are not unique.
        """

        output = Path(destination)
        materialized = list(records)
        if len(materialized) < 3:
            raise ValueError("At least three sequences are required for phylogenetic inference.")
        identifiers = [rec.identifier for rec in materialized]
        if len(set(identifiers)) != len(identifiers):
            raise ValueError("Sequence identifiers must be unique for phylogenetic inference.")

        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("w", encoding="utf-8") as handle:
            for rec in materialized:
                sequence = "".join(rec.sequence.split()).upper()
                if not sequence:
                    raise ValueError(f"Sequence {rec.identifier!r} is empty.")
                handle.write(f">{rec.identifier}\n")
                for idx in range(0, len(sequence), 80):
                    handle.write(sequence[idx : idx + 80] + "\n")
        return output

    @staticmethod
    def _execute(command: list[str], *, stdout: Path | None = None) -> None:
        """
        Invoke an external executable without a shell and surface stderr diagnostics on failure.
        """

        try:
            if stdout is None:
                completed = subprocess.run(command, check=False, capture_output=True, text=True)
            else:
                stdout.parent.mkdir(parents=True, exist_ok=True)
                with stdout.open("w", encoding="utf-8") as handle:
                    completed = subprocess.run(
                        command,
                        check=False,
                        stdout=handle,
                        stderr=subprocess.PIPE,
                        text=True,
                    )
        except FileNotFoundError as exc:
            raise RuntimeError(f"Required executable was not found: {command[0]}") from exc

        if completed.returncode != 0:
            diagnostic = (completed.stderr or completed.stdout or "No diagnostic output.").strip()
            raise RuntimeError(
                f"Command failed ({completed.returncode}): {' '.join(command)}\n{diagnostic}"
            )

    def align(
        self,
        input_fasta: str | Path,
        output_fasta: str | Path,
        *,
        method: Literal["auto", "linsi", "einsi", "fftnsi", "fftns"] = "auto",
        threads: int = 1,
    ) -> tuple[Path, list[str]]:
        """
        Align sequences using MAFFT and return the aligned FASTA path and argument vector.

        Args:
            input_fasta (str | Path): Path to the unaligned input FASTA.
            output_fasta (str | Path): Destination path for the aligned FASTA.
            method (Literal['auto', 'linsi', 'einsi', 'fftnsi', 'fftns']): MAFFT strategy. 'auto' lets MAFFT
                choose. Defaults to 'auto'.
            threads (int): Worker threads passed to MAFFT. Defaults to 1.

        Returns:
            tuple[Path, list[str]]: Path to the aligned FASTA and the MAFFT argument vector that produced it.
        """

        methods = {
            "auto": ["--auto"],
            "linsi": ["--localpair", "--maxiterate", "1000"],
            "einsi": ["--genafpair", "--maxiterate", "1000"],
            "fftnsi": ["--fftnsi"],
            "fftns": ["--fftns"],
        }
        if method not in methods:
            raise ValueError(f"Unsupported MAFFT method: {method}")
        if threads < 1:
            raise ValueError("threads must be at least one.")

        command = [
            self.mafft,
            *methods[method],
            "--thread",
            str(threads),
            "--inputorder",
            str(input_fasta),
        ]
        output = Path(output_fasta)
        self._execute(command, stdout=output)
        return output, command

    def trim(
        self,
        alignment: str | Path,
        destination: str | Path,
        *,
        mode: Literal["automated1", "gappyout", "strict"] = "automated1",
        required: bool = False,
    ) -> tuple[Path, list[str] | None]:
        """
        Filter alignment columns with trimAl, or copy unchanged if optional and trimAl is absent.

        Args:
            alignment (str | Path): Path to the input alignment.
            destination (str | Path): Destination path for the trimmed alignment.
            mode (Literal['automated1', 'gappyout', 'strict']): trimAl column filtering mode. Defaults to
                'automated1'.
            required (bool): Whether a missing trimAl executable is an error. False copies the alignment
                unchanged. Defaults to False.

        Returns:
            tuple[Path, list[str] | None]: Path to the resulting alignment and the trimAl argument vector, or
                None when trimAl was skipped.
        """

        source = Path(alignment)
        output = Path(destination)
        executable = shutil.which(self.trimal)
        if executable is None:
            if required:
                raise RuntimeError(f"Required executable was not found: {self.trimal}")
            output.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, output)
            return output, None

        command = [executable, f"-{mode}", "-in", str(source), "-out", str(output), "-fasta"]
        self._execute(command)
        return output, command

    def infer_tree(
        self,
        alignment: str | Path,
        output_prefix: str | Path,
        *,
        method: Literal["iqtree", "fasttree"] = "iqtree",
        sequence_type: Literal["nt", "aa"] = "nt",
        model: str = "MFP",
        bootstrap: int = 1000,
        threads: int = 1,
    ) -> tuple[Path, str | None, list[str]]:
        """
        Reconstruct a maximum-likelihood phylogeny via IQ-TREE 3 (or IQ-TREE 2) or FastTree.

        Args:
            alignment (str | Path): Path to the aligned input FASTA.
            output_prefix (str | Path): Prefix for the tree and log files written by the inference program.
            method (Literal['iqtree', 'fasttree']): Inference program, 'iqtree' or 'fasttree'. Defaults to
                'iqtree'.
            sequence_type (Literal['nt', 'aa']): Whether the alignment is nucleotide ('nt') or amino acid
                ('aa'). Defaults to 'nt'.
            model (str): Substitution model, or 'MFP' to let ModelFinder select one. Defaults to 'MFP'.
            bootstrap (int): Ultrafast bootstrap replicates. Defaults to 1000.
            threads (int): Worker threads passed to the inference program. Defaults to 1.

        Returns:
            tuple[Path, str | None, list[str]]: Path to the Newick tree, the selected substitution model where
                reported, and the argument vector used.
        """

        source = Path(alignment)
        prefix = Path(output_prefix)
        prefix.parent.mkdir(parents=True, exist_ok=True)

        if method == "iqtree":
            if bootstrap < 1000:
                raise ValueError("IQ-TREE ultrafast bootstrap must be at least 1,000.")
            command = [
                self.iqtree,
                "-s",
                str(source),
                "--prefix",
                str(prefix),
                "-m",
                model,
                "-B",
                str(bootstrap),
                "-T",
                str(threads),
                "--redo",
            ]
            self._execute(command)
            tree = Path(f"{prefix}.treefile")
            return tree, str(Path(f"{prefix}.iqtree")), command

        if method != "fasttree":
            raise ValueError(f"Unsupported tree method: {method}")

        tree = Path(f"{prefix}.tree")
        command = (
            [self.fasttree, "-nt", "-gtr", str(source)]
            if sequence_type == "nt"
            else [self.fasttree, "-lg", str(source)]
        )
        self._execute(command, stdout=tree)
        return tree, None, command

    @staticmethod
    def _read_fasta_sequences(fasta_path: Path) -> dict[str, str]:
        """
        Read aligned FASTA entries while preserving '-' gap characters.
        """

        sequences: dict[str, list[str]] = {}
        current_id = None
        with fasta_path.open(encoding="utf-8") as handle:
            for raw_line in handle:
                line = raw_line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    header = line[1:].strip()
                    if not header:
                        raise ValueError("Aligned FASTA contains an empty sequence header.")
                    current_id = header.split(maxsplit=1)[0]
                    if current_id in sequences:
                        raise ValueError(f"Duplicate identifier in aligned FASTA: {current_id}")
                    sequences[current_id] = []
                elif current_id is None:
                    raise ValueError("Aligned FASTA contains sequence data before the first header.")
                else:
                    sequences[current_id].append("".join(line.split()))
        return {ident: "".join(parts) for ident, parts in sequences.items()}

    def codon_align(
        self,
        records: Iterable[SequenceRecord],
        output_fasta: str | Path,
        *,
        genetic_code: int = 1,
        method: Literal["auto", "linsi", "einsi", "fftnsi", "fftns"] = "auto",
        threads: int = 1,
    ) -> tuple[Path, list[str]]:
        """
        Translate CDSs to protein, align with MAFFT, and back-thread triplets onto amino-acid columns.

        Args:
            records (Iterable[SequenceRecord]): Coding sequence records to align in codon space.
            output_fasta (str | Path): Destination path for the codon-aligned FASTA.
            genetic_code (int): NCBI translation table used for the protein translation step. Defaults to 1.
            method (Literal['auto', 'linsi', 'einsi', 'fftnsi', 'fftns']): MAFFT strategy applied to the
                translated sequences. Defaults to 'auto'.
            threads (int): Worker threads passed to MAFFT. Defaults to 1.

        Returns:
            tuple[Path, list[str]]: Path to the codon-aligned FASTA and the MAFFT argument vector that produced
                it.
        """

        materialized = list(records)
        if len(materialized) < 3:
            raise ValueError("At least three sequences are required for phylogenetic inference.")
        identifiers = [rec.identifier for rec in materialized]
        if len(set(identifiers)) != len(identifiers):
            raise ValueError("Sequence identifiers must be unique for phylogenetic inference.")

        code = GeneticCode.from_ncbi(genetic_code)
        sense_codons_by_id: dict[str, list[str]] = {}
        protein_records: list[SequenceRecord] = []

        for rec in materialized:
            normalized = "".join(rec.sequence.split()).upper().replace("U", "T")
            if not normalized:
                raise ValueError(f"Sequence {rec.identifier!r} is empty.")
            if len(normalized) % 3 != 0:
                raise ValueError(
                    f"Sequence {rec.identifier!r} length ({len(normalized)}) is not divisible by 3."
                )
            codons = [normalized[idx : idx + 3] for idx in range(0, len(normalized), 3)]
            sense_codons: list[str] = []
            amino_acids: list[str] = []
            for codon_idx, codon in enumerate(codons):
                aa = code.translate(codon)
                if aa is None:
                    raise ValueError(
                        f"Sequence {rec.identifier!r} contains ambiguous or invalid codon {codon!r}."
                    )
                if aa == "*":
                    if codon_idx < len(codons) - 1:
                        raise ValueError(
                            f"Sequence {rec.identifier!r} contains internal stop codon {codon!r} "
                            f"at codon {codon_idx + 1}."
                        )
                    continue
                sense_codons.append(codon)
                amino_acids.append(aa)
            if not sense_codons:
                raise ValueError(f"Sequence {rec.identifier!r} contains no sense codons.")
            sense_codons_by_id[rec.identifier] = sense_codons
            protein_records.append(
                SequenceRecord(identifier=rec.identifier, sequence="".join(amino_acids))
            )

        output = Path(output_fasta)
        output.parent.mkdir(parents=True, exist_ok=True)

        with tempfile.TemporaryDirectory() as tmp_dir:
            temp_root = Path(tmp_dir)
            protein_fasta = self.write_fasta(protein_records, temp_root / "proteins.fasta")
            aligned_proteins_path, command = self.align(
                protein_fasta,
                temp_root / "proteins.aligned.fasta",
                method=method,
                threads=threads,
            )
            aligned_proteins = self._read_fasta_sequences(aligned_proteins_path)

        if set(aligned_proteins) != set(identifiers):
            raise ValueError(
                "Aligned protein FASTA identifiers do not match input coding sequences."
            )

        with output.open("w", encoding="utf-8") as handle:
            for ident in identifiers:
                aligned_aa = aligned_proteins[ident].upper()
                codons = sense_codons_by_id[ident]
                codon_cursor = 0
                threaded: list[str] = []
                for symbol in aligned_aa:
                    if symbol == "-":
                        threaded.append("---")
                    else:
                        if codon_cursor >= len(codons):
                            raise ValueError(
                                f"Aligned protein sequence for {ident!r} has more residues "
                                "than sense codons."
                            )
                        codon = codons[codon_cursor]
                        if code.translate(codon) != symbol:
                            raise ValueError(
                                f"Aligned residue {symbol!r} does not match codon {codon!r} "
                                f"in {ident!r}."
                            )
                        threaded.append(codon)
                        codon_cursor += 1
                if codon_cursor != len(codons):
                    raise ValueError(
                        f"Aligned protein sequence for {ident!r} consumed {codon_cursor} "
                        f"of {len(codons)} codons."
                    )
                codon_alignment = "".join(threaded)
                handle.write(f">{ident}\n")
                for idx in range(0, len(codon_alignment), 80):
                    handle.write(codon_alignment[idx : idx + 80] + "\n")
        return output, command

    def run(
        self,
        records: Iterable[SequenceRecord],
        output_directory: str | Path,
        *,
        name: str = "phylogeny",
        align_method: Literal["auto", "linsi", "einsi", "fftnsi", "fftns"] = "auto",
        align_mode: Literal["nucleotide", "codon", "protein"] = "nucleotide",
        sequence_type: Literal["nt", "aa"] = "nt",
        genetic_code: int = 1,
        tree_method: Literal["iqtree", "fasttree"] = "iqtree",
        trim: bool = True,
        trim_required: bool = False,
        model: str = "MFP",
        bootstrap: int = 1000,
        threads: int = 1,
    ) -> PhylogenyResult:
        """
        Execute FASTA staging, alignment, optional trimAl filtering, and ML tree inference.

        Args:
            records (Iterable[SequenceRecord]): Sequence records forming the input dataset.
            output_directory (str | Path): Directory receiving all alignment, tree, and log files.
            name (str): Base name applied to the generated files. Defaults to 'phylogeny'.
            align_method (Literal['auto', 'linsi', 'einsi', 'fftnsi', 'fftns']): MAFFT strategy. Defaults to
                'auto'.
            align_mode (Literal['nucleotide', 'codon', 'protein']): Whether to align in nucleotide, codon, or
                protein space. Defaults to 'nucleotide'.
            sequence_type (Literal['nt', 'aa']): Alignment alphabet passed to tree inference. Defaults to 'nt'.
            genetic_code (int): NCBI translation table used when align_mode requires translation. Defaults to 1.
            tree_method (Literal['iqtree', 'fasttree']): Inference program, 'iqtree' or 'fasttree'. Defaults to
                'iqtree'.
            trim (bool): Whether to run trimAl column filtering. Defaults to True.
            trim_required (bool): Whether a missing trimAl executable is an error. Defaults to False.
            model (str): Substitution model, or 'MFP' for ModelFinder. Defaults to 'MFP'.
            bootstrap (int): Ultrafast bootstrap replicates. Defaults to 1000.
            threads (int): Worker threads passed to each external program. Defaults to 1.

        Returns:
            PhylogenyResult: Paths, model selection, and command vectors for every stage of the completed run.
        """

        if align_mode not in {"nucleotide", "codon", "protein"}:
            raise ValueError(f"Unsupported alignment mode: {align_mode}")
        if sequence_type not in {"nt", "aa"}:
            raise ValueError(f"Unsupported sequence_type: {sequence_type}")

        materialized = list(records)
        directory = Path(output_directory)
        fasta = self.write_fasta(materialized, directory / f"{name}.fasta")
        effective_sequence_type: Literal["nt", "aa"] = sequence_type

        if align_mode == "codon":
            alignment, align_command = self.codon_align(
                materialized,
                directory / f"{name}.aligned.fasta",
                genetic_code=genetic_code,
                method=align_method,
                threads=threads,
            )
            effective_sequence_type = "nt"
        elif align_mode == "protein":
            alignment, align_command = self.align(
                fasta,
                directory / f"{name}.aligned.fasta",
                method=align_method,
                threads=threads,
            )
            effective_sequence_type = "aa"
        else:
            alignment, align_command = self.align(
                fasta,
                directory / f"{name}.aligned.fasta",
                method=align_method,
                threads=threads,
            )

        commands = [align_command]
        analysis_alignment = alignment
        trimmed = None
        if trim:
            trimmed, trim_command = self.trim(
                alignment,
                directory / f"{name}.trimmed.fasta",
                required=trim_required,
            )
            analysis_alignment = trimmed
            if trim_command:
                commands.append(trim_command)

        tree, report, tree_command = self.infer_tree(
            analysis_alignment,
            directory / name,
            method=tree_method,
            sequence_type=effective_sequence_type,
            model=model,
            bootstrap=bootstrap,
            threads=threads,
        )
        commands.append(tree_command)
        fasttree_model = (
            "GTR/CAT approximation" if effective_sequence_type == "nt" else "LG/CAT approximation"
        )
        return PhylogenyResult(
            input_fasta=str(fasta),
            alignment=str(alignment),
            trimmed_alignment=str(trimmed) if trimmed else None,
            tree=str(tree),
            method=tree_method,
            model=model if tree_method == "iqtree" else fasttree_model,
            commands=commands,
            report=report,
        )


class TemporalAnalyzer:
    """
    Root-to-tip strict-clock regression, stratified date randomization, and time-tree scaling.
    """

    @staticmethod
    def _import_ete4() -> Any:
        """
        Import ETE 4 Tree lazily when phylogenetic tree manipulation is requested.
        """

        from ete4 import Tree

        return Tree

    @staticmethod
    def _set_outgroup_safe(tree: Any, outgroup: Any) -> None:
        """
        Re-root an ETE 4 tree while reconciling unequal support values across a bifurcating root.
        """

        if outgroup is None or outgroup is tree or getattr(outgroup, "is_root", False):
            return
        if len(tree.children) == 2 and tree.children[0].support != tree.children[1].support:
            supports = [child.support for child in tree.children if child.support is not None]
            merged = max(supports) if supports else None
            tree.children[0].support = merged
            tree.children[1].support = merged
        tree.set_outgroup(outgroup)

    @classmethod
    def load_tree(cls, tree: str | Path | Any, *, midpoint_root: bool = True) -> Any:
        """
        Load or deep-copy an ETE 4 tree and optionally root at the midpoint outgroup.

        Args:
            tree (str | Path | Any): Newick file path, Newick string, or an existing ETE 4 tree object.
            midpoint_root (bool): Whether to re-root the tree at its midpoint. Defaults to True.

        Returns:
            Any: Loaded ETE 4 tree, deep-copied when an existing tree object was supplied.
        """

        try:
            Tree = cls._import_ete4()
        except (ImportError, ModuleNotFoundError) as exc:
            raise OptionalDependencyError(
                "Temporal phylogenetics requires ete4; install the 'phylo' extra."
            ) from exc

        tree_object: Any = tree
        if hasattr(tree_object, "traverse"):
            loaded = tree_object.copy("deepcopy")
        else:
            if isinstance(tree, Path) or (
                isinstance(tree, str) and "(" not in tree and Path(tree).is_file()
            ):
                newick_text = Path(tree).read_text(encoding="utf-8").strip()
            else:
                newick_text = str(tree).strip()
            try:
                loaded = Tree(newick_text, parser=0)
            except Exception:
                loaded = Tree(newick_text, parser=1)

        if midpoint_root and len(loaded) > 2:
            outgroup = loaded.get_midpoint_outgroup()
            if outgroup is not None:
                cls._set_outgroup_safe(loaded, outgroup)
        return loaded

    def temporal_signal(
        self,
        tree: str | Path | Any,
        sample_dates: Mapping[str, float | int],
        *,
        strata: Mapping[str, Any] | None = None,
        midpoint_root: bool = True,
        optimize_root: bool = False,
        permutations: int = 0,
        random_seed: int = 1,
    ) -> TemporalSignalResult:
        """
        Regress root-to-tip genetic divergence against decimal sampling year with O(N^2)
        branch-root optimization and optional clade-stratified date permutations.

        Args:
            tree (str | Path | Any): Newick file path, Newick string, or an ETE 4 tree object.
            sample_dates (Mapping[str, float | int]): Decimal sampling year keyed by tip name.
            strata (Mapping[str, Any] | None): Clade or genotype label per tip, constraining permutations to
                within-stratum date shuffles. None permutes globally.
            midpoint_root (bool): Whether to midpoint-root before regression. Defaults to True.
            optimize_root (bool): Whether to search all branches for the root maximizing R-squared. Defaults to
                False.
            permutations (int): Date randomizations used for the empirical P value. 0 skips the permutation
                test.
            random_seed (int): Random seed controlling the permutations. Defaults to 1.

        Returns:
            TemporalSignalResult: Regression slope, intercept, R-squared, inferred root date, and permutation
                diagnostics.
        """

        loaded = self.load_tree(tree, midpoint_root=False)
        usable = {
            leaf.name: float(sample_dates[leaf.name])
            for leaf in loaded.leaves()
            if leaf.name in sample_dates and math.isfinite(float(sample_dates[leaf.name]))
        }
        if len(usable) < 3 or len(set(usable.values())) < 2:
            raise ValueError(
                "Temporal analysis requires at least three tips across two sampling dates."
            )
        if permutations < 0:
            raise ValueError("permutations cannot be negative.")

        try:
            from scipy.stats import linregress
        except ImportError as exc:
            raise OptionalDependencyError(
                "Temporal regression requires scipy; install the 'analysis' extra."
            ) from exc

        # Precompute candidate root-to-tip distance vectors in two tree traversals

        ordered_usable = list(usable)
        depth: dict[Any, float] = {loaded: 0.0}
        for node in loaded.traverse("preorder"):
            if not node.is_root:
                depth[node] = depth[node.up] + float(node.dist or 0.0)

        leaf_nodes = {leaf.name: leaf for leaf in loaded.leaves() if leaf.name in usable}
        root_distances = {name: depth[leaf_nodes[name]] for name in ordered_usable}
        candidates: list[tuple[str, list[str] | None, dict[str, float]]] = [
            ("current", None, root_distances)
        ]

        if midpoint_root and len(loaded) > 2:
            midpoint_tree = loaded.copy("deepcopy")
            outgroup = midpoint_tree.get_midpoint_outgroup()
            if outgroup is not None and outgroup is not midpoint_tree and not outgroup.is_root:
                leaves = [leaf.name for leaf in outgroup.leaves()]
                self._set_outgroup_safe(midpoint_tree, outgroup)
                midpoint_distances = {
                    name: float(midpoint_tree.get_distance(midpoint_tree, name))
                    for name in ordered_usable
                }
                candidates.append(("midpoint", leaves, midpoint_distances))

        if optimize_root:
            name_to_idx = {name: idx for idx, name in enumerate(ordered_usable)}
            all_leaf_names: dict[Any, list[str]] = {}
            subtree_usable_indices: dict[Any, list[int]] = {}

            for node in loaded.traverse("postorder"):
                if node.is_leaf:
                    all_leaf_names[node] = [node.name]
                    subtree_usable_indices[node] = (
                        [name_to_idx[node.name]] if node.name in name_to_idx else []
                    )
                else:
                    merged_names: list[str] = []
                    merged_indices: list[int] = []
                    for child in node.children:
                        merged_names.extend(all_leaf_names[child])
                        merged_indices.extend(subtree_usable_indices[child])
                    all_leaf_names[node] = merged_names
                    subtree_usable_indices[node] = merged_indices

            node_dists: dict[Any, list[float]] = {
                loaded: [root_distances[name] for name in ordered_usable]
            }
            for node in loaded.traverse("preorder"):
                if node.is_root:
                    continue
                branch_length = float(node.dist or 0.0)
                current = [dist + branch_length for dist in node_dists[node.up]]
                for leaf_idx in subtree_usable_indices[node]:
                    current[leaf_idx] -= 2.0 * branch_length
                node_dists[node] = current

            root_children = loaded.children
            bifurcating_root = len(root_children) == 2
            for index, node in enumerate(loaded.traverse("preorder")):
                if node.is_root:
                    continue
                if bifurcating_root and node.up is loaded:
                    partner = root_children[1] if root_children[0] is node else root_children[0]
                else:
                    partner = node.up
                d_node = node_dists[node]
                d_partner = node_dists[partner]
                branch_distances = {
                    name: 0.5 * (d_node[i] + d_partner[i])
                    for i, name in enumerate(ordered_usable)
                }
                candidates.append(
                    (f"optimized_branch_{index}", all_leaf_names[node], branch_distances)
                )

        # Select candidate root maximizing R^2 subject to positive slope and valid root age

        usable_dates = [usable[name] for name in ordered_usable]
        evaluated: list[tuple[float, str, list[str] | None, Any, dict[str, float]]] = []
        for rooting, outgroup_leaves, candidate_dists in candidates:
            regression = linregress(
                usable_dates,
                [candidate_dists[name] for name in ordered_usable],
            )
            if not math.isfinite(regression.slope) or regression.slope <= 0:
                continue
            root_date = -float(regression.intercept) / float(regression.slope)
            if root_date > min(usable_dates):
                continue
            evaluated.append(
                (float(regression.rvalue**2), rooting, outgroup_leaves, regression, candidate_dists)
            )

        if not evaluated:
            raise ValueError(
                "No tested root produced a positive, temporally valid root-to-tip regression."
            )

        _, rooting, outgroup_leaves, regression, distances = max(evaluated, key=lambda item: item[0])
        if rooting.startswith("optimized_branch_") and outgroup_leaves:
            winning_tree = loaded.copy("deepcopy")
            winning_outgroup = (
                winning_tree[outgroup_leaves[0]]
                if len(outgroup_leaves) == 1
                else winning_tree.common_ancestor(*outgroup_leaves)
            )
            self._set_outgroup_safe(winning_tree, winning_outgroup)
            distances = {
                name: float(winning_tree.get_distance(winning_tree, name)) for name in ordered_usable
            }
            regression = linregress(usable_dates, [distances[name] for name in ordered_usable])

        if not math.isfinite(regression.slope) or regression.slope <= 0:
            raise ValueError(
                "The rooted tree has no positive temporal signal; a time scale cannot be estimated."
            )

        root_date = -float(regression.intercept) / float(regression.slope)
        fitted = {
            name: float(regression.intercept + regression.slope * date)
            for name, date in usable.items()
        }
        residuals = {name: distances[name] - fitted[name] for name in usable}

        # Optional global or clade-stratified date-randomization permutation test

        permutation_p_value = None
        if permutations:
            observed_r_squared = float(regression.rvalue**2)
            ordered_names = ordered_usable
            observed_dates = [usable[name] for name in ordered_names]
            candidate_distances = [
                [cand_dists[name] for name in ordered_names]
                for _, _, _, _, cand_dists in evaluated
            ]
            generator = random.Random(random_seed)
            exceedances = 0

            stratum_indices: dict[Any, list[int]] = defaultdict(list)
            if strata:
                for idx, name in enumerate(ordered_names):
                    stratum_indices[strata.get(name, "default")].append(idx)

            for _ in range(permutations):
                shuffled_dates = observed_dates.copy()
                if strata:
                    for group_idxs in stratum_indices.values():
                        sub_dates = [shuffled_dates[i] for i in group_idxs]
                        generator.shuffle(sub_dates)
                        for i, d_val in zip(group_idxs, sub_dates, strict=True):
                            shuffled_dates[i] = d_val
                else:
                    generator.shuffle(shuffled_dates)

                best_null = 0.0
                for candidate_values in candidate_distances:
                    null_regression = linregress(shuffled_dates, candidate_values)
                    if not math.isfinite(null_regression.slope) or null_regression.slope <= 0:
                        continue
                    null_root_date = -float(null_regression.intercept) / float(null_regression.slope)
                    if null_root_date > min(shuffled_dates):
                        continue
                    best_null = max(best_null, float(null_regression.rvalue**2))
                if best_null >= observed_r_squared:
                    exceedances += 1

            permutation_p_value = (exceedances + 1) / (permutations + 1)

        reported_p_value = (
            permutation_p_value if permutation_p_value is not None else float(regression.pvalue)
        )
        return TemporalSignalResult(
            rate=float(regression.slope),
            intercept=float(regression.intercept),
            root_date=root_date,
            r_value=float(regression.rvalue),
            r_squared=float(regression.rvalue**2),
            p_value=reported_p_value,
            p_value_kind=(
                "stratified_date_randomization"
                if permutation_p_value is not None and strata
                else "root_optimized_date_randomization"
                if permutation_p_value is not None
                else "unadjusted_regression"
            ),
            regression_p_value_unadjusted=float(regression.pvalue),
            permutation_p_value=permutation_p_value,
            permutations=permutations,
            random_seed=random_seed if permutations else None,
            standard_error=float(regression.stderr),
            sample_dates=usable,
            root_to_tip=distances,
            fitted_distances=fitted,
            residuals=residuals,
            rooting=rooting,
            outgroup_leaves=outgroup_leaves,
        )

    def date_tree(
        self,
        tree: str | Path | Any,
        signal: TemporalSignalResult,
        *,
        midpoint_root: bool = True,
    ) -> Any:
        """
        Assign strict-clock calendar dates to internal and terminal nodes of an ETE 4 tree.

        Args:
            tree (str | Path | Any): Newick file path, Newick string, or an ETE 4 tree object.
            signal (TemporalSignalResult): Fitted temporal signal supplying the clock rate and root date.
            midpoint_root (bool): Whether to midpoint-root before dating. Defaults to True.

        Returns:
            Any: ETE 4 tree whose nodes carry strict-clock calendar dates in node.props.
        """

        loaded = self.load_tree(tree, midpoint_root=False)
        if signal.outgroup_leaves:
            outgroup = (
                loaded[signal.outgroup_leaves[0]]
                if len(signal.outgroup_leaves) == 1
                else loaded.common_ancestor(*signal.outgroup_leaves)
            )
            self._set_outgroup_safe(loaded, outgroup)
        elif midpoint_root:
            outgroup = loaded.get_midpoint_outgroup()
            if outgroup is not None:
                self._set_outgroup_safe(loaded, outgroup)

        for node in loaded.traverse("preorder"):
            distance = float(loaded.get_distance(loaded, node))
            fitted_date = signal.root_date + distance / signal.rate
            node.add_prop("calendar_date", fitted_date)
            if node.is_leaf and node.name in signal.sample_dates:
                node.add_prop("observed_date", signal.sample_dates[node.name])
                node.add_prop("fitted_date", fitted_date)
                node.props["calendar_date"] = signal.sample_dates[node.name]

        epsilon = 1e-6
        for node in loaded.traverse("postorder"):
            if not node.is_leaf:
                latest_allowed = (
                    min(float(child.props["calendar_date"]) for child in node.children) - epsilon
                )
                node.props["calendar_date"] = min(float(node.props["calendar_date"]), latest_allowed)
        return loaded

    @staticmethod
    def lineage_through_time(tree: Any, *, points: int = 200) -> dict[str, list[float]]:
        """
        Count active phylogenetic branches across an evenly spaced calendar-year grid.

        Args:
            tree (Any): Dated ETE 4 tree to traverse.
            points (int): Number of evenly spaced grid points across the tree's time span. Defaults to 200.

        Returns:
            dict[str, list[float]]: Calendar years and the matching count of active lineages at each grid point.
        """

        if points < 2:
            raise ValueError("points must be at least two.")
        nodes = [node for node in tree.traverse() if not node.is_root]
        if not nodes or any("calendar_date" not in node.props for node in tree.traverse()):
            raise ValueError("Every tree node must contain a calendar_date feature.")

        start = float(tree.props["calendar_date"])
        end = max(float(node.props["calendar_date"]) for node in tree.leaves())
        if end <= start:
            raise ValueError("Dated tree must span a positive calendar interval.")

        step = (end - start) / (points - 1)
        times = [start + idx * step for idx in range(points)]
        lineages = [
            float(
                sum(
                    1
                    for node in nodes
                    if float(node.up.props["calendar_date"])
                    <= t_val
                    <= float(node.props["calendar_date"])
                )
            )
            for t_val in times
        ]
        return {"time": times, "lineages": lineages}


class PhylogeneticComparator:
    """
    Topological concordance comparison across trees sharing four or more leaf identifiers.
    """

    def robinson_foulds(self, first: str | Path | Any, second: str | Path | Any) -> dict[str, Any]:
        """
        Compute unrooted Robinson-Foulds distance after pruning both trees to shared tips.

        Args:
            first (str | Path | Any): First tree as a Newick path, Newick string, or ETE 4 tree.
            second (str | Path | Any): Second tree in any of the same forms.

        Returns:
            dict[str, Any]: Robinson-Foulds distance, its theoretical maximum, the normalized distance, and the
                number of shared tips compared.
        """

        loader = TemporalAnalyzer()
        first_tree = loader.load_tree(first, midpoint_root=False)
        second_tree = loader.load_tree(second, midpoint_root=False)
        shared = sorted(set(first_tree.leaf_names()) & set(second_tree.leaf_names()))
        if len(shared) < 4:
            raise ValueError("Robinson-Foulds comparison requires at least four shared tips.")

        first_tree.prune(shared, preserve_branch_length=True)
        second_tree.prune(shared, preserve_branch_length=True)
        comparison = first_tree.robinson_foulds(second_tree, unrooted_trees=True)
        distance = int(comparison[0])
        maximum = int(comparison[1])
        return {
            "shared_tips": len(shared),
            "tip_names": shared,
            "distance": distance,
            "maximum_distance": maximum,
            "normalized_distance": distance / maximum if maximum else 0.0,
        }
