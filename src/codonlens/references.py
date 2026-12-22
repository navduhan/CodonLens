# Author: Naveen Duhan
# Created: 2025-07-20

"""
Codon usage reference profile construction, importers, and JSON serialization.

Supports building versioned codon count profiles directly from validated CDS collections,
Kazusa codon-usage tables, CoCoPUTs genome/tissue TSV files, and two-column CSV/TSV tables.
"""

import csv
import hashlib
import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from codonlens.exceptions import ReferenceDataError
from codonlens.genetic_code import GeneticCode
from codonlens.models import SequenceRecord, ValidationConfig
from codonlens.validation import SequenceValidator

_KAZUSA_ENTRY_RE = re.compile(
    r"\b([ACGTUacgtu]{3})\s+([0-9]+(?:\.[0-9]+)?)(?:\s*\(\s*([0-9]+(?:\.[0-9]+)?)\s*\))?"
)


@dataclass
class ReferenceProfile:
    """
    Versioned sense-codon count table paired with genetic-code and provenance metadata.
    """

    name: str
    counts: dict[str, float]
    genetic_code: int = 1
    version: str = "1"
    source: str = "user-supplied"
    description: str = ""
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self):
        """
        Convert profile fields to a JSON-serializable dictionary.

        Returns:
            dict[str, Any]: Profile name, genetic code, version, source, and codon counts in a JSON-serializable
                mapping.
        """

        return asdict(self)


class ReferenceManager:
    """
    In-memory registry and file importer/exporter for codon usage ReferenceProfile objects.
    """

    def __init__(self):
        """
        Initialize the registry with the synthetic 'uniform_standard' equal-count baseline.
        """

        code = GeneticCode.from_ncbi(1)
        self._profiles: dict[str, ReferenceProfile] = {
            "uniform_standard": ReferenceProfile(
                name="uniform_standard",
                counts={codon: 1.0 for codon, aa in code.forward_table.items() if aa != "*"},
                source="CodonLens synthetic baseline",
                description="Equal-count non-biological sense-codon baseline for testing and normalization.",
                metadata={"biological": False},
            )
        }

    def register(self, profile: ReferenceProfile, *, replace: bool = False) -> None:
        """
        Validate sense-codon counts and register a ReferenceProfile by name.

        Args:
            profile (ReferenceProfile): Profile instance to validate and store.
            replace (bool): Overwrite an existing profile registered under the same name.
        """

        if profile.name in self._profiles and not replace:
            existing = self._profiles[profile.name]
            if existing.to_dict() == profile.to_dict():
                return
            raise ReferenceDataError(f"Reference profile already exists: {profile.name}")

        code = GeneticCode.from_ncbi(profile.genetic_code)
        sense = {codon for codon, aa in code.forward_table.items() if aa != "*"}
        invalid = set(profile.counts) - set(code.forward_table)
        if invalid:
            raise ReferenceDataError(
                f"Reference contains unsupported codons: {', '.join(sorted(invalid))}"
            )
        if any(float(val) < 0 for val in profile.counts.values()):
            raise ReferenceDataError("Reference counts must be non-negative.")

        profile.counts = {codon: float(profile.counts.get(codon, 0.0)) for codon in sorted(sense)}
        if not sum(profile.counts.values()):
            raise ReferenceDataError("Reference contains no positive sense-codon counts.")

        self._profiles[profile.name] = profile

    def from_sequences(
        self,
        name: str,
        records: list[SequenceRecord],
        *,
        genetic_code: int = 1,
        version: str = "1",
        source: str = "user CDS set",
    ) -> ReferenceProfile:
        """
        Construct a ReferenceProfile by pooling codon counts across validated CDS records.

        Args:
            name (str): Unique identifier for the resulting profile.
            records (list[SequenceRecord]): Coding sequences used to tally sense codons.
            genetic_code (int): NCBI translation table ID.
            version (str): Version label recorded in profile metadata.
            source (str): Provenance string describing the CDS source.

        Returns:
            ReferenceProfile: Registered codon-count reference profile.
        """

        if not records:
            raise ReferenceDataError(
                "At least one coding sequence is required to build a reference profile."
            )

        validator = SequenceValidator(ValidationConfig(genetic_code=genetic_code))
        code = validator.genetic_code
        counts = {codon: 0.0 for codon, aa in code.forward_table.items() if aa != "*"}
        checksums = []

        for record in records:
            report = validator.validate(record, raise_on_error=True)
            framed = report.normalized_sequence[validator.config.reading_frame :]
            for idx in range(0, len(framed) - 2, 3):
                codon = framed[idx : idx + 3]
                if codon in counts:
                    counts[codon] += 1.0
            checksums.append(hashlib.sha256(report.normalized_sequence.encode()).hexdigest())

        profile = ReferenceProfile(
            name,
            counts,
            genetic_code,
            version,
            source,
            metadata={"sequence_count": len(records), "sequence_sha256": checksums},
        )
        self.register(profile)
        return profile

    def get(self, name: str) -> ReferenceProfile:
        """
        Retrieve a registered ReferenceProfile by name.

        Args:
            name (str): Name under which the profile was registered.

        Returns:
            ReferenceProfile: The registered reference profile.

        Raises:
            ReferenceDataError: If no profile is registered under that name.
        """

        try:
            return self._profiles[name]
        except KeyError as exc:
            raise ReferenceDataError(f"Unknown reference profile: {name}") from exc

    def list(self) -> list[dict[str, Any]]:
        """
        Return summary metadata for all currently registered reference profiles.

        Returns:
            list[dict[str, Any]]: Summary metadata for every registered profile, one mapping per profile.
        """

        return [
            {
                "name": prof.name,
                "version": prof.version,
                "source": prof.source,
                "genetic_code": prof.genetic_code,
                "description": prof.description,
            }
            for prof in self._profiles.values()
        ]

    def save(self, name: str, path: str | Path) -> Path:
        """
        Write a registered ReferenceProfile to a formatted JSON file.

        Args:
            name (str): Name of the registered profile to write.
            path (str | Path): Destination JSON file path.

        Returns:
            Path: Path to the file that was written.
        """

        destination = Path(path)
        destination.write_text(
            json.dumps(self.get(name).to_dict(), indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        return destination

    def load(self, path: str | Path, *, replace: bool = False) -> ReferenceProfile:
        """
        Load a ReferenceProfile from JSON or a two-column codon CSV/TSV file and register it.

        Args:
            path (str | Path): Path to a profile JSON file or a two-column codon count CSV/TSV.
            replace (bool): Whether to overwrite an existing profile of the same name. Defaults to False.

        Returns:
            ReferenceProfile: The profile that was loaded and registered.
        """

        source_path = Path(path)
        if source_path.suffix.lower() == ".json":
            payload = json.loads(source_path.read_text(encoding="utf-8"))
            profile = ReferenceProfile(**payload)
        else:
            delimiter = "," if source_path.suffix.lower() == ".csv" else "\t"
            with source_path.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter=delimiter))
            counts = {
                row["codon"].upper().replace("U", "T"): float(row.get("count", row.get("frequency", 0)))
                for row in rows
            }
            profile = ReferenceProfile(source_path.stem, counts, source=str(source_path))

        self.register(profile, replace=replace)
        return profile

    def from_kazusa(
        self,
        name: str,
        source_text_or_path: str | Path,
        *,
        genetic_code: int = 1,
        version: str = "1",
        source: str = "Kazusa Codon Usage Database",
    ) -> ReferenceProfile:
        """
        Import a Kazusa codon-usage table (from raw text or file path) and register it.

        Args:
            name (str): Name under which to register the imported profile.
            source_text_or_path (str | Path): Raw Kazusa table text, or a path to a file holding it.
            genetic_code (int): NCBI translation table identifier. Defaults to 1.
            version (str): Version string recorded on the profile. Defaults to '1'.
            source (str): Provenance string recorded on the profile. Defaults to 'Kazusa Codon Usage Database'.

        Returns:
            ReferenceProfile: The imported and registered reference profile.
        """

        if isinstance(source_text_or_path, Path):
            text = source_text_or_path.read_text(encoding="utf-8")
        else:
            candidate = Path(source_text_or_path)
            try:
                is_file = (
                    "\n" not in source_text_or_path
                    and len(source_text_or_path) < 1024
                    and candidate.is_file()
                )
            except OSError:
                is_file = False
            text = candidate.read_text(encoding="utf-8") if is_file else source_text_or_path

        code = GeneticCode.from_ncbi(genetic_code)
        sense = {codon for codon, aa in code.forward_table.items() if aa != "*"}
        matches = list(_KAZUSA_ENTRY_RE.finditer(text))
        if not matches:
            raise ReferenceDataError("No valid Kazusa codon entries were found.")

        counts: dict[str, float] = {}
        used_counts = False
        for match in matches:
            codon = match.group(1).upper().replace("U", "T")
            freq_str, count_str = match.group(2), match.group(3)
            if count_str is not None:
                value = float(count_str)
                used_counts = True
            else:
                value = float(freq_str)
            if codon in sense:
                counts[codon] = counts.get(codon, 0.0) + value

        profile = ReferenceProfile(
            name=name,
            counts=counts,
            genetic_code=genetic_code,
            version=version,
            source=source,
            description="Imported from Kazusa codon usage table.",
            metadata={"format": "kazusa", "value_type": "count" if used_counts else "frequency"},
        )
        self.register(profile)
        return profile

    def from_cocoputs(
        self,
        name: str,
        path: str | Path,
        *,
        species: str | None = None,
        genetic_code: int = 1,
        version: str = "1",
        source: str = "CoCoPUTs",
    ) -> ReferenceProfile:
        """
        Import a CoCoPUTs TSV or CSV codon-count table, optionally filtered by species or TaxID.

        Args:
            name (str): Name under which to register the imported profile.
            path (str | Path): Path to the CoCoPUTs TSV or CSV codon count table.
            species (str | None): Species name or TaxID used to select a single row. None uses the whole table.
            genetic_code (int): NCBI translation table identifier. Defaults to 1.
            version (str): Version string recorded on the profile. Defaults to '1'.
            source (str): Provenance string recorded on the profile. Defaults to 'CoCoPUTs'.

        Returns:
            ReferenceProfile: The imported and registered reference profile.
        """

        source_path = Path(path)
        raw_text = source_path.read_text(encoding="utf-8")
        lines = [line for line in raw_text.splitlines() if line.strip()]
        if not lines:
            raise ReferenceDataError(f"CoCoPUTs file is empty: {source_path}")

        if source_path.suffix.lower() == ".csv":
            delimiter = ","
        elif "\t" in lines[0]:
            delimiter = "\t"
        elif "," in lines[0]:
            delimiter = ","
        else:
            delimiter = "\t"

        reader = csv.DictReader(lines, delimiter=delimiter)
        fieldnames = reader.fieldnames or []
        code = GeneticCode.from_ncbi(genetic_code)
        sense = {codon for codon, aa in code.forward_table.items() if aa != "*"}

        codon_columns: dict[str, str] = {}
        for col in fieldnames:
            norm_col = col.strip().upper().replace("U", "T")
            if norm_col in code.forward_table:
                codon_columns[norm_col] = col

        missing_sense = sense - set(codon_columns)
        if missing_sense:
            raise ReferenceDataError(
                f"CoCoPUTs table is missing sense codon columns: {', '.join(sorted(missing_sense)[:5])}"
            )

        rows = list(reader)
        if not rows:
            raise ReferenceDataError(f"CoCoPUTs table contains no data rows: {source_path}")

        # Apply optional species / organism / TaxID row filter

        if species is not None:
            lower_map = {col.strip().lower(): col for col in fieldnames}
            species_col = (
                lower_map.get("species")
                or lower_map.get("organism")
                or lower_map.get("scientific_name")
                or lower_map.get("name")
                or lower_map.get("taxid")
            )
            if species_col is None:
                raise ReferenceDataError(
                    "CoCoPUTs table lacks a Species/Organism/Taxid column for filtering."
                )
            target = species.strip().lower()
            selected = [row for row in rows if (row.get(species_col) or "").strip().lower() == target]
            if not selected:
                raise ReferenceDataError(f"Species {species!r} was not found in CoCoPUTs table.")
        else:
            selected = rows

        counts: dict[str, float] = {codon: 0.0 for codon in sorted(sense)}
        for row in selected:
            for codon in sense:
                raw_val = (row.get(codon_columns[codon]) or "0").strip()
                try:
                    val = float(raw_val) if raw_val else 0.0
                except ValueError as exc:
                    raise ReferenceDataError(
                        f"Non-numeric CoCoPUTs value {raw_val!r} for codon {codon}."
                    ) from exc
                if val < 0.0:
                    raise ReferenceDataError(f"Negative CoCoPUTs count {val} for codon {codon}.")
                counts[codon] += val

        profile = ReferenceProfile(
            name=name,
            counts=counts,
            genetic_code=genetic_code,
            version=version,
            source=source,
            description=f"Imported from CoCoPUTs ({species})." if species else "Imported from CoCoPUTs.",
            metadata={"format": "cocoputs", "species": species, "rows_aggregated": len(selected)},
        )
        self.register(profile)
        return profile
