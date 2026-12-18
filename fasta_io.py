"""FASTA file parsing, sequence normalization, and input validation.

Input policy implemented:
- Valid DNA symbols: A, C, G, T, and N (unspecified base).
- Normalization: convert sequence characters to uppercase and strip all
  whitespace while preserving original raw header/sequence text for diagnostics.
- Identifiers: first whitespace-separated token after '>'. Missing or duplicate
  identifiers are flagged as warnings; an internal 1-based record_number keeps
  every record distinct.
- Invalid or empty records: retained with diagnostic metadata and offending
  symbols; never silently repaired.
- Malformed file: non-empty sequence text appearing before the first '>' header
  raises FastaFormatError. An empty (or whitespace-only) file yields an empty
  record list.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

VALID_DNA_BASES = frozenset({"A", "C", "G", "T", "N"})


class FastaFormatError(ValueError):
    """Raised when a FASTA file violates structural formatting rules."""


@dataclass
class FastaRecord:
    """Represents a single parsed FASTA record with validation diagnostics."""

    record_number: int
    record_id: str
    raw_header: str
    raw_sequence: str
    sequence: str
    status: str  # "valid", "empty", or "invalid"
    invalid_symbols: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def is_valid(self) -> bool:
        """Return True if the record is non-empty and contains only valid DNA bases."""
        return self.status == "valid"

    @property
    def display_id(self) -> str:
        """Return a readable identifier, falling back to record number if missing."""
        return self.record_id if self.record_id else f"<missing_id#{self.record_number}>"

    @property
    def status_summary(self) -> str:
        """Return an explanatory status string suitable for CSV and text reports."""
        if self.status == "empty":
            base = "empty"
        elif self.status == "invalid":
            symbols = ", ".join(self.invalid_symbols)
            base = f"invalid (unsupported symbols: {symbols})"
        else:
            base = "valid"

        if self.warnings:
            return f"{base}; {'; '.join(self.warnings)}"
        return base


def normalize_sequence(raw_sequence: str) -> str:
    """Uppercase sequence text and remove all whitespace without dropping symbols."""
    return "".join(raw_sequence.split()).upper()


def parse_fasta_text(text: str) -> list[FastaRecord]:
    """Parse FASTA content from a string into validated FastaRecord objects.

    Raises:
        FastaFormatError: If non-whitespace text appears before the first '>' header.
    """
    raw_entries: list[tuple[str, list[str]]] = []
    current_header: str | None = None
    current_lines: list[str] = []

    for line_num, raw_line in enumerate(text.splitlines(), start=1):
        stripped = raw_line.strip()
        if not stripped:
            continue

        if raw_line.lstrip().startswith(">"):
            if current_header is not None:
                raw_entries.append((current_header, current_lines))
            current_header = raw_line.lstrip()[1:].rstrip("\r\n")
            current_lines = []
        else:
            if current_header is None:
                raise FastaFormatError(
                    f"Malformed FASTA file: sequence text found on line {line_num} "
                    f"before the first '>' header ({stripped!r})."
                )
            current_lines.append(raw_line)

    if current_header is not None:
        raw_entries.append((current_header, current_lines))

    records: list[FastaRecord] = []
    seen_ids: dict[str, int] = {}

    for index, (raw_header, seq_lines) in enumerate(raw_entries, start=1):
        tokens = raw_header.strip().split()
        record_id = tokens[0] if tokens else ""
        warnings: list[str] = []

        if not record_id:
            warnings.append("missing identifier")
        elif record_id in seen_ids:
            warnings.append(
                f"duplicate identifier (first seen in record #{seen_ids[record_id]})"
            )
        else:
            seen_ids[record_id] = index

        raw_sequence = "\n".join(seq_lines)
        normalized = normalize_sequence(raw_sequence)

        invalid_symbols: list[str] = []
        if not normalized:
            status = "empty"
        else:
            bad = sorted({ch for ch in normalized if ch not in VALID_DNA_BASES})
            if bad:
                status = "invalid"
                invalid_symbols = bad
            else:
                status = "valid"

        records.append(
            FastaRecord(
                record_number=index,
                record_id=record_id,
                raw_header=raw_header,
                raw_sequence=raw_sequence,
                sequence=normalized,
                status=status,
                invalid_symbols=invalid_symbols,
                warnings=warnings,
            )
        )

    return records


def read_fasta_file(path: str | Path) -> list[FastaRecord]:
    """Read and parse a FASTA file from disk.

    Raises:
        FileNotFoundError: If the file does not exist.
        FastaFormatError: If sequence text precedes the first '>' header.
    """
    file_path = Path(path)
    content = file_path.read_text(encoding="utf-8")
    return parse_fasta_text(content)
