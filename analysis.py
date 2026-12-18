"""Sequence statistics, strand operations, and record-length comparisons.

Conventions:
- GC percentage = 100 * (G + C) / L, where L is the full normalized sequence
  length including N bases.
- N percentage = 100 * N / L.
- Complement mapping: A <-> T, C <-> G, N -> N.
- Reverse complement: reverse(complement(sequence)).
- Full floating-point precision is preserved internally; percentages are rounded
  to two decimal places only when displayed.
- Longest and shortest records are computed across valid, non-empty records only,
  returning all ties.
"""

from __future__ import annotations

from dataclasses import dataclass

from fasta_io import FastaRecord, VALID_DNA_BASES

COMPLEMENT_MAP: dict[str, str] = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
    "N": "N",
}


@dataclass
class SequenceStats:
    """Computed biological statistics and strand operations for one valid record."""

    length: int
    counts: dict[str, int]
    gc_percent: float
    n_percent: float
    complement: str
    reverse_complement: str


@dataclass
class LengthExtremes:
    """Longest and shortest valid records, preserving all ties."""

    longest_length: int | None
    longest_records: list[FastaRecord]
    shortest_length: int | None
    shortest_records: list[FastaRecord]

    @property
    def has_valid_records(self) -> bool:
        return self.longest_length is not None and self.shortest_length is not None


def count_nucleotides(sequence: str) -> dict[str, int]:
    """Count A, C, G, T, and N separately and verify their sum equals length."""
    counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
    for base in sequence:
        if base not in VALID_DNA_BASES:
            raise ValueError(f"Unsupported base {base!r} in sequence.")
        counts[base] += 1

    total = sum(counts.values())
    if total != len(sequence):
        raise AssertionError(
            f"Internal count mismatch: sum={total} != length={len(sequence)}"
        )
    return counts


def complement_sequence(sequence: str) -> str:
    """Return the DNA complement (A<->T, C<->G, N->N)."""
    result: list[str] = []
    for base in sequence:
        if base not in COMPLEMENT_MAP:
            raise ValueError(f"Unsupported base {base!r} in sequence.")
        result.append(COMPLEMENT_MAP[base])
    return "".join(result)


def reverse_complement_sequence(sequence: str) -> str:
    """Return the reverse complement of a valid DNA sequence."""
    return complement_sequence(sequence)[::-1]


def analyze_sequence(sequence: str) -> SequenceStats:
    """Compute counts, GC%, N%, complement, and reverse complement.

    Raises:
        ValueError: If sequence is empty or contains invalid symbols.
    """
    if not sequence:
        raise ValueError("Cannot analyze an empty sequence.")

    counts = count_nucleotides(sequence)
    length = len(sequence)
    gc_percent = 100.0 * (counts["G"] + counts["C"]) / length
    n_percent = 100.0 * counts["N"] / length
    comp = complement_sequence(sequence)
    rev_comp = comp[::-1]

    return SequenceStats(
        length=length,
        counts=counts,
        gc_percent=gc_percent,
        n_percent=n_percent,
        complement=comp,
        reverse_complement=rev_comp,
    )


def analyze_record(record: FastaRecord) -> SequenceStats | None:
    """Analyze a FastaRecord, returning None for empty or invalid records."""
    if not record.is_valid:
        return None
    return analyze_sequence(record.sequence)


def find_length_extremes(records: list[FastaRecord]) -> LengthExtremes:
    """Identify all longest and shortest records among valid, non-empty records."""
    valid_records = [rec for rec in records if rec.is_valid]
    if not valid_records:
        return LengthExtremes(
            longest_length=None,
            longest_records=[],
            shortest_length=None,
            shortest_records=[],
        )

    max_len = max(len(rec.sequence) for rec in valid_records)
    min_len = min(len(rec.sequence) for rec in valid_records)

    longest = [rec for rec in valid_records if len(rec.sequence) == max_len]
    shortest = [rec for rec in valid_records if len(rec.sequence) == min_len]

    return LengthExtremes(
        longest_length=max_len,
        longest_records=longest,
        shortest_length=min_len,
        shortest_records=shortest,
    )
