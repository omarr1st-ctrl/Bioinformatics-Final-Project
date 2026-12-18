"""Exact DNA motif search on both forward (+) and reverse (-) strands.

Conventions:
- Valid motifs are non-empty strings containing only A, C, G, and T (normalized
  to uppercase). N in a sequence does NOT act as a wildcard.
- Overlapping matches are returned in full.
- Internal coordinates use Python-style 0-based, end-exclusive intervals [start, end).
- Displayed coordinates use 1-based, inclusive positions (start + 1 to end).
- A match starting at index j (length m) in reverse_complement(sequence) maps
  back to original sequence interval [L - j - m, L - j) with strand '-'.
- Self-complementary (palindromic) motifs keep separate '+' and '-' hits even
  when they occupy the same physical interval.
"""

from __future__ import annotations

from dataclasses import dataclass

from analysis import reverse_complement_sequence

VALID_MOTIF_BASES = frozenset({"A", "C", "G", "T"})


@dataclass(frozen=True)
class MotifHit:
    """A single exact motif occurrence mapped to original sequence coordinates."""

    strand: str  # "+" or "-"
    start: int   # 0-based inclusive
    end: int     # 0-based exclusive

    @property
    def start_1based(self) -> int:
        """1-based inclusive start coordinate for user display."""
        return self.start + 1

    @property
    def end_1based(self) -> int:
        """1-based inclusive end coordinate for user display."""
        return self.end

    @property
    def display_interval(self) -> str:
        """Format 1-based inclusive interval as 'start-end'."""
        return f"{self.start_1based}-{self.end_1based}"


def validate_motif(raw_motif: str) -> str:
    """Validate and normalize a motif string to uppercase A/C/G/T.

    Raises:
        ValueError: If the motif is empty or contains characters outside A/C/G/T.
    """
    motif = raw_motif.strip().upper()
    if not motif:
        raise ValueError("Motif must be a non-empty DNA string containing A, C, G, or T.")

    invalid = sorted({ch for ch in motif if ch not in VALID_MOTIF_BASES})
    if invalid:
        raise ValueError(
            f"Invalid motif {raw_motif!r}: unsupported symbol(s) {', '.join(invalid)}. "
            "Motif may only contain A, C, G, and T."
        )
    return motif


def is_palindromic_motif(motif: str) -> bool:
    """Return True if a validated motif equals its own reverse complement."""
    normalized = validate_motif(motif)
    return normalized == reverse_complement_sequence(normalized)


def search_motif_both_strands(sequence: str, motif: str) -> list[MotifHit]:
    """Search for all exact (including overlapping) occurrences of motif on + and - strands.

    Returns:
        List of MotifHit objects: forward (+) hits in ascending start order,
        followed by reverse (-) hits in ascending original-sequence start order.
    """
    normalized_motif = validate_motif(motif)
    seq_len = len(sequence)
    motif_len = len(normalized_motif)

    if motif_len > seq_len:
        return []

    forward_hits: list[MotifHit] = []
    for i in range(seq_len - motif_len + 1):
        if sequence[i : i + motif_len] == normalized_motif:
            forward_hits.append(MotifHit(strand="+", start=i, end=i + motif_len))

    rev_comp = reverse_complement_sequence(sequence)
    reverse_hits: list[MotifHit] = []
    for j in range(seq_len - motif_len + 1):
        if rev_comp[j : j + motif_len] == normalized_motif:
            orig_start = seq_len - j - motif_len
            orig_end = seq_len - j
            reverse_hits.append(MotifHit(strand="-", start=orig_start, end=orig_end))

    reverse_hits.sort(key=lambda hit: (hit.start, hit.end))
    return forward_hits + reverse_hits
