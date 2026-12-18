"""Unit tests for motifs: exact search, overlaps, reverse-strand mapping, validation."""

from __future__ import annotations

import unittest

from analysis import reverse_complement_sequence
from motifs import (
    MotifHit,
    is_palindromic_motif,
    search_motif_both_strands,
    validate_motif,
)


class TestMotifs(unittest.TestCase):
    def test_known_answer_motif_atg(self) -> None:
        """Reproduce page 4 motif search intervals for seq1 and seq2."""
        hits1 = search_motif_both_strands("ATGCATNN", "ATG")
        self.assertEqual(
            hits1,
            [
                MotifHit(strand="+", start=0, end=3),
                MotifHit(strand="-", start=3, end=6),
            ],
        )
        self.assertEqual(hits1[0].display_interval, "1-3")
        self.assertEqual(hits1[1].display_interval, "4-6")

        hits2 = search_motif_both_strands("GGGCCC", "ATG")
        self.assertEqual(hits2, [])

    def test_overlapping_hits(self) -> None:
        hits = search_motif_both_strands("AAAA", "AA")
        fwd = [h for h in hits if h.strand == "+"]
        self.assertEqual([(h.start, h.end) for h in fwd], [(0, 2), (1, 3), (2, 4)])
        self.assertEqual([h.display_interval for h in fwd], ["1-2", "2-3", "3-4"])

    def test_reverse_only_match(self) -> None:
        hits = search_motif_both_strands("CAT", "ATG")
        self.assertEqual(hits, [MotifHit(strand="-", start=0, end=3)])
        self.assertEqual(hits[0].display_interval, "1-3")

    def test_absent_and_too_long_motif(self) -> None:
        self.assertEqual(search_motif_both_strands("ACGT", "GGGG"), [])
        self.assertEqual(search_motif_both_strands("ATG", "ATGCC"), [])

    def test_empty_and_invalid_motif_validation(self) -> None:
        with self.assertRaises(ValueError):
            validate_motif("")
        with self.assertRaises(ValueError):
            validate_motif("   ")
        with self.assertRaises(ValueError):
            validate_motif("ATN")
        with self.assertRaises(ValueError):
            validate_motif("ATGX")
        self.assertEqual(validate_motif(" atg "), "ATG")

    def test_n_in_sequence_is_not_wildcard(self) -> None:
        self.assertEqual(search_motif_both_strands("ANG", "ATG"), [])

    def test_palindromic_motif_keeps_both_strands(self) -> None:
        self.assertTrue(is_palindromic_motif("GAATTC"))
        self.assertFalse(is_palindromic_motif("ATG"))
        hits = search_motif_both_strands("GAATTC", "GAATTC")
        self.assertEqual(
            hits,
            [
                MotifHit(strand="+", start=0, end=6),
                MotifHit(strand="-", start=0, end=6),
            ],
        )

    def test_hit_intervals_stay_in_bounds_and_spell_motif(self) -> None:
        seq = "ATGCATNNATGGAATTCAT"
        motif = "ATG"
        hits = search_motif_both_strands(seq, motif)
        for hit in hits:
            self.assertGreaterEqual(hit.start, 0)
            self.assertLessEqual(hit.end, len(seq))
            subseq = seq[hit.start : hit.end]
            if hit.strand == "+":
                self.assertEqual(subseq, motif)
            else:
                self.assertEqual(reverse_complement_sequence(subseq), motif)


if __name__ == "__main__":
    unittest.main()
