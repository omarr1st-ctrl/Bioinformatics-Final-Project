"""Unit tests for analysis: statistics, strand operations, extremes, and invariants."""

from __future__ import annotations

import unittest
from pathlib import Path

from analysis import (
    analyze_record,
    analyze_sequence,
    complement_sequence,
    find_length_extremes,
    reverse_complement_sequence,
)
from fasta_io import parse_fasta_text, read_fasta_file

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


class TestAnalysis(unittest.TestCase):
    def test_known_answer_worked_example(self) -> None:
        """Reproduce every statistics value from page 4 of the implementation guide."""
        records = read_fasta_file(DATA_DIR / "known_answer.fasta")
        self.assertEqual(len(records), 2)

        stats1 = analyze_record(records[0])
        self.assertIsNotNone(stats1)
        assert stats1 is not None
        self.assertEqual(stats1.length, 8)
        self.assertEqual(stats1.counts, {"A": 2, "C": 1, "G": 1, "T": 2, "N": 2})
        self.assertAlmostEqual(stats1.gc_percent, 25.0)
        self.assertAlmostEqual(stats1.n_percent, 25.0)
        self.assertEqual(stats1.complement, "TACGTANN")
        self.assertEqual(stats1.reverse_complement, "NNATGCAT")

        stats2 = analyze_record(records[1])
        self.assertIsNotNone(stats2)
        assert stats2 is not None
        self.assertEqual(stats2.length, 6)
        self.assertEqual(stats2.counts, {"A": 0, "C": 3, "G": 3, "T": 0, "N": 0})
        self.assertAlmostEqual(stats2.gc_percent, 100.0)
        self.assertAlmostEqual(stats2.n_percent, 0.0)
        self.assertEqual(stats2.complement, "CCCGGG")
        self.assertEqual(stats2.reverse_complement, "GGGCCC")

        extremes = find_length_extremes(records)
        self.assertTrue(extremes.has_valid_records)
        self.assertEqual(extremes.longest_length, 8)
        self.assertEqual([r.record_id for r in extremes.longest_records], ["seq1"])
        self.assertEqual(extremes.shortest_length, 6)
        self.assertEqual([r.record_id for r in extremes.shortest_records], ["seq2"])

    def test_all_n_sequence(self) -> None:
        stats = analyze_sequence("NNNN")
        self.assertEqual(stats.length, 4)
        self.assertEqual(stats.counts, {"A": 0, "C": 0, "G": 0, "T": 0, "N": 4})
        self.assertAlmostEqual(stats.gc_percent, 0.0)
        self.assertAlmostEqual(stats.n_percent, 100.0)
        self.assertEqual(stats.complement, "NNNN")
        self.assertEqual(stats.reverse_complement, "NNNN")

    def test_empty_and_invalid_records_skip_analysis(self) -> None:
        records = parse_fasta_text(">empty_rec\n>bad_rec\nATGX\n")
        for rec in records:
            self.assertIsNone(analyze_record(rec))

        extremes = find_length_extremes(records)
        self.assertFalse(extremes.has_valid_records)
        self.assertEqual(extremes.longest_records, [])
        self.assertEqual(extremes.shortest_records, [])

    def test_tied_lengths_report_all_ties(self) -> None:
        records = parse_fasta_text(
            ">a\nATGC\n>b\nCGTA\n>c\nATGCATGC\n>d\nTTTTAAAA\n"
        )
        extremes = find_length_extremes(records)
        self.assertEqual(extremes.shortest_length, 4)
        self.assertEqual([r.record_id for r in extremes.shortest_records], ["a", "b"])
        self.assertEqual(extremes.longest_length, 8)
        self.assertEqual([r.record_id for r in extremes.longest_records], ["c", "d"])

    def test_invariants_across_multiple_sequences(self) -> None:
        """Counts sum to length, percentages in [0, 100], double rev-comp restores input."""
        samples = ["A", "ACGTN", "GGGGCCCC", "NNNN", "ATGCATNN", "TTAACCGGAATT"]
        for seq in samples:
            stats = analyze_sequence(seq)
            self.assertEqual(sum(stats.counts.values()), stats.length)
            self.assertGreaterEqual(stats.gc_percent, 0.0)
            self.assertLessEqual(stats.gc_percent, 100.0)
            self.assertGreaterEqual(stats.n_percent, 0.0)
            self.assertLessEqual(stats.n_percent, 100.0)
            self.assertEqual(
                complement_sequence(complement_sequence(seq)),
                seq,
            )
            self.assertEqual(
                reverse_complement_sequence(reverse_complement_sequence(seq)),
                seq,
            )


if __name__ == "__main__":
    unittest.main()
