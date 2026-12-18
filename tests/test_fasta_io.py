"""Unit tests for fasta_io: parsing, normalization, validation, and error handling."""

from __future__ import annotations

import unittest
from pathlib import Path

from fasta_io import FastaFormatError, parse_fasta_text, read_fasta_file

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


class TestFastaIO(unittest.TestCase):
    def test_multiline_lowercase_and_whitespace_normalization(self) -> None:
        text = ">seq1 messy formatting\n  atg\tcat\n  nn \n"
        records = parse_fasta_text(text)
        self.assertEqual(len(records), 1)
        rec = records[0]
        self.assertTrue(rec.is_valid)
        self.assertEqual(rec.record_id, "seq1")
        self.assertEqual(rec.sequence, "ATGCATNN")
        # Original input is preserved for diagnostic reporting
        self.assertIn("atg", rec.raw_sequence)

    def test_empty_file_returns_no_records(self) -> None:
        records = read_fasta_file(DATA_DIR / "edge_cases" / "empty_file.fasta")
        self.assertEqual(records, [])

    def test_empty_record_is_flagged_and_neighbors_remain_valid(self) -> None:
        records = read_fasta_file(DATA_DIR / "edge_cases" / "empty_record.fasta")
        self.assertEqual(len(records), 3)
        self.assertEqual(records[0].status, "empty")
        self.assertFalse(records[0].is_valid)
        self.assertTrue(records[1].is_valid)
        self.assertEqual(records[1].sequence, "ATGCGT")
        self.assertEqual(records[2].status, "empty")

    def test_invalid_symbols_flagged_without_silent_removal(self) -> None:
        records = parse_fasta_text(">bad_rec\nATGX\n>good_rec\nACGT\n")
        self.assertEqual(len(records), 2)
        bad, good = records
        self.assertEqual(bad.status, "invalid")
        self.assertFalse(bad.is_valid)
        self.assertEqual(bad.invalid_symbols, ["X"])
        self.assertEqual(bad.sequence, "ATGX")  # Not silently repaired
        self.assertTrue(good.is_valid)

    def test_malformed_file_sequence_before_first_header_raises(self) -> None:
        with self.assertRaises(FastaFormatError):
            read_fasta_file(DATA_DIR / "edge_cases" / "malformed_no_header.fasta")

    def test_duplicate_and_missing_identifiers_flagged(self) -> None:
        records = read_fasta_file(
            DATA_DIR / "edge_cases" / "tied_and_duplicate_ids.fasta"
        )
        self.assertEqual(len(records), 3)
        self.assertEqual(records[0].record_number, 1)
        self.assertEqual(records[0].warnings, [])

        self.assertEqual(records[1].record_number, 2)
        self.assertTrue(any("duplicate identifier" in w for w in records[1].warnings))

        self.assertEqual(records[2].record_number, 3)
        self.assertEqual(records[2].record_id, "")
        self.assertTrue(any("missing identifier" in w for w in records[2].warnings))


if __name__ == "__main__":
    unittest.main()
