"""Integration tests for CLI execution, text report, and CSV exports."""

from __future__ import annotations

import csv
import tempfile
import unittest
from pathlib import Path

from main import main

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


class TestReportsAndCLI(unittest.TestCase):
    def test_cli_known_answer_exports_match(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            exit_code = main(
                [
                    str(DATA_DIR / "known_answer.fasta"),
                    "--motif",
                    "ATG",
                    "--out",
                    tmpdir,
                ]
            )
            self.assertEqual(exit_code, 0)

            report_path = Path(tmpdir) / "report.txt"
            summary_path = Path(tmpdir) / "summary.csv"
            motifs_path = Path(tmpdir) / "motifs.csv"

            self.assertTrue(report_path.exists())
            self.assertTrue(summary_path.exists())
            self.assertTrue(motifs_path.exists())

            report_text = report_path.read_text(encoding="utf-8")
            self.assertIn("25.00%", report_text)
            self.assertIn("100.00%", report_text)
            self.assertIn("TACGTANN", report_text)
            self.assertIn("NNATGCAT", report_text)
            self.assertIn("1-3", report_text)
            self.assertIn("4-6", report_text)
            self.assertIn("includes N in denominator", report_text)

            with summary_path.open("r", encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[0]["id"], "seq1")
            self.assertEqual(rows[0]["length"], "8")
            self.assertEqual(rows[0]["gc_percent"], "25.00")
            self.assertEqual(rows[0]["n_percent"], "25.00")
            self.assertEqual(rows[0]["forward_hits"], "1")
            self.assertEqual(rows[0]["reverse_hits"], "1")

            self.assertEqual(rows[1]["id"], "seq2")
            self.assertEqual(rows[1]["gc_percent"], "100.00")
            self.assertEqual(rows[1]["forward_hits"], "0")
            self.assertEqual(rows[1]["reverse_hits"], "0")

            with motifs_path.open("r", encoding="utf-8", newline="") as handle:
                motif_rows = list(csv.DictReader(handle))
            self.assertEqual(
                motif_rows,
                [
                    {
                        "record_number": "1",
                        "record_id": "seq1",
                        "strand": "+",
                        "start": "1",
                        "end": "3",
                    },
                    {
                        "record_number": "1",
                        "record_id": "seq1",
                        "strand": "-",
                        "start": "4",
                        "end": "6",
                    },
                ],
            )

    def test_cli_invalid_record_keeps_blank_csv_fields_and_analyzes_valid(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            exit_code = main(
                [
                    str(DATA_DIR / "edge_cases" / "invalid_symbols.fasta"),
                    "--motif",
                    "ATG",
                    "--out",
                    tmpdir,
                ]
            )
            self.assertEqual(exit_code, 0)

            with (Path(tmpdir) / "summary.csv").open("r", encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))

            self.assertEqual(len(rows), 3)
            # Record 1 valid
            self.assertEqual(rows[0]["status"], "valid")
            self.assertEqual(rows[0]["length"], "6")
            # Record 2 invalid -> blank numeric fields, not misleading zeros
            self.assertIn("invalid", rows[1]["status"])
            self.assertIn("X", rows[1]["status"])
            self.assertEqual(rows[1]["length"], "")
            self.assertEqual(rows[1]["gc_percent"], "")
            self.assertEqual(rows[1]["forward_hits"], "")
            # Record 3 valid
            self.assertEqual(rows[2]["status"], "valid")
            self.assertEqual(rows[2]["gc_percent"], "100.00")

    def test_cli_empty_file_succeeds_and_reports_no_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            exit_code = main(
                [str(DATA_DIR / "edge_cases" / "empty_file.fasta"), "--out", tmpdir]
            )
            self.assertEqual(exit_code, 0)
            report_text = (Path(tmpdir) / "report.txt").read_text(encoding="utf-8")
            self.assertIn("no FASTA records", report_text)
            self.assertIn("No valid sequences", report_text)

    def test_cli_rejects_malformed_file_and_empty_motif(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            bad_file_code = main(
                [str(DATA_DIR / "edge_cases" / "malformed_no_header.fasta"), "--out", tmpdir]
            )
            self.assertNotEqual(bad_file_code, 0)

            empty_motif_code = main(
                [str(DATA_DIR / "known_answer.fasta"), "--motif", "", "--out", tmpdir]
            )
            self.assertNotEqual(empty_motif_code, 0)


if __name__ == "__main__":
    unittest.main()
