"""Command-line interface and workflow orchestration for the FASTA Toolkit.

Usage:
    python main.py data/sample.fasta --motif ATG --out results
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from analysis import analyze_record, find_length_extremes
from fasta_io import FastaFormatError, read_fasta_file
from motifs import search_motif_both_strands, validate_motif
from reports import (
    RecordAnalysisResult,
    write_motifs_csv,
    write_summary_csv,
    write_text_report,
)


def build_parser() -> argparse.ArgumentParser:
    """Create the command-line argument parser."""
    parser = argparse.ArgumentParser(
        prog="main.py",
        description=(
            "FASTA Sequence Quality and Statistics Toolkit: validate DNA FASTA "
            "records, compute composition statistics and strand operations, search "
            "for exact motifs on both strands, and export text/CSV reports."
        ),
    )
    parser.add_argument(
        "fasta_file",
        help="Path to the input FASTA file.",
    )
    parser.add_argument(
        "--motif",
        default=None,
        help=(
            "Optional exact DNA motif (A/C/G/T only, case-insensitive) to search "
            "on both forward (+) and reverse (-) strands."
        ),
    )
    parser.add_argument(
        "--out",
        default="results",
        help="Output directory for report.txt, summary.csv, and motifs.csv (default: results).",
    )
    return parser


def run_workflow(
    fasta_path: str | Path,
    out_dir: str | Path,
    motif: str | None = None,
) -> dict[str, Path]:
    """Execute parsing, validation, analysis, motif search, and report export.

    Returns:
        Dictionary mapping output names ('report', 'summary', and optionally 'motifs')
        to their written Path objects.
    """
    normalized_motif: str | None = None
    if motif is not None:
        normalized_motif = validate_motif(motif)

    records = read_fasta_file(fasta_path)
    extremes = find_length_extremes(records)

    results: list[RecordAnalysisResult] = []
    for record in records:
        stats = analyze_record(record)
        hits = None
        if stats is not None and normalized_motif is not None:
            hits = search_motif_both_strands(record.sequence, normalized_motif)
        results.append(
            RecordAnalysisResult(
                record=record,
                stats=stats,
                motif_hits=hits,
            )
        )

    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    outputs: dict[str, Path] = {
        "report": write_text_report(
            out_path / "report.txt",
            input_path=fasta_path,
            results=results,
            extremes=extremes,
            motif=normalized_motif,
        ),
        "summary": write_summary_csv(
            out_path / "summary.csv",
            results=results,
            motif=normalized_motif,
        ),
    }

    if normalized_motif is not None:
        outputs["motifs"] = write_motifs_csv(
            out_path / "motifs.csv",
            results=results,
        )

    return outputs


def main(argv: list[str] | None = None) -> int:
    """CLI entry point returning an OS exit status code."""
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        outputs = run_workflow(
            fasta_path=args.fasta_file,
            out_dir=args.out,
            motif=args.motif,
        )
    except FileNotFoundError:
        print(f"Error: Input file not found: {args.fasta_file}", file=sys.stderr)
        return 1
    except (FastaFormatError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    print("Analysis complete. Generated files:")
    for label, path in outputs.items():
        print(f"  - {label}: {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
