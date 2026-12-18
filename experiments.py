"""Controlled experimental evaluation for the FASTA Sequence Quality and Statistics Toolkit.

Runs three reproducible experiments using the Python standard library only:
1. Composition & N-Base Denominator Sensitivity (GC% including N vs excluding N).
2. Motif Search Behavior (motif length, palindromes, overlaps, and N non-wildcard).
3. Runtime Scaling Benchmark (deterministic synthetic DNA from 1k to 250k bases).

Usage:
    python3 experiments.py --out results/experiments
"""

from __future__ import annotations

import argparse
import csv
import random
import time
from pathlib import Path

from analysis import analyze_record, analyze_sequence
from fasta_io import parse_fasta_text, read_fasta_file
from motifs import is_palindromic_motif, search_motif_both_strands

DATA_DIR = Path(__file__).resolve().parent / "data"


def run_composition_experiment(out_dir: Path) -> list[dict[str, object]]:
    """Experiment 1: Compare GC% including N in denominator vs excluding N."""
    dataset_files = [
        ("known_answer.fasta", DATA_DIR / "known_answer.fasta"),
        ("sample.fasta", DATA_DIR / "sample.fasta"),
        ("all_n.fasta", DATA_DIR / "edge_cases" / "all_n.fasta"),
    ]
    rows: list[dict[str, object]] = []
    for dataset_name, path in dataset_files:
        for rec in read_fasta_file(path):
            stats = analyze_record(rec)
            if stats is None:
                continue
            acgt_count = (
                stats.counts["A"]
                + stats.counts["C"]
                + stats.counts["G"]
                + stats.counts["T"]
            )
            gc_excl_n: str
            diff_str: str
            if acgt_count == 0:
                gc_excl_n = "undefined (0 ACGT)"
                diff_str = "N/A"
            else:
                val = 100.0 * (stats.counts["G"] + stats.counts["C"]) / acgt_count
                gc_excl_n = f"{val:.2f}"
                diff_str = f"{val - stats.gc_percent:.2f}"

            rows.append(
                {
                    "dataset": dataset_name,
                    "record_id": rec.display_id,
                    "length": stats.length,
                    "N_count": stats.counts["N"],
                    "n_percent": f"{stats.n_percent:.2f}",
                    "gc_incl_n": f"{stats.gc_percent:.2f}",
                    "gc_excl_n": gc_excl_n,
                    "gc_diff": diff_str,
                }
            )

    csv_path = out_dir / "exp1_composition.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def run_motif_behavior_experiment(out_dir: Path) -> list[dict[str, object]]:
    """Experiment 2: Compare motif hits across lengths, palindromes, overlaps, and N."""
    sample_records = [r for r in read_fasta_file(DATA_DIR / "sample.fasta") if r.is_valid]
    test_motifs = ["AA", "ATG", "GATC", "GAATTC", "ATGGTG"]
    rows: list[dict[str, object]] = []

    for motif in test_motifs:
        fwd_total = 0
        rev_total = 0
        records_with_hits = 0
        for rec in sample_records:
            hits = search_motif_both_strands(rec.sequence, motif)
            fwd = sum(1 for h in hits if h.strand == "+")
            rev = sum(1 for h in hits if h.strand == "-")
            fwd_total += fwd
            rev_total += rev
            if hits:
                records_with_hits += 1

        rows.append(
            {
                "motif": motif,
                "motif_length": len(motif),
                "is_palindrome": "Yes" if is_palindromic_motif(motif) else "No",
                "records_matched": f"{records_with_hits}/{len(sample_records)}",
                "forward_hits": fwd_total,
                "reverse_hits": rev_total,
                "total_hits": fwd_total + rev_total,
            }
        )

    csv_path = out_dir / "exp2_motif_behavior.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def run_runtime_scaling_experiment(
    out_dir: Path,
    seed: int = 42,
    repeats: int = 3,
) -> list[dict[str, object]]:
    """Experiment 3: Measure parse + analysis + dual-strand motif search runtime vs length."""
    rng = random.Random(seed)
    alphabet = ("A", "C", "G", "T", "N")
    weights = (24, 24, 24, 24, 4)  # 4% N bases
    sizes = [1_000, 10_000, 50_000, 100_000, 250_000]
    motif = "GAATTC"
    rows: list[dict[str, object]] = []

    for length in sizes:
        seq = "".join(rng.choices(alphabet, weights=weights, k=length))
        fasta_text = f">synthetic_{length}\n{seq}\n"

        parse_times: list[float] = []
        analysis_times: list[float] = []
        motif_times: list[float] = []
        hit_count = 0

        for _ in range(repeats):
            t0 = time.perf_counter()
            records = parse_fasta_text(fasta_text)
            t1 = time.perf_counter()
            _ = analyze_sequence(records[0].sequence)
            t2 = time.perf_counter()
            hits = search_motif_both_strands(records[0].sequence, motif)
            t3 = time.perf_counter()

            parse_times.append((t1 - t0) * 1000.0)
            analysis_times.append((t2 - t1) * 1000.0)
            motif_times.append((t3 - t2) * 1000.0)
            hit_count = len(hits)

        avg_parse = sum(parse_times) / repeats
        avg_analysis = sum(analysis_times) / repeats
        avg_motif = sum(motif_times) / repeats
        total_ms = avg_parse + avg_analysis + avg_motif

        rows.append(
            {
                "sequence_length": length,
                "parse_ms": f"{avg_parse:.2f}",
                "analysis_ms": f"{avg_analysis:.2f}",
                "motif_search_ms": f"{avg_motif:.2f}",
                "total_ms": f"{total_ms:.2f}",
                "hits_found": hit_count,
            }
        )

    csv_path = out_dir / "exp3_runtime_scaling.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run controlled evaluation experiments for the FASTA Toolkit."
    )
    parser.add_argument(
        "--out",
        default="results/experiments",
        help="Output directory for raw experiment CSVs (default: results/experiments).",
    )
    args = parser.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    exp1 = run_composition_experiment(out_dir)
    exp2 = run_motif_behavior_experiment(out_dir)
    exp3 = run_runtime_scaling_experiment(out_dir)

    print("=== Experiment 1: Composition & N-Base Denominator Sensitivity ===")
    for row in exp1:
        print(row)

    print("\n=== Experiment 2: Motif Search Behavior on sample.fasta ===")
    for row in exp2:
        print(row)

    print("\n=== Experiment 3: Runtime Scaling (seed=42, motif=GAATTC, 3-run avg) ===")
    for row in exp3:
        print(row)

    print(f"\nRaw experiment CSVs saved to: {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
