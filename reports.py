"""Text report and CSV exporters for the FASTA Sequence Quality and Statistics Toolkit."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

from analysis import LengthExtremes, SequenceStats
from fasta_io import FastaRecord
from motifs import MotifHit, is_palindromic_motif

SUMMARY_CSV_HEADERS = [
    "record_number",
    "id",
    "status",
    "length",
    "A",
    "C",
    "G",
    "T",
    "N",
    "gc_percent",
    "n_percent",
    "forward_hits",
    "reverse_hits",
]

MOTIFS_CSV_HEADERS = [
    "record_number",
    "record_id",
    "strand",
    "start",
    "end",
]


@dataclass
class RecordAnalysisResult:
    """Bundled parsing, statistics, and motif-search outputs for a single record."""

    record: FastaRecord
    stats: SequenceStats | None
    motif_hits: list[MotifHit] | None  # None when record is invalid or no motif given


def format_text_report(
    input_path: str | Path,
    results: list[RecordAnalysisResult],
    extremes: LengthExtremes,
    motif: str | None = None,
) -> str:
    """Build a human-readable multi-section text report."""
    lines: list[str] = []
    lines.append("=" * 72)
    lines.append("FASTA SEQUENCE QUALITY AND STATISTICS REPORT")
    lines.append("=" * 72)
    lines.append("")

    # 1. Run settings & conventions
    lines.append("1. RUN SETTINGS AND CONVENTIONS")
    lines.append("-" * 72)
    lines.append(f"Input file         : {input_path}")
    lines.append(f"Motif searched     : {motif if motif is not None else 'None (skipped)'}")
    if motif is not None and is_palindromic_motif(motif):
        lines.append(
            "Motif note         : Self-complementary (palindromic) motif; the same "
            "physical interval can appear on both '+' and '-' strands."
        )
    lines.append("Valid DNA alphabet : A, C, G, T, N (other IUPAC codes are flagged invalid)")
    lines.append(
        "GC% convention     : GC% = 100 * (G + C) / L, where L includes N bases "
        "(displayed rounded to 2 decimal places)"
    )
    lines.append("N% convention      : N%  = 100 * N / L (displayed rounded to 2 decimal places)")
    lines.append(
        "Coordinate system  : Internal 0-based end-exclusive [start, end); "
        "displayed as 1-based inclusive start-end on the original forward sequence."
    )
    lines.append("")

    # 2. Summary & Record Diagnostics
    lines.append("2. INPUT SUMMARY AND DIAGNOSTICS")
    lines.append("-" * 72)
    total_records = len(results)
    valid_count = sum(1 for item in results if item.record.is_valid)
    empty_count = sum(1 for item in results if item.record.status == "empty")
    invalid_count = sum(1 for item in results if item.record.status == "invalid")

    if total_records == 0:
        lines.append("Input file contains no FASTA records (empty file).")
    else:
        lines.append(
            f"Total records: {total_records} | Valid: {valid_count} | "
            f"Empty: {empty_count} | Invalid: {invalid_count}"
        )
        diagnostic_entries = [
            item.record
            for item in results
            if not item.record.is_valid or item.record.warnings
        ]
        if diagnostic_entries:
            lines.append("Diagnostic notices:")
            for rec in diagnostic_entries:
                lines.append(
                    f"  - Record #{rec.record_number} ({rec.display_id}): {rec.status_summary}"
                )
        else:
            lines.append("Diagnostic notices: None (all records are well-formed and valid).")
    lines.append("")

    # 3. Longest / Shortest Records
    lines.append("3. LONGEST AND SHORTEST VALID RECORDS")
    lines.append("-" * 72)
    if not extremes.has_valid_records:
        lines.append("No valid sequences available for length comparison.")
    else:
        longest_desc = ", ".join(
            f"#{rec.record_number} {rec.display_id}" for rec in extremes.longest_records
        )
        shortest_desc = ", ".join(
            f"#{rec.record_number} {rec.display_id}" for rec in extremes.shortest_records
        )
        lines.append(f"Longest  ({extremes.longest_length} bases): {longest_desc}")
        lines.append(f"Shortest ({extremes.shortest_length} bases): {shortest_desc}")
    lines.append("")

    # 4. Per-record analysis
    lines.append("4. PER-RECORD STATISTICS, STRAND OPERATIONS, AND MOTIF HITS")
    lines.append("-" * 72)
    if total_records == 0:
        lines.append("No records to display.")
    else:
        for item in results:
            rec = item.record
            lines.append(f"Record #{rec.record_number}: {rec.display_id}")
            lines.append(f"  Header             : >{rec.raw_header}")
            lines.append(f"  Status             : {rec.status_summary}")

            if item.stats is None:
                lines.append("  Analysis           : Skipped (empty or invalid record)")
                lines.append("")
                continue

            st = item.stats
            lines.append(f"  Length (L)         : {st.length}")
            lines.append(
                f"  Counts (A/C/G/T/N) : "
                f"A={st.counts['A']}, C={st.counts['C']}, G={st.counts['G']}, "
                f"T={st.counts['T']}, N={st.counts['N']}"
            )
            lines.append(f"  GC percentage      : {st.gc_percent:.2f}% (includes N in denominator)")
            lines.append(f"  N percentage       : {st.n_percent:.2f}%")
            lines.append(f"  Complement         : {st.complement}")
            lines.append(f"  Reverse complement : {st.reverse_complement}")

            if motif is not None and item.motif_hits is not None:
                fwd = [h for h in item.motif_hits if h.strand == "+"]
                rev = [h for h in item.motif_hits if h.strand == "-"]
                lines.append(
                    f"  Motif '{motif}' hits : {len(item.motif_hits)} total "
                    f"(forward '+': {len(fwd)}, reverse '-': {len(rev)})"
                )
                if item.motif_hits:
                    for hit in item.motif_hits:
                        lines.append(
                            f"    - Strand {hit.strand} | 1-based inclusive: "
                            f"{hit.display_interval} | 0-based internal: [{hit.start}, {hit.end})"
                        )
                else:
                    lines.append("    - No match on either strand.")
            lines.append("")

    # 5. Biological interpretation & limitations
    lines.append("5. BIOLOGICAL INTERPRETATION AND LIMITATIONS")
    lines.append("-" * 72)
    lines.append(
        "- 'Quality' in this toolkit refers to input format validity and simple "
        "composition metrics (GC%, N%). FASTA files do not store per-base sequencing "
        "quality scores (unlike FASTQ), so sequencing accuracy cannot be measured."
    )
    lines.append(
        "- A sequence with only valid DNA letters can still be biologically incorrect "
        "or contaminated."
    )
    lines.append(
        "- An exact motif match shows that a substring occurs on the forward or "
        "reverse-complement strand; it does not by itself prove a gene, regulatory "
        "function, or restriction cutting event."
    )
    lines.append(
        "- Only A, C, G, T, and N are accepted; other IUPAC ambiguity codes are "
        "flagged as invalid, and N does not act as a wildcard during motif search."
    )
    lines.append("")

    return "\n".join(lines)


def write_text_report(
    output_path: str | Path,
    input_path: str | Path,
    results: list[RecordAnalysisResult],
    extremes: LengthExtremes,
    motif: str | None = None,
) -> Path:
    """Write report.txt to disk and return its path."""
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    report_text = format_text_report(
        input_path=input_path,
        results=results,
        extremes=extremes,
        motif=motif,
    )
    path.write_text(report_text, encoding="utf-8")
    return path


def write_summary_csv(
    output_path: str | Path,
    results: list[RecordAnalysisResult],
    motif: str | None = None,
) -> Path:
    """Write summary.csv with blank numeric fields for empty/invalid records."""
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SUMMARY_CSV_HEADERS)
        writer.writeheader()

        for item in results:
            rec = item.record
            if item.stats is None:
                row = {
                    "record_number": rec.record_number,
                    "id": rec.record_id,
                    "status": rec.status_summary,
                    "length": "",
                    "A": "",
                    "C": "",
                    "G": "",
                    "T": "",
                    "N": "",
                    "gc_percent": "",
                    "n_percent": "",
                    "forward_hits": "",
                    "reverse_hits": "",
                }
            else:
                st = item.stats
                if motif is not None and item.motif_hits is not None:
                    fwd_count: int | str = sum(1 for h in item.motif_hits if h.strand == "+")
                    rev_count: int | str = sum(1 for h in item.motif_hits if h.strand == "-")
                else:
                    fwd_count = ""
                    rev_count = ""

                row = {
                    "record_number": rec.record_number,
                    "id": rec.record_id,
                    "status": rec.status_summary,
                    "length": st.length,
                    "A": st.counts["A"],
                    "C": st.counts["C"],
                    "G": st.counts["G"],
                    "T": st.counts["T"],
                    "N": st.counts["N"],
                    "gc_percent": f"{st.gc_percent:.2f}",
                    "n_percent": f"{st.n_percent:.2f}",
                    "forward_hits": fwd_count,
                    "reverse_hits": rev_count,
                }
            writer.writerow(row)

    return path


def write_motifs_csv(
    output_path: str | Path,
    results: list[RecordAnalysisResult],
) -> Path:
    """Write motifs.csv with one row per hit using 1-based inclusive coordinates."""
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MOTIFS_CSV_HEADERS)
        writer.writeheader()

        for item in results:
            if not item.motif_hits:
                continue
            rec = item.record
            for hit in item.motif_hits:
                writer.writerow(
                    {
                        "record_number": rec.record_number,
                        "record_id": rec.record_id,
                        "strand": hit.strand,
                        "start": hit.start_1based,
                        "end": hit.end_1based,
                    }
                )

    return path
