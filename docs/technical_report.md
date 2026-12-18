# Technical Report: FASTA Sequence Quality and Statistics Toolkit

**Course:** Introduction to Bioinformatics — Project 1  
**Program:** Fourth Level Scientific Computing and Artificial Intelligence (Academic Year 2026–2027)  
**Instructor:** Dr. Mohamed Issa  
**Team Members:**
1. **Ahmed Ayman** *(Team Leader — Architecture, CLI & Workflow Orchestration)*
2. **Ahmed Sherif** *(FASTA Parsing, Normalization & Input Validation)*
3. **Ahmed Eldeeb** *(Sequence Statistics, Strand Operations & Length Extremes)*
4. **Marawan Gamil** *(Exact Motif Search & Dual-Strand Coordinate Mapping)*
5. **Ibrahim Osman** *(Text Report & CSV Exporters)*
6. **Omar Mamdouh** *(Testing, Edge-Case Datasets & Verification)*

---

## 1. Executive Summary & Problem Statement

Biological sequence analysis pipelines routinely ingest multi-record FASTA files containing formatting inconsistencies (multi-line wrapping, mixed casing, embedded whitespace), ambiguous bases (`N`), missing or duplicated identifiers, empty records, or corrupted characters. Silently repairing or ignoring malformed input can distort sequence lengths, nucleotide composition metrics, and genomic motif coordinates.

This project delivers a reproducible, zero-dependency Python 3.10+ command-line toolkit (**FASTA Sequence Quality and Statistics Toolkit**) that:
1. Parses and validates multi-record DNA FASTA files without silent data modification.
2. Computes exact nucleotide counts (`A, C, G, T, N`), `GC%`, `N%`, DNA complement, reverse complement, and longest/shortest valid records (preserving all ties).
3. Performs exact, overlapping DNA motif searches on both forward (`+`) and reverse-complement (`-`) strands with documented coordinate mapping.
4. Exports structured human-readable (`report.txt`) and machine-readable (`summary.csv`, `motifs.csv`) outputs.
5. Verifies correctness through a hand-calculated known-answer dataset, 7 edge-case files, 23 automated `unittest` cases, and 3 controlled experiments.

---

## 2. System Architecture & Module Design

The toolkit follows strict separation of concerns using only the Python standard library (`argparse`, `csv`, `dataclasses`, `pathlib`, `random`, `time`, `unittest`):

| Module | Responsibility | Key Abstractions |
| --- | --- | --- |
| `main.py` | CLI parsing, fail-fast motif validation, workflow orchestration, OS exit codes (`0`, `1`, `2`) | `build_parser()`, `run_workflow()`, `main(argv)` |
| `fasta_io.py` | Multi-record FASTA parsing, normalization, ID diagnostics, validation | `FastaRecord`, `FastaFormatError`, `parse_fasta_text()` |
| `analysis.py` | Nucleotide counting with sum invariant, `GC%`/`N%`, strand ops, length extremes | `SequenceStats`, `LengthExtremes`, `analyze_sequence()` |
| `motifs.py` | Motif validation, exact overlapping dual-strand search, coordinate mapping | `MotifHit`, `validate_motif()`, `search_motif_both_strands()` |
| `reports.py` | 5-section text report, blank-vs-zero CSV summary, 1-based motif CSV | `RecordAnalysisResult`, `write_text_report()`, `write_summary_csv()` |
| `experiments.py` | Reproducible experimental evaluation (fixed seed `42`) | Composition, Motif Behavior, Runtime Scaling |

---

## 3. Documented Conventions & Algorithms

1. **DNA Alphabet & No Silent Repair:** Only `A, C, G, T, N` are valid DNA bases. Sequences are uppercased and stripped of internal whitespace while preserving `raw_header` and `raw_sequence`. Unsupported symbols (e.g., `X`, digits, other IUPAC codes) mark the record `invalid` and list offending symbols without deletion.
2. **Malformed vs. Empty Handling:** Non-whitespace text before the first `>` raises `FastaFormatError` (CLI exit code `2`). An empty file returns `0` records cleanly (exit code `0`). Empty or invalid records are retained in diagnostics and skipped in calculations while neighboring valid records are still analyzed.
3. **Composition Formulas:**
   - $\text{GC\%} = \frac{100 \times (G + C)}{L}$ (includes `N` in denominator $L$ to prevent division-by-zero on all-`N` sequences).
   - $\text{N\%} = \frac{100 \times N}{L}$.
   - Full floating-point precision is retained internally; values are rounded to 2 decimal places (`:.2f`) only during display.
4. **Strand Operations:** Complement maps `A <-> T`, `C <-> G`, `N -> N`. Reverse complement computes `complement(sequence)[::-1]` in $O(L)$ time.
5. **Dual-Strand Motif Coordinates:**
   - Motifs must be non-empty `A/C/G/T` strings; `N` is **not** a wildcard.
   - Internal intervals are 0-based end-exclusive `[start, end)`; displayed intervals are 1-based inclusive `start-end`.
   - A reverse-complement match of length $m$ at index $j$ in a sequence of length $L$ maps back to original sequence coordinates $[L - j - m,\; L - j)$ on strand `-`, sorted ascending by `orig_start`.
   - Self-complementary (palindromic) motifs (e.g., `GAATTC`) retain both `+` and `-` hits and trigger an explanatory notice in `report.txt`.

---

## 4. Known-Answer Verification (`data/known_answer.fasta`)

Manual hand calculations were cross-checked against program outputs and automated assertions:

| Record | Sequence | $L$ | Counts (`A,C,G,T,N`) | `GC%` | `N%` | Complement | Rev-Comp | `ATG` Hits (1-based) |
| --- | --- | ---: | --- | ---: | ---: | --- | --- | --- |
| `seq1` | `ATGCATNN` | 8 | `2, 1, 1, 2, 2` | `25.00%` | `25.00%` | `TACGTANN` | `NNATGCAT` | `+` `1-3`, `-` `4-6` |
| `seq2` | `GGGCCC` | 6 | `0, 3, 3, 0, 0` | `100.00%` | `0.00%` | `CCCGGG` | `GGGCCC` | None (0) |

All 23 automated tests (`python3 -m unittest discover -s tests -v`) pass in `0.006s`, verifying mathematical invariants (`sum(counts) == L`, `rev_comp(rev_comp(seq)) == seq`, every hit slice spells the motif or its reverse complement) and isolated CLI outputs via `tempfile.TemporaryDirectory()`.

---

## 5. Experimental Evaluation (`experiments.py`)

All experiments were executed reproducibly via `python3 experiments.py --out results/experiments` (seed `42`, raw CSVs saved in `results/experiments/`).

### Experiment 1: Composition & `N`-Base Denominator Sensitivity
Comparing our documented `GC%` convention (denominator $L$ including `N`) against excluding `N` (`A+C+G+T` denominator):

| Dataset | Record | $L$ | `N` Count | `N%` | `GC%` (incl. `N`) | `GC%` (excl. `N`) | Difference |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `known_answer.fasta` | `seq1` | 8 | 2 | 25.00% | 25.00% | 33.33% | +8.33% |
| `known_answer.fasta` | `seq2` | 6 | 0 | 0.00% | 100.00% | 100.00% | 0.00% |
| `sample.fasta` | `gene_alpha` | 92 | 0 | 0.00% | 59.78% | 59.78% | 0.00% |
| `sample.fasta` | `gene_beta` | 24 | 3 | 12.50% | 37.50% | 42.86% | +5.36% |
| `sample.fasta` | `gene_gamma` | 16 | 0 | 0.00% | 25.00% | 25.00% | 0.00% |
| `sample.fasta` | `gene_delta` | 10 | 2 | 20.00% | 40.00% | 50.00% | +10.00% |
| `sample.fasta` | `gene_epsilon` | 11 | 0 | 0.00% | 45.45% | 45.45% | 0.00% |
| `all_n.fasta` | `all_unknown_bases` | 4 | 4 | 100.00% | 0.00% | Undefined (0 ACGT) | N/A |

**Conclusion:** Including `N` in $L$ guarantees total mathematical safety (no division-by-zero on `NNNN`) while keeping `GC%` lower whenever ambiguous bases are present (up to a 10.00% gap on `gene_delta`). Documenting the denominator explicitly in `report.txt` prevents misinterpretation.

### Experiment 2: Motif Search Behavior on `data/sample.fasta`

| Motif | Length ($m$) | Palindrome? | Records Matched | Forward (`+`) | Reverse (`-`) | Total Hits |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| `AA` | 2 | No | 5/5 | 11 | 9 | 20 |
| `ATG` | 3 | No | 3/5 | 5 | 2 | 7 |
| `GATC` | 4 | Yes | 1/5 | 1 | 1 | 2 |
| `GAATTC` | 6 | Yes | 1/5 | 2 | 2 | 4 |
| `ATGGTG` | 6 | No | 1/5 | 1 | 0 | 1 |

**Conclusion:** Hit frequency decreases sharply as motif length $m$ increases (20 hits for $m=2$ down to 1 hit for non-palindromic $m=6$). Overlapping detection captures all consecutive `AA` pairs inside `AAAA`. Palindromic motifs (`GATC`, `GAATTC`) yield symmetric `+` and `-` hit counts (`1/1` and `2/2`).

### Experiment 3: Runtime Scaling Benchmark (Seed `42`, Motif `GAATTC`, 3-Run Average)

| Sequence Length ($L$) | Parse (ms) | Analysis (ms) | Motif Search (ms) | Total (ms) | Hits Found |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,000 | 0.04 | 0.13 | 0.21 | **0.38** | 0 |
| 10,000 | 0.35 | 1.31 | 2.10 | **3.76** | 10 |
| 50,000 | 1.77 | 6.59 | 10.51 | **18.87** | 12 |
| 100,000 | 3.52 | 13.06 | 20.77 | **37.35** | 56 |
| 250,000 | 8.85 | 33.08 | 51.95 | **93.88** | 94 |

**Conclusion:** Total runtime scales linearly with sequence length ($0.38\text{ ms} \to 3.76\text{ ms} \to 37.35\text{ ms} \to 93.88\text{ ms}$, consistently $\approx 0.375\text{ ms}$ per 1,000 bases), confirming $O(L)$ behavior for fixed motif length $m$. Dual-strand motif search accounts for ~55% of total runtime, analysis ~35%, and parsing ~10%.

---

## 6. Biological Interpretation, Failure Analysis & Limitations

- **FASTA vs. FASTQ Quality Scope:** FASTA files contain no per-base sequencing quality scores (Phred scores). "Quality" in this toolkit strictly measures structural format validity and basic composition (`GC%`, `N%`).
- **Syntactic Validity $\neq$ Biological Validity:** A sequence containing only `A/C/G/T/N` can still suffer from assembly errors, vector contamination, or frame shifts.
- **Exact Motif Matches $\neq$ Confirmed Function:** Finding `ATG` or `GAATTC` confirms substring occurrence on either strand; it does not by itself prove an active start codon, promoter, or enzymatic cleavage event.
- **Failure Cases Handled Explicitly:**
  1. Malformed files with sequence text before the first `>` halt with `FastaFormatError` (exit code `2`).
  2. Invalid symbols (e.g., `X`, IUPAC `R/Y/W`) flag the record without silent repair and leave numeric CSV cells blank (`""`) rather than misleading zeros.
  3. Empty files and all-`N` sequences complete cleanly without division-by-zero errors.
- **Future Extensions:** Supporting streaming I/O for multi-gigabyte genomes, KMP/Boyer-Moore motif search for long patterns, and optional IUPAC ambiguity matching.
