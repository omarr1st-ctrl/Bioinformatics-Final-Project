# FASTA Sequence Quality and Statistics Toolkit

A Python command-line toolkit that reads multi-record DNA FASTA files, validates sequence formatting, computes nucleotide composition and strand operations, searches for exact DNA motifs on both strands, and exports human-readable text and CSV reports.

Built with **Python 3.10+** and the Python standard library only (`argparse`, `csv`, `dataclasses`, `pathlib`, `unittest`).

---

## Project Structure

```text
Bioinformatics-Final-Project/
├── main.py                # Command-line interface and workflow orchestration
├── fasta_io.py            # FASTA parsing, normalization, and validation
├── analysis.py            # Nucleotide counts, GC%/N%, complement, rev-comp, extremes
├── motifs.py              # Exact motif search on both strands & coordinate mapping
├── reports.py             # Text report (report.txt) and CSV exporters
├── data/
│   ├── known_answer.fasta # Hand-verifiable 2-record worked example
│   ├── sample.fasta       # Multi-record sample FASTA dataset
│   └── edge_cases/        # Student-created edge-case FASTA files
├── tests/                 # Automated unittest suite
├── README.md              # Setup, usage, conventions, and limitations
└── activity_log.md        # Team roles, checkpoints, and contribution log
```

---

## Setup and Usage

### Requirements
- Python **3.10 or later** (no external packages required).

### Run the Toolkit
```bash
python3 main.py data/sample.fasta --motif ATG --out results
```

Run on the hand-verifiable worked example:
```bash
python3 main.py data/known_answer.fasta --motif ATG --out results
```

Run without motif search (statistics and diagnostics only):
```bash
python3 main.py data/sample.fasta --out results
```

### Run Automated Tests
```bash
python3 -m unittest discover -s tests
```

For verbose output:
```bash
python3 -m unittest discover -s tests -v
```

---

## Output Files

Running `main.py` writes the following files into the `--out` directory (default `results/`):

| File | Description |
| --- | --- |
| `report.txt` | Run settings, conventions, record diagnostics, longest/shortest valid records (with ties), per-record statistics, complement & reverse complement, motif hits, and biological limitations. |
| `summary.csv` | One row per record: `record_number, id, status, length, A, C, G, T, N, gc_percent, n_percent, forward_hits, reverse_hits`. Empty or invalid records retain their identity/status with blank numeric fields. |
| `motifs.csv` | Written when `--motif` is provided. One row per hit: `record_number, record_id, strand, start, end` (1-based inclusive coordinates on the original sequence). |

---

## Documented Conventions

1. **Valid DNA Alphabet**: `A`, `C`, `G`, `T`, and `N` (unspecified base). Other IUPAC ambiguity codes or unsupported characters are flagged as invalid without silent deletion or repair.
2. **Normalization**: Sequence letters are converted to uppercase and internal whitespace is stripped; original raw text is preserved for diagnostics.
3. **Identifiers**: The first whitespace-separated token after `>` is used as `id`. Missing or duplicate identifiers are flagged in diagnostics, and every record receives a unique 1-based `record_number`.
4. **Malformed / Empty Inputs**:
   - Non-whitespace sequence text before the first `>` header raises a clear parsing error (`FastaFormatError`).
   - An empty file is reported as containing no records.
   - Empty or invalid records are kept in diagnostics and skipped during biological calculations, while valid records in the same file are still analyzed.
5. **GC% and N% Denominator**:
   - `GC% = 100 * (G + C) / L` (includes `N` in the denominator `L`).
   - `N% = 100 * N / L`.
   - Full precision is preserved internally; percentages are rounded to 2 decimal places only for display.
6. **Strand Operations**:
   - Complement: `A <-> T`, `C <-> G`, `N -> N`.
   - Reverse complement: `reverse(complement(sequence))`.
7. **Exact Motif Search & Coordinates**:
   - Motif must be non-empty and contain only `A`, `C`, `G`, `T` (case-insensitive). `N` in a sequence does **not** act as a wildcard.
   - Overlapping matches are retained on both forward (`+`) and reverse-complement (`-`) strands.
   - Internal coordinates are **0-based, end-exclusive** `[start, end)`.
   - Displayed coordinates are **1-based, inclusive** `start-end` on the original sequence.
   - A reverse-complement match starting at index `j` of length `m` on a sequence of length `L` maps to `[L - j - m, L - j)` on the original sequence (`-` strand).
   - For self-complementary (palindromic) motifs, both `+` and `-` strand hits are retained and noted in the report.

---

## Biological Interpretation and Limitations

- **"Quality" scope**: FASTA files do not contain per-base sequencing quality scores (unlike FASTQ). Quality checks here cover format validity and basic sequence composition (`GC%`, `N%`).
- **Valid syntax ≠ biological validity**: A sequence containing only `A/C/G/T/N` can still contain assembly errors or contamination.
- **Motif hits**: An exact match indicates substring occurrence on either strand; it does not prove a gene, promoter, biological function, or restriction cleavage event.
