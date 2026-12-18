# Team Activity Log

## Team Roles (6-Member Split)

| # | Team Member | Role | Main Responsibility |
| --- | --- | --- | --- |
| 1 | **Ahmed Ayman** *(Team Leader)* | Architecture, CLI & Workflow Lead | `main.py`, CLI arguments, workflow orchestration, exit codes, conventions, technical documentation |
| 2 | **Ahmed Sherif** | FASTA I/O & Validation Developer | `fasta_io.py`: multi-record/multi-line parsing, normalization, ID warnings, invalid/empty/malformed handling |
| 3 | **Ahmed Eldeeb** | Sequence Analysis Developer | `analysis.py`: nucleotide counts, `GC%`/`N%`, complement, reverse complement, length extremes & ties |
| 4 | **Marawan Gamil** | Motif Search Developer | `motifs.py`: motif validation, exact + overlapping dual-strand search, reverse coordinate mapping, palindromes |
| 5 | **Ibrahim Osman** | Reporting & Export Developer | `reports.py`: 5-section `report.txt`, `summary.csv` (blank vs zero policy), `motifs.csv`, biological limitations |
| 6 | **Omar Mamdouh** | Testing, Datasets & Verification Lead | `tests/` (23 automated `unittest` cases), `data/` (`known_answer.fasta`, `sample.fasta`, 7 edge cases), `experiments.py` verification |

---

## Term Checkpoints

- [x] **Week 2 — Proposal Approval**: Agreed on Project 1 scope, DNA alphabet (`A/C/G/T/N`), `GC%` denominator policy, 0-based internal / 1-based display coordinates, role split, and dataset plan.
- [x] **Week 4 — Design Review**: Finalized 5-module architecture (`fasta_io`, `analysis`, `motifs`, `reports`, `main`), dataclass contracts (`FastaRecord`, `SequenceStats`, `LengthExtremes`, `MotifHit`, `RecordAnalysisResult`), and edge-case test plan.
- [x] **Week 8 — Midterm Prototype**: Completed core FASTA parser, nucleotide statistics, strand operations, dual-strand motif search, and verified against `data/known_answer.fasta`.
- [x] **Week 12 — Integration Review**: Integrated full CLI workflow, text and CSV exporters, 23 automated unit/integration tests, and controlled experimental evaluation (`experiments.py`).
- [x] **Week 16 — Final Submission**: Clean-folder verification, `README.md` user guide, Technical Report (`docs/Technical_Report.pdf`), Presentation Slides (`docs/Presentation.pdf`), and individual viva preparation.

---

## Weekly Log & Meeting Decisions

### Entry 1 — Scope, Conventions & Architecture Setup
- **Decisions**:
  - Use Python 3.10+ standard library only (zero external dependencies) for full clean-folder reproducibility.
  - Accept `A, C, G, T, N` in sequences; flag any other character as `invalid` without silent deletion or repair.
  - Define `GC% = 100 * (G + C) / L` (including `N` in `L`) to prevent division-by-zero on all-`N` sequences and state this explicitly in reports.
  - Store internal motif coordinates as 0-based end-exclusive `[start, end)` and display as 1-based inclusive `start-end`.
- **Completed**:
  - Initialized repository structure and assigned module ownership across all 6 members.

### Entry 2 — Core Modules Implementation (`fasta_io.py`, `analysis.py`, `motifs.py`)
- **Decisions**:
  - Keep `raw_header` and `raw_sequence` alongside normalized `sequence` for transparent diagnostics.
  - Preserve both `+` and `-` hits for self-complementary (palindromic) motifs such as `GAATTC` and add an explicit note in `report.txt`.
  - Use `record_number` (1-based) to uniquely distinguish records even when identifiers are missing or duplicated.
- **Completed**:
  - Implemented `fasta_io.py`, `analysis.py`, and `motifs.py`.
  - Created `data/known_answer.fasta` (hand-verifiable worked example), `data/sample.fasta`, and 7 edge-case FASTA files in `data/edge_cases/`.

### Entry 3 — Reporting, CLI Integration & Automated Verification
- **Decisions**:
  - Leave numeric cells blank (`""`) rather than `0` for `empty` or `invalid` records in `summary.csv`, and leave `forward_hits`/`reverse_hits` blank when `--motif` is omitted.
  - Support `main(argv=...)` with OS exit codes (`0` success, `1` missing file, `2` malformed FASTA or invalid motif) for clean CLI integration testing.
- **Completed**:
  - Implemented `reports.py` and `main.py`.
  - Built 23 automated `unittest` cases across 4 test modules (`tests/`), including mathematical invariants and `tempfile.TemporaryDirectory()` CLI integration tests — all 23 passing.

### Entry 4 — Experimental Evaluation, Technical Report & Final Packaging
- **Decisions**:
  - Run 3 controlled experiments via `experiments.py` (fixed seed `42`): (1) `GC%`/`N%` denominator sensitivity, (2) motif search behavior (length, palindromes, overlaps, non-wildcard `N`), and (3) linear $O(L)$ runtime scaling up to 250,000 bases.
  - Prepare individual viva study guides so every team member understands both the full system and their assigned module.
- **Completed**:
  - Added `experiments.py` and exported raw experimental CSV results.
  - Generated `docs/technical_report.md`, `docs/Technical_Report.pdf`, and `docs/Presentation.pdf`.
  - Verified clean-folder execution and full test suite pass.
