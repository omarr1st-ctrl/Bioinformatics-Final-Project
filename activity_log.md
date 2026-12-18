# Team Activity Log

## Team Roles

| Role | Team Member | Main Responsibility |
| --- | --- | --- |
| 1. Sequence Data Lead | _TBD_ | Validation rules, biological interpretation, sample datasets, expected results |
| 2. FASTA Developer | _TBD_ | `fasta_io.py`: record reading, normalization, identifiers, error handling, parser tests |
| 3. Analysis Developer | _TBD_ | `analysis.py` & `motifs.py`: statistics, strand operations, motif search, coordinates |
| 4. Reporting Developer | _TBD_ | `reports.py` & `main.py`: CLI, `report.txt`, `summary.csv`, `motifs.csv`, diagnostics |
| 5. Testing & Integration Lead | _TBD_ | Shared test suite (`tests/`), integration, clean-folder verification, release packaging |

---

## Term Checkpoints

- [x] **Project Initialization**: Repository initialized with core modules (`fasta_io.py`, `analysis.py`, `motifs.py`, `reports.py`, `main.py`), sample & edge-case datasets, `unittest` suite, and `README.md`.
- [ ] **Week 2**: Submit proposal with agreed conventions, roles, dataset, and success criteria.
- [ ] **Week 4**: Complete design review and verify module interfaces & test cases.
- [ ] **Week 8**: Midterm core prototype demonstration.
- [ ] **Week 12**: Integration review, experiment plan, and hand-calculated comparisons.
- [ ] **Week 16**: Final evaluation, report/user guide, and presentation.

---

## Weekly Log

### Entry 1 — Initial Repository Setup (2026-12-18)
- **Completed**:
  - Initialized repository structure matching the Project 1 Team Implementation Guide.
  - Implemented `fasta_io.py`, `analysis.py`, `motifs.py`, `reports.py`, and `main.py` using Python standard library only.
  - Added `data/known_answer.fasta`, `data/sample.fasta`, and 7 edge-case FASTA files in `data/edge_cases/`.
  - Added 23 automated unit and integration tests under `tests/` (all passing).
  - Documented conventions, commands, and biological limitations in `README.md`.
- **Next Tasks**:
  - Assign team member names to roles above.
  - Run composition, search behavior, and optional runtime experiments for the final technical report.
