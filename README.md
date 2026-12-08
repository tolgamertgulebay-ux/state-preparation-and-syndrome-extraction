# State preparation and syndrome extraction for quantum error correction

Programs, circuits and data for the paper

> Tolga Mert Gülebay, *State Preparation and Syndrome Extraction for Quantum Error Correction: Exact CNOT Counts for CSS States, Measurements on Superconducting Processors, and Schedules for Bivariate Bicycle Codes*, Zenodo, 2026. [doi:10.5281/zenodo.24938991](https://doi.org/10.5281/zenodo.24938991)

This repository is a browsable copy of the code archive of that Zenodo record (version 1.0, 7 December 2026). Apart from this README, `CITATION.cff`, `LICENSE`, `.gitattributes` and the PDF in [`paper/`](paper/), every file is byte-identical to the archive `Quantum Error Correction - Code and Data.zip`. The Zenodo record is the version to cite.

## What is in the paper

- **A lower bound on CNOT counts.** For circuits that prepare a CSS stabilizer state with Hadamard gates followed by CNOT gates, the paper proves a lower bound on the number of CNOTs. The bound is the exact optimum whenever min(k, n−k) ≤ 6, so for every CSS state on at most 13 qubits. A 25-qubit example shows that this threshold is sharp.
- **Golay code circuits.** Circuits for the logical zero state of the [[23,1,7]] Golay code with 43 CNOTs at depth 6 and with 45 CNOTs at depth 5. The published circuits known to the author use at least 44 two-qubit gates and have depth at least 6. The three circuit files were checked independently by the Open Quantum Problems catalogue and recorded as progress on its problem A50 ([issue #100](https://github.com/jpbruneton/open_quantum_problems/issues/100)). 43 is not claimed to be optimal.
- **Hardware and schedules.** Measurements on three IBM superconducting processors, and an equal-terms comparison of syndrome-extraction schedules for bivariate bicycle codes. All error rates for syndrome extraction are simulation results under stated noise models.

## Quick check

The Golay circuits are OpenQASM files in [`supplement/`](supplement/). With Python 3.11 or newer (standard library only, it runs in under a second):

    cd supplement
    python verify.py

This checks the three circuits and the 25-point example of Section 7.2.

## Contents

| Folder | Contents (sections of the paper) |
|---|---|
| `supplement/` | Golay circuits (OpenQASM) and `verify.py` (7.2, 9.3) |
| `rank5/`, `rank6/` | classifications of point sets of rank at most five and of rank six, with both implementations for rank six (6) |
| `stuck_sets/` | stuck sets of rank 7 and 8 and the checks of Section 8 (7, 8) |
| `exhaustive/` | all states on at most eleven qubits, Hadamard and phase gates inside the circuit (9.1, 10) |
| `helper_search/` | lower bounds for t_min, including the Golay code (9.2, 9.3) |
| `benchmark/` | generator of the 1 000 000 random codes and the optimum of the 308 558 codes with min(k, n−k) ≤ 6 (9.4) |
| `linear_maps/` | CNOT circuits for linear maps with free output order, n ≤ 6 (9.5) |
| `large_codes/` | preparation circuits for 28 larger codes and five bivariate bicycle codes, with a checker (11) |
| `hardware/` | compiled circuits and measured counts of the eight IBM jobs, with `analyse.py` (12) |
| `schedules/` | schedules, codes, failure counts, circuit distances, noise and platform models, scripts for Tables 19 and 20 (13 to 16) |

The full guide, with requirements, build commands and the commands for every program, is [`README.txt`](README.txt).

## Requirements

Python 3.11 with numpy, stim, python-igraph and python-sat for the classification programs, and a C++17 compiler (g++) for the C++ programs. The Python programs in `supplement/`, `benchmark/`, `helper_search/`, `large_codes/`, `hardware/` and `schedules/` need no packages beyond the standard library. Details are in `README.txt`.

## License and citation

The files are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), as on Zenodo. If you use them, please cite the paper above. GitHub's "Cite this repository" button uses `CITATION.cff`.

Corrections and questions are welcome as issues.
