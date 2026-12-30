# Not used in the final study

Most of this is the code for running on the Quantinuum H2 emulator through AQORA or qBraid. That route was dropped in December 2026, before any H2 run: see `notes/scope_change.md`. No result in the report comes from here. It is kept for the record. Do not submit jobs with it.

| File | What it is |
|---|---|
| `run_qbraid.py`, `qbraid_check.py` | qBraid job runner and price check |
| `run_emulator.py`, `guppy_circuits.py`, `aqora.yaml` | AQORA/Nexus runner, Task A in Guppy, unconfirmed settings |
| `job_list.py`, `emulator_jobs.csv`, `aqora_jobs.csv` | Job lists, and the same jobs on local Aer |
| `tests/` | Tests with fake platforms. Skipped if the packages are missing |

## Superseded tests of the uniform d* model

Superseded by tasks 4.4 and 4.5 on 29 December 2026, when the main model became angle dependent. Never run, so there are no results. They have nothing to do with the emulator and need only the main packages. See `notes/strong_tests_preregistration.md`.

| File | Replaced by |
|---|---|
| `threshold_sweep.py`, `results/threshold_predictions.csv` | Task 4.4, `src/angle_sweep.py` |
| `strong_test.py`, `results/dstar_model_predictions_BC_strong.csv` | Task 4.5, `src/angle_test_bc.py` |
| `tests/test_superseded.py` | |

The emulator packages are not installed by `scripts/setup.sh`. To run the tests: `pip install -r legacy/requirements.txt`, then `pytest legacy`.
