# Not used in the final study

This is the code for running on the Quantinuum H2 emulator through AQORA or qBraid. That route was dropped in December 2026, before any H2 run: see `notes/scope_change.md`. No result in the report comes from here. It is kept for the record. Do not submit jobs with it.

| File | What it is |
|---|---|
| `run_qbraid.py`, `qbraid_check.py` | qBraid job runner and price check |
| `run_emulator.py`, `guppy_circuits.py`, `aqora.yaml` | AQORA/Nexus runner, Task A in Guppy, unconfirmed settings |
| `job_list.py`, `emulator_jobs.csv`, `aqora_jobs.csv` | Job lists, and the same jobs on local Aer |
| `tests/` | Tests with fake platforms. Skipped if the packages are missing |

The packages are not installed by `scripts/setup.sh`. To run the tests: `pip install -r legacy/requirements.txt`, then `pytest legacy`.
