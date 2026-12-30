# aqft-trapped-ion

Exact versus approximate quantum Fourier transform (QFT and AQFT) under trapped-ion noise. The goal is to find the best approximation degree d* for each register size n and noise level, explain it with a simple model, and compare it with two published rules of thumb.

**All results are H2-like local simulation.** They come from Qiskit, Qiskit Aer and our own fast sampler, with error rates like those published for the Quantinuum H2. Nothing was run on the H2 emulator or on hardware. The proposal in [docs/](docs/) still describes an emulator campaign, which was dropped: see [notes/scope_change.md](notes/scope_change.md).

## Main results

- **Model:** raising d removes truncation error but adds noisy gates. With a two-qubit error that depends on the gate angle, the model picks the smallest d whose next rotation costs at least as much as it gains.
- **Slope:** at the H2 offset (b = 0.241), d* grows by 0.516 per doubling of 1/ε (95% interval 0.499 to 0.542). The model says about 0.5, and the PFA-TQFT rule says 1.
- **Blind test on Tasks B and C:** the prediction was exact in 11 of 12 cells and inside the 95% interval in all 12.
- **Published rules (Task A, b = 0.241):** floor(log2 n) truncates too much and loses 17 points of fidelity on average. PFA-TQFT truncates too little: it loses 1.9 points and uses 33 more two-qubit gates than d*. See [notes/heuristics.md](notes/heuristics.md).

All numbers and limits are in [notes/m4_angle_results.md](notes/m4_angle_results.md). The H2 values and their source are in [notes/platform.md](notes/platform.md).

## Setup

You need git and Python 3.12 (on a Mac: `brew install python@3.12`). No account or key is needed.

```bash
git clone https://github.com/Ravindu-Pathirana/aqft-trapped-ion.git
cd aqft-trapped-ion
bash scripts/setup.sh
source .venv/bin/activate
```

The script creates `.venv`, installs the exact versions in `requirements.txt`, turns on the git hooks and checks the result.

## Quick start

```bash
pytest                                                # all tests
python src/dstar_model.py taskA --out-dir /tmp/aqft   # check the uniform model on the Task A sweep
```

## Reproduce the results

The raw data are in `results/`, so the tables and figures can be rebuilt in a few minutes without running any simulation. These commands rewrite the committed tables with the same numbers:

```bash
python src/analysis.py                # d*, crossover and coherent-noise tables and figures
python src/angle_sweep.py analyse     # slope and jumps under the angle-dependent error (4.4)
python src/angle_test_bc.py compare   # blind test on Tasks B and C (4.5)
python src/heuristics.py              # what each published rule costs (5.2)
```

To repeat the simulations as well, use a separate clone and move the matching file in `results/` away first. Runs that are already in the file are skipped.

| Command | Output in `results/` |
|---|---|
| `python src/run_local.py taskA` | `local_taskA.csv` |
| `python src/run_local.py eps` | `local_sweep_eps.csv` |
| `python src/run_local.py coherent` | `local_coherent.csv` |
| `python src/run_local_bc.py taskB` (or `taskC`) | `local_taskB.csv`, `local_taskC.csv` |
| `python src/angle_sweep.py run` | `angle_sweep.csv`, about 15 minutes on 9 cores |
| `OMP_NUM_THREADS=1 python src/run_local_bc.py taskC --strong --workers 9` | `strong_taskC.csv` |
| `OMP_NUM_THREADS=1 python src/run_local_bc.py taskB --strong --workers 9 --method matrix_product_state` | `strong_taskB.csv` |

Never change a predictions file (`results/*predictions*.csv`). Those for tasks 4.4 and 4.5 (`dstar_angle_predictions.csv`, `dstar_angle_predictions_BC.csv`) were committed before the runs that test them. `dstar_model_predictions_BC.csv` (task 4.2) was written after its data existed, so that test is a consistency check, not a blind test.

## Layout

| Path | Contents |
|---|---|
| `src/circuits.py`, `src/tasks.py` | QFT/AQFT generator and Tasks A, B and C (Qiskit) |
| `src/noise.py`, `src/fast_task_a.py` | H2-like noise, and the fast exact sampler for Task A |
| `src/run_local.py`, `src/run_local_bc.py` | Runners for Task A, and for Tasks B and C |
| `src/dstar_rules.py`, `src/dstar_model.py` | The model and the two published rules |
| `src/angle_sweep.py`, `src/angle_test_bc.py` | Tests of the angle-dependent model |
| `src/metrics.py`, `src/analysis.py`, `src/task_dependence.py`, `src/heuristics.py` | Metrics, tables and figures |
| `src/cost_table.py`, `src/fallback_pytket.py` | Gate counts, compiled offline with pytket |
| `config/`, `results/`, `figures/` | Settings, raw outputs and plots |
| `notes/`, `report/`, `docs/` | Working notes, write-up, proposal and tracker |
| `scripts/`, `tests/`, `.githooks/` | Setup and checks |

**Not used in the final study:** `legacy/` holds the old emulator code and two superseded tests, kept for the record.
