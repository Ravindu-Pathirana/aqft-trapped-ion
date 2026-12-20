# aqft-trapped-ion

Exact versus approximate quantum Fourier transform (QFT and AQFT) under trapped-ion noise. The goal is to measure the best approximation degree d* for each register size n and noise level, and compare it with two published rules of thumb.

The proposal and the two-week tracker are in [docs/](docs/). Working rules are in [CONTRIBUTING.md](CONTRIBUTING.md).

## Setup

You need git and Python 3.12 (on a Mac: `brew install python@3.12`).

```bash
git clone https://github.com/Ravindu-Pathirana/aqft-trapped-ion.git
cd aqft-trapped-ion
bash scripts/setup.sh
source .venv/bin/activate
```

The script creates `.venv`, installs the exact versions in `requirements.txt`, turns on the git hooks and checks the result. Put your own qBraid key in `.env`. You only need it for emulator jobs.

## Run

```bash
pytest                               # all tests
python src/run_local.py taskA        # Task A on the full (n, d) grid
python src/run_local.py eps          # two-qubit error x SPAM sweep
python src/run_local.py coherent     # coherent over-rotation instead of random errors
python src/analysis.py               # tables and figures from the three sweeps
python src/run_local.py jobs         # jobs in config/emulator_jobs.csv on local Aer
python scripts/qbraid_check.py       # list qBraid devices and prices
python src/run_qbraid.py --dry-run   # preview the emulator jobs, sends nothing
python src/run_qbraid.py             # submit them, asks first, free simulators only
```

## Layout

| Path | Contents |
|---|---|
| `src/circuits.py`, `src/tasks.py` | QFT/AQFT generator and benchmark tasks (Qiskit) |
| `src/guppy_circuits.py`, `src/fallback_pytket.py` | The same circuits in Guppy and pytket |
| `src/noise.py` | H2-like noise model |
| `src/fast_task_a.py` | Fast exact sampler for Task A, checked against Aer |
| `src/metrics.py`, `src/analysis.py` | Accuracy metrics; d* and crossover tables and figures |
| `src/run_local.py`, `src/run_qbraid.py`, `src/run_emulator.py` | Runners: local Aer, qBraid, and Guppy through Nexus |
| `src/results_schema.py` | Columns of the results files |
| `config/` | Experiment settings and job lists |
| `results/`, `figures/` | Raw outputs and plots |
| `notes/`, `report/`, `docs/` | Working notes, write-up, proposal and tracker |
| `scripts/`, `tests/`, `.githooks/` | Setup and checks |
