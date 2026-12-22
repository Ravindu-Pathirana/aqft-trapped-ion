"""Cost of every AQFT_d circuit, before and after compilation (task 3.1).

    python src/cost_table.py

Writes results/cost_table.csv with one row per (n, d), for every n in n_values and
stretch_n of config/experiment.yaml and every d from d_min to n. No simulation and no
emulator credits: the H2 numbers come from pytket's offline Quantinuum compiler.

    n_cp_logical     controlled rotations in the circuit, C(n, d) = (d-1)(2n-d)/2
    n_cx_qiskit      CNOTs after Qiskit transpiles to rz, sx, x, cx (IBM-style basis)
    depth_qiskit     depth of that circuit
    n_zz_h2          ZZPhase gates after compiling for H2-1 (optimisation level 2)
    depth_h2         depth of that circuit
    depth_2q_h2      depth counting two-qubit gates only
    mem_bytes        state-vector memory to simulate n qubits, 16 * 2**n

The transform alone is costed, without Task A's state preparation, which adds only
single-qubit gates. One controlled rotation is one ZZPhase on H2 but two CNOTs in
the CX basis, so the same circuit costs twice as many two-qubit gates there.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import yaml
from pytket import OpType
from pytket.extensions.quantinuum import QuantinuumAPIOffline, QuantinuumBackend
from qiskit import transpile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python src/cost_table.py" finds the src package

from src.circuits import aqft_qiskit, rotation_count  # noqa: E402
from src.fallback_pytket import aqft_tket  # noqa: E402

COLUMNS = [
    "n", "d", "n_cp_logical", "n_cx_qiskit", "depth_qiskit",
    "n_zz_h2", "depth_h2", "depth_2q_h2", "mem_bytes",
]  # fmt: skip
QISKIT_BASIS = ["rz", "sx", "x", "cx"]
H2_OPTIMISATION_LEVEL = 2


def h2_backend() -> QuantinuumBackend:
    """H2-1 compiler that runs offline: no login, no credits."""
    return QuantinuumBackend(device_name="H2-1", api_handler=QuantinuumAPIOffline())


def cost_row(n: int, d: int, backend: QuantinuumBackend, seed: int = 2026) -> dict:
    """All cost columns for AQFT_d on n qubits."""
    qk = transpile(
        aqft_qiskit(n, d), basis_gates=QISKIT_BASIS, optimization_level=1, seed_transpiler=seed
    )
    h2 = backend.get_compiled_circuit(aqft_tket(n, d), optimisation_level=H2_OPTIMISATION_LEVEL)
    return {
        "n": n,
        "d": d,
        "n_cp_logical": rotation_count(n, d),
        "n_cx_qiskit": qk.count_ops().get("cx", 0),
        "depth_qiskit": qk.depth(),
        "n_zz_h2": h2.n_gates_of_type(OpType.ZZPhase),
        "depth_h2": h2.depth(),
        "depth_2q_h2": h2.depth_2q(),
        "mem_bytes": 16 * 2**n,
    }


def build_table(n_values: list[int], d_min: int, out: Path) -> int:
    """Write the table for every n in n_values and d_min <= d <= n. Returns the row count."""
    backend = h2_backend()
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = 0
    with out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        for n in n_values:
            for d in range(d_min, n + 1):
                writer.writerow(cost_row(n, d, backend))
                rows += 1
            print(f"n={n}: {n - d_min + 1} degrees")
    return rows


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", type=Path, default=ROOT / "config/experiment.yaml")
    ap.add_argument("--out", type=Path, default=ROOT / "results/cost_table.csv")
    args = ap.parse_args(argv)

    cfg = yaml.safe_load(args.config.read_text())
    n_values = sorted(set(cfg["n_values"]) | set(cfg.get("stretch_n", [])))
    rows = build_table(n_values, cfg["d_min"], args.out)
    print(f"wrote {rows} rows to {args.out}")


if __name__ == "__main__":
    main()