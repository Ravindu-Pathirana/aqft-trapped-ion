"""Model predictions of d* for Tasks B and C. Reads no measured results (task 4.2).

    python src/predict_bc.py

The model is in src/dstar_model.py. Predictions are written once: if the file exists, the
new ones are only compared with it, so a committed prediction is never changed.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # so "python src/predict_bc.py" finds the src package

from src.dstar_model import N_B, N_C, predictions  # noqa: E402


def write_once(table: pd.DataFrame, path: Path) -> bool:
    """Write the predictions, or check them against the file. True if newly written."""
    text = table.to_csv(index=False)
    if not path.exists():
        path.write_text(text)
        print(f"wrote {path.name}\n\nCOMMIT THIS BEFORE RUNNING")
        return True
    if path.read_text() != text:
        raise SystemExit(f"{path.name} exists and differs from these predictions. Not changed.")
    print(f"{path.name} already exists and is identical")
    return False


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", type=Path, default=ROOT / "results")
    args = ap.parse_args(argv)
    table = predictions(N_B, N_C, 5)
    print(table.to_string(index=False))
    write_once(table, args.out_dir / "dstar_model_predictions_BC.csv")


if __name__ == "__main__":
    main()
