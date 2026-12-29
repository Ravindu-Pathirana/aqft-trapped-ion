"""The study runs locally: the main code must not need any emulator package."""

import ast
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
UNUSED = {"run_qbraid", "run_emulator", "guppy_circuits"}  # kept for the record only
BANNED = ("guppylang", "selene_sim", "selene_core", "hugr", "qnexus", "qbraid", "qbraid_core", "dotenv")
MAIN = sorted(p.stem for p in (ROOT / "src").glob("*.py") if p.stem not in UNUSED | {"__init__"})


def test_main_modules_import_without_emulator_packages():
    code = (
        "import sys, importlib\n"
        f"for name in {BANNED!r}: sys.modules[name] = None\n"  # any import of these now fails
        f"for name in {MAIN!r}: importlib.import_module('src.' + name)\n"
    )
    run = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr


def test_main_modules_never_import_emulator_code():
    """Also covers imports inside functions."""
    for name in MAIN:
        for node in ast.walk(ast.parse((ROOT / f"src/{name}.py").read_text())):
            found = []
            if isinstance(node, ast.Import):
                found = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                found = [node.module or "", *(a.name for a in node.names)]
            for module in found:
                parts = set(module.split("."))
                assert not parts & (UNUSED | set(BANNED)), f"{name} imports {module}"
