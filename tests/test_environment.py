"""Both computers must run the versions pinned in requirements.txt."""

import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path


def test_python_is_3_12():
    assert sys.version_info[:2] == (3, 12)


def test_installed_packages_match_requirements():
    lines = (Path(__file__).parents[1] / "requirements.txt").read_text().splitlines()
    wrong = []
    for line in lines:
        name, _, pinned = line.partition("==")
        try:
            found = version(name)
        except PackageNotFoundError:
            found = "missing"
        if found != pinned:
            wrong.append(f"{name}: need {pinned}, found {found}")
    assert not wrong, f"run: bash scripts/setup.sh\n{wrong}"
