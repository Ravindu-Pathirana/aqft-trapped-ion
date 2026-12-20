#!/bin/bash
# Set up this repository the same way on every computer. Safe to run again.
#     bash scripts/setup.sh
set -euo pipefail
cd "$(dirname "$0")/.."

if [ ! -x .venv/bin/python ]; then
    if ! command -v python3.12 >/dev/null; then
        echo "Python 3.12 is missing. On a Mac: brew install python@3.12" >&2
        exit 1
    fi
    python3.12 -m venv .venv
fi
if ! .venv/bin/python -c 'import sys; sys.exit(sys.version_info[:2] != (3, 12))'; then
    echo ".venv does not use Python 3.12. Delete the .venv folder and run this again." >&2
    exit 1
fi

.venv/bin/python -m pip install --quiet --disable-pip-version-check -r requirements.txt
.venv/bin/python -m pip check

chmod +x .githooks/*
git config core.hooksPath .githooks

if [ ! -f .env ]; then
    (umask 077 && cp .env.example .env)
    echo "Created .env: add your qBraid key to it."
fi

.venv/bin/python -m pytest -q tests/test_smoke.py tests/test_environment.py
echo "Ready. Activate the environment with: source .venv/bin/activate"
case "$(git config user.email || true)" in
    "" | *.local) echo "Also set your git name and email: see CONTRIBUTING.md" ;;
esac
