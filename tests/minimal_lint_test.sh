#!/bin/bash
set -euo pipefail

# delete temp files and folders
rm -r -f ./.coverage* ./.pytest_cache/ ./tests/.temp/ ./dist/ ./docs/build/ ./*/__pycache__/

# activate the virtual environment with minimal version dependencies
uv python pin 3.12
uv sync --no-build --all-extras --group test --upgrade --resolution=lowest-direct
source .venv/bin/activate

# run tests
python ./tests/verify_min_deps.py
./tests/run_tests.sh -W ignore

# restore the environment without minimal version dependencies
uv python pin --rm
uv sync --no-build --all-extras --all-groups --upgrade

# delete temp files and folders
rm -r -f ./.coverage* ./.pytest_cache/ ./tests/.temp/ ./dist/ ./docs/build/ ./*/__pycache__/
