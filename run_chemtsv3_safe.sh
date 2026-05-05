#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
source .venv/bin/activate

export OASIS_DB_PATH="${OASIS_DB_PATH:-/data/yoshimura/project/OASis/OASis_9mers_v1.db}"

env -u PYTHONPATH \
  OASIS_DB_PATH="$OASIS_DB_PATH" \
  "$PWD/.venv/bin/python" -m chemtsv3.cli.generation \
  -c "$1"
