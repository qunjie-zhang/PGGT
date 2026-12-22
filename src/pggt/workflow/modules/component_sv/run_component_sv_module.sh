#!/usr/bin/env bash
set -Eeuo pipefail
export LC_ALL=C

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PYTHON="${PYTHON:-python3}"

exec "$PYTHON" "$SCRIPT_DIR/component_sv_annotator.py" "$@"
