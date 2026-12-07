#!/bin/zsh
set -e
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PYTHON="${PYTHON:-python3}"
cd "$SCRIPT_DIR"
exec "$PYTHON" web_app.py --host "${HOST:-127.0.0.1}" --port "${PORT:-8765}"
