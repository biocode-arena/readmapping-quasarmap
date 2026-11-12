#!/usr/bin/env bash
set -euo pipefail

dir="$(cd "$(dirname "$0")" && pwd)"

if [ ! -x "$dir/quasarmap" ]; then
    "$dir/build.sh"
fi

exec "$dir/quasarmap" "$dir/gzstream.py" "$@"
