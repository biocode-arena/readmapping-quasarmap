#!/usr/bin/env bash
set -euo pipefail

dir="$(cd "$(dirname "$0")" && pwd)"
g++ -O3 -DNDEBUG -std=c++17 -pthread -Wall -Wextra -o "$dir/quasarmap" "$dir/quasarmap.cpp"
