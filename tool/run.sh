#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "usage: $0 <manifest.tsv> <out.fa> <threads>" >&2
  exit 2
fi

dir="$(cd "$(dirname "$0")" && pwd)"
bin="$dir/microasm"

if [[ ! -x "$bin" ]]; then
  tmp="${TMPDIR:-/tmp}/microasm.$$"
  g++ -std=c++20 -O3 -DNDEBUG -march=native -pthread -static-libstdc++ -static-libgcc \
    -Wall -Wextra -Wno-unknown-pragmas -o "$tmp" "$dir/microasm.cpp"
  bin="$tmp"
fi

exec "$bin" "$1" "$2" "$3"
