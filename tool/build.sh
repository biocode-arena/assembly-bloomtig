#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
g++ -std=c++20 -O3 -DNDEBUG -march=native -pthread -static-libstdc++ -static-libgcc \
  -Wall -Wextra -Wno-unknown-pragmas -o microasm microasm.cpp
