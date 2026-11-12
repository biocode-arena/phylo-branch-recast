#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
"${CXX:-g++}" -O3 -march=native -ffp-contract=fast -std=c++17 -fopenmp -static-libstdc++ -static-libgcc -DNDEBUG main.cpp -o treebuild
