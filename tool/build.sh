#!/bin/sh
set -eu
cd "$(dirname "$0")"
export TMPDIR="$PWD"
g++ -std=c++20 -march=native -O3 -DNDEBUG -fopenmp -Wall -Wextra main.cpp -o flankweave -l:libz.so.1
