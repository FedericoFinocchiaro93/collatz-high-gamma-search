#!/bin/sh
# Reproduces the discovery of the gamma 36.903101 number (Linux / macOS / WSL).
# Needs gcc with OpenMP. About 8 million nodes: ~2.5 GB RAM; time depends on the CPU
# (about 30-60 minutes on an 8-core laptop).
set -e
cd "$(dirname "$0")/.."
gcc -O3 -march=native -fopenmp src/collatz_gamma_mt.c -o collatz_gamma_mt -lm
# beam 8,000,000 | depth 3100 | no random fraction | seed 7 | look-ahead K=16 | T=0
# start: one node, level 1500 of the trajectory of 181757895437676542787284912127
./collatz_gamma_mt 8000000 3100 0 7 16 0 seeds/semiA1500.txt minima_A8M.txt
python3 verify.py
