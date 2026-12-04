#!/bin/bash
# Builds the solver and runs one input file:   ./run.sh inputs/NAME.nml      (log: logs/NAME.log)
cd "$(dirname "$0")"
export OMP_NUM_THREADS=12
make || exit 1
mkdir -p logs output
name=$(basename "${1:?usage: ./run.sh input.nml}" .nml)
./fad3n "$1" | tee logs/$name.log
