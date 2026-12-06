#!/bin/bash
# fixed Compton.twobody (Dec 2026 fixes), Odelta4, downloaded 6Li densities, settings of the stored files
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
for d in run*/; do
  ( cd $d; /usr/bin/time -f "$d %e s" ../twobodyvia2Ndensity.Compton.fixed-copy in.dat > log.txt 2>&1; tail -1 log.txt ) &
done
wait
