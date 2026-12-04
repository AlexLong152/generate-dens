#!/bin/bash
# Compton.twobody with all corrections of Dec 2026 (frozen copy), Odelta2 and Odelta4, on the own 6Li two-nucleon
# densities (N_max 8, hbar omega 24, back3N; ../twobody-6Li.060MeV-TTTdeg...-inductive-qrev-back3N.h5),
# settings of the stored files (j12max 2, grid 14+2, Lebedev 50).  One thread per angle and order.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
for d in rO*/; do
  ( cd $d; /usr/bin/time -f "$d %e s" ../twobodyvia2Ndensity.Compton.fixed-copy in.dat > log.txt 2>&1; tail -1 log.txt ) &
done
wait
