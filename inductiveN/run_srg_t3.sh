#!/bin/sh
# Three-nucleon SRG evolution of the ten channels J = 1/2 .. 9/2 with T = 3/2 (two-nucleon force only),
# with the N cuts of the T = 1/2 set of ../he4, at the oscillator energy 32 MeV (../directphi/run_srg_om.sh does
# both isospins at any oscillator energy).  One after the other: the cache of a3basis must not be written
# by two processes at once.
set -e
H=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=${1:-24}
POT=$H/../he4/output/vnn_sms450_fine_4He.bin
for spec in "1 0 36" "1 1 33" "3 1 27" "3 0 26" "5 0 26" "5 1 25" "7 1 25" "7 0 24" "9 0 24" "9 1 23"; do
  set -- $spec
  P=p; [ "$2" = 1 ] && P=m
  "$H/../directphi/a3_srg_t" 32 $3 $1 $2 3 1.88 "$POT" 20 "$H/output/srg3_T3_J$1$P.bin" > "$H/logs/a3_srg_T3_J$1$P.log" 2>&1
  grep -h "dimension\|flow:\|U U^T" "$H/logs/a3_srg_T3_J$1$P.log" | cut -c1-120
done
echo done
