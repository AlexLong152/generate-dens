#!/bin/sh
# Three-nucleon force and three-nucleon SRG (lambda = 1.88 fm^-1) for all channels J = 1/2 .. 9/2, both parities,
# T = 1/2 (NN + N2LO 3N force from ../he4/a3_tnf) and T = 3/2 (NN only), evolved with a3_srg_t (integrator dp5),
# at the oscillator energy OMEGA,
# with the N cuts of the production set of ../he4.   run_srg_om.sh OMEGA [THREADS]
# -> output/om<OMEGA>/srg3_T1_J<2J><p|m>.bin, srg3_T3_J<2J><p|m>.bin; logs/om<OMEGA>/
set -e
H=$(cd "$(dirname "$0")" && pwd)
OM=$1; export OMP_NUM_THREADS=${2:-16}
O=$H/output/om$OM; L=$H/logs/om$OM; mkdir -p $O $L
POT=$H/../he4/output/vnn_sms450_fine_4He.bin
for spec in "1 0 36" "1 1 33" "3 1 27" "3 0 26" "5 0 26" "5 1 25" "7 1 25" "7 0 24" "9 0 24" "9 1 23"; do
  set -- $spec
  P=p; [ "$2" = 1 ] && P=m
  T=$O/tnf_N$3_J$1$P.bin
  [ -f "$T" ] || "$H/../he4/a3_tnf" $OM $3 $1 $2 "$T" -0.38595 > $L/a3_tnf_J$1$P.log 2>&1
  [ -f "$O/srg3_T1_J$1$P.bin" ] || "$H/a3_srg_t" $OM $3 $1 $2 1 1.88 "$POT" 20 "$O/srg3_T1_J$1$P.bin" "$T" > $L/a3_srg_T1_J$1$P.log 2>&1
  [ -f "$O/srg3_T3_J$1$P.bin" ] || "$H/a3_srg_t" $OM $3 $1 $2 3 1.88 "$POT" 20 "$O/srg3_T3_J$1$P.bin" > $L/a3_srg_T3_J$1$P.log 2>&1
  echo "J = $1/2$P: $(grep -h 'flow' $L/a3_srg_T1_J$1$P.log | cut -c1-60) | $(grep -h 'flow' $L/a3_srg_T3_J$1$P.log | cut -c1-60)"
done
echo done
