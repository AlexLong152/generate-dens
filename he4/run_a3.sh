#!/bin/sh
# Bare three-nucleon force and three-nucleon SRG for one channel (4He: charge-averaged NN force, cE of the density files).
#   run_a3.sh TWOJ PAR NMAX TAG [NLOW [LAMBDA [OMEGA [THREADS]]]]
# -> output/tnf_om<OMEGA>_N<NMAX>_J<TWOJ><p|m>.bin, output/srg3_4He_<TAG>_J<TWOJ><p|m>.bin, logs/
set -e
H=$(cd "$(dirname "$0")" && pwd)
TWOJ=$1; PAR=$2; NMAX=$3; TAG=$4; NLOW=${5:-20}; LAM=${6:-1.88}; OM=${7:-32}; export OMP_NUM_THREADS=${8:-12}
P=p; [ "$PAR" = 1 ] && P=m
T=$H/output/tnf_om${OM}_N${NMAX}_J${TWOJ}$P.bin
[ -f "$T" ] || "$H/a3_tnf" $OM $NMAX $TWOJ $PAR "$T" -0.38595 > "$H/logs/a3_tnf_om${OM}_N${NMAX}_J${TWOJ}$P.log" 2>&1
"$H/a3_srg" $OM $NMAX $TWOJ $PAR $LAM "$H/output/vnn_sms450_fine_4He.bin" $NLOW "$H/output/srg3_4He_${TAG}_J${TWOJ}$P.bin" "$T" > "$H/logs/a3_srg_4He_${TAG}_J${TWOJ}$P.log" 2>&1
grep -h "dimension\|bare Hamiltonian\|U U^T\|flow:" "$H/logs/a3_srg_4He_${TAG}_J${TWOJ}$P.log" | cut -c1-110
