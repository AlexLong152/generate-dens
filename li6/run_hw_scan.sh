#!/bin/sh
# hbar omega scan of 6Li (N_max = 6) and 4He (N <= 8) with the evolved NN force alone (no three-nucleon files)
cd "$(dirname "$0")" || exit 1
export OMP_NUM_THREADS=${1:-24}
mkdir -p input/scan logs output/scan
for om in 12 14 16 18 20 22 24 28 32; do
  for nuc in li6 he4; do
    if [ $nuc = li6 ]; then spec="ma=6, twoJ=2, par=0, twoT=0"; else spec="ma=4, twoJ=0, par=0, twoT=0"; fi
    f=input/scan/${nuc}_om${om}.nml
    printf "&run %s, twoMT=0, ntot=8, nact=3, omega=%s, wcoul=0.3333333333333333,\n fpot='%s',\n srg1='none', srg3='none', out='%s' /\n"       "$spec" "$om" "../he4/output/vnn_sms450_fine_4He_srg1.88.bin" "output/scan/${nuc}_om${om}" > $f
    ./nucl_rho $f > logs/scan_${nuc}_om${om}.log 2>&1
    printf "%s %4s " $nuc $om; grep -A6 "states          E" logs/scan_${nuc}_om${om}.log | awk 'NR>1 {printf "%14.6f", $3} END {print ""}'
  done
done
