#!/bin/sh
# Three-nucleon SRG files of one folder converted to another oscillator energy with a3_freqconv: the Hamiltonian
# and, for a source set stored for the whole space (run_srg_om.sh ... full), the transformation.
#   run_freqconv.sh SRCDIR OMEGA OUTDIR [THREADS [POT [CFPDIR]]]
# SRCDIR: srg3_T{1,3}_J<2J><p|m>.bin of run_srg_om.sh; OMEGA: target oscillator energy; OUTDIR: converted files
# (same names, srgdir of phi3_solve and SRGDIR of run_rho2.sh), logs in OUTDIR/logs.  POT: evolved NN potential of
# the solver (default ../hobasis/output/vnn_sms450_fine_4He_srg1.88.bin); CFPDIR: the three-nucleon blocks the source
# set was made with (default output/cfp), which the calculations with the converted files must use as well.
set -e
H=$(cd "$(dirname "$0")" && pwd)
S=$1; OM=$2; O=$3; export OMP_NUM_THREADS=${4:-${OMP_NUM_THREADS:-16}}
POT=${5:-$H/../hobasis/output/vnn_sms450_fine_4He_srg1.88.bin}; CFP=${6:-$H/output/cfp}
mkdir -p "$O/logs"
for f in "$S"/srg3_T[13]_J*.bin; do
  n=$(basename "$f" .bin)
  [ -f "$O/$n.bin" ] || "$H/a3_freqconv" "$f" "$OM" "$POT" "$O/$n.bin" 20 20 "$CFP" > "$O/logs/$n.log" 2>&1
  echo "$n: $(grep -h 'summary:' "$O/logs/$n.log" | cut -c11-)"
done
echo done
