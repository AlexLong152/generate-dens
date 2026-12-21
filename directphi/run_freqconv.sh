#!/bin/sh
# Three-nucleon SRG files of one folder converted to another oscillator energy with a3_freqconv: the Hamiltonian
# and, for a source set stored for the whole space (run_srg_om.sh ... full), the transformation.
#   run_freqconv.sh SRCDIR OMEGA OUTDIR [THREADS [POT [CFPDIR]]]
# SRCDIR: srg3_T{1,3}_J<2J><p|m>.bin of run_srg_om.sh; OMEGA: target oscillator energy; OUTDIR: converted files
# (same names, srgdir of phi3_solve and SRGDIR of run_rho2.sh), logs in OUTDIR/logs.  POT: evolved NN potential of
# the solver (default ../hobasis/output/vnn_sms450_fine_4He_srg1.88.bin); CFPDIR: the three-nucleon blocks the source
# set was made with (default output/cfp), which the calculations with the converted files must use as well.
# A file that exists is kept if tools/check_srg3.py finds that it is complete and converted from the source file to
# OMEGA (the header does not tell the potential POT); otherwise it is made again, and a line says why.  Exit status: 0 if
# all files are there, 1 if a program has failed.  The interpreter is PYTHON of ../local.env (default python3).
set -e
H=$(cd "$(dirname "$0")" >/dev/null && pwd)
[ -f "$H/../local.env" ] && . "$H/../local.env"
PY=${PYTHON:-python3}
S=$1; OM=$2; O=$3; export OMP_NUM_THREADS=${4:-${OMP_NUM_THREADS:-16}}
[ -n "$O" ] || { echo "usage: run_freqconv.sh SRCDIR OMEGA OUTDIR [THREADS [POT [CFPDIR]]]" >&2; exit 1; }
POT=${5:-$H/../hobasis/output/vnn_sms450_fine_4He_srg1.88.bin}; CFP=${6:-$H/output/cfp}
mkdir -p "$O/logs"

# keep KIND FILE ...: true if FILE exists and is the one wanted (arguments of check_srg3.py)
keep() {
  [ -f "$2" ] || return 1
  if why=$("$PY" "$H/tools/check_srg3.py" "$@"); then return 0; fi
  # no reason printed: the check itself has failed, which says nothing about the file
  [ -n "$why" ] || { echo "run_freqconv.sh: cannot run tools/check_srg3.py with $PY" >&2; exit 1; }
  echo "$2 is made again: $why"
  return 1
}

for f in "$S"/srg3_T[13]_J*.bin; do
  [ -f "$f" ] || { echo "run_freqconv.sh: no files srg3_T1_J*.bin, srg3_T3_J*.bin in $S" >&2; exit 1; }
  n=$(basename "$f" .bin)
  keep conv "$O/$n.bin" "$f" 20 "$OM" ||
    "$H/a3_freqconv" "$f" "$OM" "$POT" "$O/$n.bin" 20 20 "$CFP" > "$O/logs/$n.log" 2>&1 ||
    { echo "run_freqconv.sh: a3_freqconv failed, see $O/logs/$n.log" >&2; exit 1; }
  echo "$n: $(grep -hs 'summary:' "$O/logs/$n.log" | cut -c11-)"
done
echo done
