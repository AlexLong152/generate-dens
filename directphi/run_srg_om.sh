#!/bin/sh
# Three-nucleon force and three-nucleon SRG (lambda = 1.88 fm^-1) for all channels J = 1/2 .. 9/2, both parities,
# T = 1/2 (NN + N2LO 3N force from ../hobasis/a3_tnf) and T = 3/2 (NN only), evolved with a3_srg_t (integrator dp5),
# at the oscillator energy OMEGA,
# with the N cuts of SRG_CUTS (default: stock, the set of ../hobasis).   run_srg_om.sh OMEGA [THREADS [POT [OUTDIR [NLOW]]]]
# -> output/om<OMEGA>/srg3_T1_J<2J><p|m>.bin, srg3_T3_J<2J><p|m>.bin; logs/om<OMEGA>/
# POT: bare NN potential (charge average, mesh radial_mesh(200, 48, 5, 10, 36)), default the one of ../hobasis/output;
# OUTDIR: folder of the files instead of output/om<OMEGA> (logs then in OUTDIR/logs).
# NLOW: largest N of the stored rows (default 20); 'full' stores the evolved Hamiltonian and U for the whole space,
# the source set of a3_freqconv (about ten times the disk space of the default).
# SRG_CUTS (environment): the N cuts per channel J = 1/2+, 1/2-, 3/2-, 3/2+, 5/2+, 5/2-, 7/2-, 7/2+, 9/2+, 9/2-
#   stock (default)  36 33 27 26 26 25 25 24 24 23   the set of ../hobasis, chosen at 24 MeV (about 3000 states each)
#   large            44 37 35 34 30 33 25 24 24 23   the source set of FC-SRG at 32 MeV for a3_freqconv, which
#                                                    ../generateDens.py takes for 6Li (whole space: 55 min with 16 threads,
#                                                    8.9 GB of memory, 6.1 GB on disk; ../docs/fc-srg.md)
#   The default folder is then output/om<OMEGA>-large: the file names do not carry the cuts.
set -e
H=$(cd "$(dirname "$0")" && pwd)
OM=$1; export OMP_NUM_THREADS=${2:-${OMP_NUM_THREADS:-16}}
O=$H/output/om$OM; L=$H/logs/om$OM
case ${SRG_CUTS:-stock} in
  stock) CUTS='1 0 36,1 1 33,3 1 27,3 0 26,5 0 26,5 1 25,7 1 25,7 0 24,9 0 24,9 1 23' ;;
  large) CUTS='1 0 44,1 1 37,3 1 35,3 0 34,5 0 30,5 1 33,7 1 25,7 0 24,9 0 24,9 1 23'; O=$O-large; L=$L-large ;;
  *) echo "run_srg_om.sh: SRG_CUTS is stock or large, not $SRG_CUTS" >&2; exit 1 ;;
esac
[ -n "$4" ] && { O=$4; L=$4/logs; }
mkdir -p "$O" "$L"
POT=${3:-$H/../hobasis/output/vnn_sms450_fine_4He.bin}; NLOW=${5:-20}
IFS=,
for spec in $CUTS; do
  IFS=' '
  set -- $spec
  P=p; [ "$2" = 1 ] && P=m
  T=$O/tnf_N$3_J$1$P.bin; NL=$NLOW; [ "$NLOW" = full ] && NL=$3
  # the force matrix in the three-nucleon states of output/cfp, the folder a3_srg_t uses (5 128 table: the defaults)
  [ -f "$T" ] || "$H/../hobasis/a3_tnf" "$OM" $3 $1 $2 "$T" -0.38595 5 128 table "$H/output/cfp" > "$L/a3_tnf_J$1$P.log" 2>&1
  [ -f "$O/srg3_T1_J$1$P.bin" ] || "$H/a3_srg_t" "$OM" $3 $1 $2 1 1.88 "$POT" $NL "$O/srg3_T1_J$1$P.bin" "$T" > "$L/a3_srg_T1_J$1$P.log" 2>&1
  [ -f "$O/srg3_T3_J$1$P.bin" ] || "$H/a3_srg_t" "$OM" $3 $1 $2 3 1.88 "$POT" $NL "$O/srg3_T3_J$1$P.bin" > "$L/a3_srg_T3_J$1$P.log" 2>&1
  echo "J = $1/2$P: $(grep -h 'flow' "$L/a3_srg_T1_J$1$P.log" | cut -c1-60) | $(grep -h 'flow' "$L/a3_srg_T3_J$1$P.log" | cut -c1-60)"
done
echo done
