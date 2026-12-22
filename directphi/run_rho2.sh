#!/bin/bash
# run_rho2.sh PREFIX NTOT THETA [OUTDIR [CFPDIR]]: two-nucleon density of a nucleus with T = 0 (default 6Li) at the
# energy ENERGY (60 MeV) and the angle THETA from the files of phi3_dens ('back3N' = (A-2) rho_2[U_3] - (A-3) rho_2[U_2],
# SRG transformation undone with three-nucleon clusters, q orientation of the downloaded files of the nucleus), in the
# layout of the downloaded file of that angle.  Nothing is filed.
#
#   PREFIX  PREFIX_rho.bin, PREFIX_rhoq_n2.bin, PREFIX_rhoq_n3.bin (phi3_dens with pair = .true. and with qmom = .true.);
#           in place of PREFIX_rhoq_n3.bin: PREFIX_natvec.bin and PREFIX_nat_rho3q.bin (qmom, stream, natq = .true.)
#   NTOT    N cut of these files (the name of the output carries it as Ntotmax)
#   OUTDIR  default output/compton60;  CFPDIR  three-nucleon blocks for rho3_export (default output/cfp)
#
# Environment (defaults): FORCES (chiralsmsN4LO+3nfN2LO-lambda450) the forces in the name of the output; SRGTAG the
# three-nucleon SRG in that name, '-srg3=...' (from the name of SRGDIR; empty for output/om<OMEGA>);
# ENERGY (60) photon energy in MeV, an energy of the downloaded files; OMEGA (24) oscillator
# energy of the calculation; SRGDIR (output/om<OMEGA>) three-nucleon SRG files, also files converted from another
# oscillator energy (run_freqconv.sh: the bare three-nucleon states are then in the basis of that energy, see
# rho3_export); NXS (largest N of the files) N cut of the channels without a file in that basis; UFILE (../hobasis/output/
# u_sms450_fine_4He_srg1.88.bin) transformation of the NN potential; NUCLEUS (6Li), NUC_A (6), NUC_Z (3) the nucleus;
# TEMPLATE (chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax14omegaH18) the downloaded file
# twobody-<NUCLEUS>.<ENERGY>MeV-<THETA>deg.dens-<TEMPLATE>.denshash=*.v2.0.h5 that gives layout and kinematics: taken
# from densities-<NUCLEUS>/2Ndensities/<ENERGY>MeV/, otherwise the one file of this name below 2Ndensities/ (folders
# generated-* and unphys apart); QDIR (-1) direction of q: -1 for the downloaded 6Li files (the name of the output
# then carries 'qrev'), +1 for those of 4He, 3He and 3H (tools/rhoq_to_rd.py).
# OMEGA and SRGDIR are those of the files PREFIX_*.  The defaults fit a calculation at 24 MeV with the SRG evolved
# there; FC-SRG 32->16, the set-up of ../generateDens.py for 6Li, needs OMEGA=16 SRGDIR=output/om16-from32-large
# (../docs/fc-srg/fc-srg.pdf).  ../generateDens.py sets both from the stored Phi.
#
# Steps: rho3_export (natural states of rho_3 with the transformation undone, rho_3(q) between them; skipped
# if PREFIX_nat_states.bin exists and is not older than PREFIX_rhoq_n3.bin, and was made from the same SRG files),
# tools/rhoq_to_rd.py, rho2_from3,
# ../hobasis/rho2_table (twice), tools/combine_2n_tables.py, ../hobasis/tools/write_2N_h5.py.  Logs and timings in OUTDIR/work-<N>-<THETA>/.
set -e
cd "$(dirname "$0")"
HERE=$PWD; HOB=$(cd ../hobasis && pwd)
# the settings of local.env, except for variables that the environment sets
ENV_DR=${DENSITIES_ROOT:-}; ENV_PY=${PYTHON:-}
[ -f ../local.env ] && . ../local.env
DENSITIES_ROOT=${ENV_DR:-${DENSITIES_ROOT:-}}; PYTHON=${ENV_PY:-${PYTHON:-}}
PY=${PYTHON:-python3}
PRE=$(realpath "$1"); NT=$2; TH=$3
OUT=$(realpath -m "${4:-$HERE/output/compton60}"); CFP=$(realpath -m "${5:-$HERE/output/cfp}")
T3=$(printf "%03d" "$TH"); N2=$(printf "%02d" "$NT")
EN=${ENERGY:-60}; E3=$(printf "%03d" "$EN"); OMG=${OMEGA:-24}
SRGD=${SRGDIR:-output/om$OMG}; NXS=${NXS:-0}; UF=${UFILE:-$HOB/output/u_sms450_fine_4He_srg1.88.bin}
NUC=${NUCLEUS:-6Li}; MA=${NUC_A:-6}; MZ=${NUC_Z:-3}; MN=$((MA - MZ))
TAG=${TEMPLATE:-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax14omegaH18}
QD=${QDIR:--1}; QTAG=-qrev; [ "$QD" = -1 ] || QTAG=
DL=${DENSITIES_ROOT:-$(cd -P ../.. && pwd)}/densities-$NUC/2Ndensities
TN="twobody-$NUC.${E3}MeV-${T3}deg.dens-$TAG.denshash=*.v2.0.h5"
TMPL=$(ls "$DL/${EN}MeV/"$TN 2>/dev/null || true)
[ -n "$TMPL" ] || TMPL=$(find "$DL" -name "$TN" -not -path '*/generated-*' -not -path '*/unphys/*' | sort)
[ -n "$TMPL" ] && [ "$(echo "$TMPL" | wc -l)" = 1 ] || { echo "run_rho2.sh: need exactly one downloaded file $TN below $DL, found: ${TMPL:-none}" >&2; exit 1; }
[ -d "$SRGD" ] || { echo "run_rho2.sh: no folder $SRGD with the three-nucleon SRG files (SRGDIR)" >&2; exit 1; }
# STAG: the three-nucleon SRG in the names, from the folder name om<OMEGA>[-from<SOURCE>][-<cuts>] unless SRGTAG gives it
B=$(basename "$SRGD"); STAG=${B#om"$OMG"}; [ "$STAG" != "$B" ] || STAG=-$B
STAG=${STAG#-}; [ -z "$STAG" ] || STAG=-srg3=$STAG
STAG=${SRGTAG-$STAG}
FNAME=${FORCES:-chiralsmsN4LO+3nfN2LO-lambda450}
W=$OUT/work-$N2-$T3$STAG; [ "$EN" = 60 ] || W=$OUT/work-$N2-${E3}MeV-$T3$STAG
mkdir -p "$W"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
tm() { /usr/bin/time -f "%e s, %M kB: $1" -a -o "$W/times.log" "${@:2}"; }
: > "$W/times.log"

# states made with other SRG files (folder in PREFIX_nat_states.srgdir, or files changed since) are made again
SRGA=$(cd "$HERE" && realpath "$SRGD"); NEWSRG=
if [ -f "${PRE}_nat_states.bin" ]; then
  [ "$(cat "${PRE}_nat_states.srgdir" 2>/dev/null)" = "$SRGA" ] || NEWSRG=yes
  [ -n "$NEWSRG" ] || NEWSRG=$(find "$SRGA"/ -maxdepth 1 -name 'srg3_T*.bin' -newer "${PRE}_nat_states.bin" | head -1)
fi
if [ -f "${PRE}_natvec.bin" ] && [ -f "${PRE}_nat_rho3q.bin" ] && [ ! "${PRE}_natvec.bin" -ot "${PRE}_rhoq_n3.bin" ]; then
  # phi3_dens with natq = .true. has written the moments between the natural states and the states themselves
  if [ ! -f "${PRE}_nat_states.bin" ] || [ "${PRE}_natvec.bin" -nt "${PRE}_nat_states.bin" ] || [ -n "$NEWSRG" ]; then
    ( cd "$HERE" && tm rho3_export ./rho3_export "${PRE}_rho.bin" "$SRGD/srg3_T1" "$SRGD/srg3_T3" "${PRE}_nat" nat 1e-12 \
        "$CFP" "${PRE}_natvec.bin" "$NXS" > "$W/rho3_export.log" )
  fi
elif [ ! -f "${PRE}_nat_states.bin" ] || [ "${PRE}_rhoq_n3.bin" -nt "${PRE}_nat_states.bin" ] || [ -n "$NEWSRG" ]; then
  ( cd "$HERE" && tm rho3_export ./rho3_export "${PRE}_rho.bin" "$SRGD/srg3_T1" "$SRGD/srg3_T3" "${PRE}_nat" nat 1e-12 \
      "$CFP" "${PRE}_rhoq_n3.bin" "$NXS" > "$W/rho3_export.log" )
fi
echo "$SRGA" > "${PRE}_nat_states.srgdir"

# lambda of the three-nucleon transformation (header of the states file) and of the pair transformation must agree
LAM=$("$PY" -I -c "
import struct, sys
with open(sys.argv[1], 'rb') as f:
    f.read(16); l3 = struct.unpack('<4d', f.read(32))[3]
with open(sys.argv[2], 'rb') as f:
    n = struct.unpack('<i', f.read(4))[0]; f.seek(4 + 16 * n); l2 = struct.unpack('<d', f.read(8))[0]
if abs(l3 - l2) > 1e-6:
    sys.exit('run_rho2.sh: lambda = %g fm^-1 in the three-nucleon files, %g in %s' % (l3, l2, sys.argv[2]))
print('%.3f' % l3)" "${PRE}_nat_states.bin" "$UF")

# layout and kinematics of the downloaded file
"$PY" -I "$HOB/tools/dump_2N.py" "$TMPL" "$W/orig_dump.bin" > "$W/dump.log"
Q=$("$PY" -I -c "
import numpy as np
with open('$W/orig_dump.bin','rb') as f:
    np.fromfile(f, np.int32, 3); print(repr(float(np.fromfile(f, np.float64, 4)[2])))")
echo "$EN MeV, theta $TH deg, q = $Q fm^-1"

# evolved pair density, and the pair density inside the transformed triples (pair j <= 2)
( cd "$HERE" && tm rhoq_to_rd "$PY" tools/rhoq_to_rd.py "${PRE}_rhoq_n2.bin" "$Q" "$EN" "$TH" "$MZ" "$MN" "$W/rd2.bin" 5 "$QD" > "$W/rhoq_to_rd.log" )
( cd "$HERE" && tm rho2_from3 ./rho2_from3 "${PRE}_nat_states.bin" "${PRE}_nat_rho3q.bin" "$Q" "$EN" "$TH" "$MZ" "$MN" "$W/rd2u3.bin" 2 "$QD" > "$W/rho2_from3.log" )

cat > "$W/back2.nml" <<EOT
&run
 load = '$W/rd2.bin'
 dump = '$W/orig_dump.bin'
 table = '$W/u2'
 ufile = '$UF'
 homega = $(printf '%.6f' "$OMG")
 npair = 80
/
EOT
cat > "$W/u3.nml" <<EOT
&run
 load = '$W/rd2u3.bin'
 dump = '$W/orig_dump.bin'
 table = '$W/u3'
/
EOT
( cd "$HOB" && tm rho2_table_u2 ./rho2_table "$W/back2.nml" > "$W/back2.log" && tm rho2_table_u3 ./rho2_table "$W/u3.nml" > "$W/u3.log" )
U2=$(ls "$W"/u2_*_backpairs.bin)
U3=$(ls "$W"/u3_*_stored.bin)

# back3N = (A-2) rho_2[U_3] - (A-3) rho_2[U_2], and the HDF5 file
( cd "$HERE" && "$PY" tools/combine_2n_tables.py "$MA" 2 "$U3" "$U2" "$W/back3N.bin" > "$W/combine.log" )
H5=$OUT/twobody-$NUC.${E3}MeV-${T3}deg.dens-$FNAME-lambdaSRG${LAM}setNtotmax${N2}omegaH${OMG}$STAG-phi3${QTAG}-back3N.h5
"$PY" -I "$HOB/tools/write_2N_h5.py" "$TMPL" "$W/back3N.bin" "$H5" > "$W/write_h5.log"
rm -f "$W"/u2_*_stored.bin "$W"/u2_*_backpairs.bin "$W"/u3_*_stored.bin "$W/back3N.bin" "$W/orig_dump.bin"
cat "$W/times.log"
echo "written $H5"
