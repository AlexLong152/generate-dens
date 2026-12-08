#!/bin/bash
# run_rho2.sh PREFIX NTOT THETA [OUTDIR [CFPDIR]]: two-nucleon density of a nucleus with T = 0 (default 6Li) at the
# energy ENERGY (60 MeV) and the angle THETA from the files of phi3_dens ('back3N' = (A-2) rho_2[U_3] - (A-3) rho_2[U_2],
# SRG transformation undone with three-nucleon clusters, q orientation of the downloaded 6Li files), in the layout of
# the downloaded file of that angle.  Nothing is filed.
#
#   PREFIX  PREFIX_rho.bin, PREFIX_rhoq_n2.bin, PREFIX_rhoq_n3.bin (phi3_dens with pair = .true. and with qmom = .true.)
#   NTOT    N cut of these files (the name of the output carries it as Ntotmax)
#   OUTDIR  default output/compton60;  CFPDIR  three-nucleon blocks for rho3_export (default output/cfp)
#
# Environment (defaults): ENERGY (60) photon energy in MeV, an energy of the downloaded files; OMEGA (24) oscillator
# energy of the calculation; SRGDIR (output/om<OMEGA>) three-nucleon SRG files; UFILE (../hobasis/output/
# u_sms450_fine_4He_srg1.88.bin) transformation of the NN potential; NUCLEUS (6Li), NUC_A (6), NUC_Z (3) the nucleus;
# TEMPLATE (chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax14omegaH18) the downloaded file
# twobody-<NUCLEUS>.<ENERGY>MeV-<THETA>deg.dens-<TEMPLATE>.denshash=*.v2.0.h5 that gives layout and kinematics.
#
# Steps: rho3_export (natural states of rho_3 with the transformation undone, rho_3(q) between them; skipped
# if PREFIX_nat_states.bin exists), tools/rhoq_to_rd.py, rho2_from3, ../hobasis/rho2_table (twice),
# tools/combine_2n_tables.py, ../hobasis/tools/write_2N_h5.py.  Logs and timings in OUTDIR/work-<N>-<THETA>/.
set -e
cd "$(dirname "$0")"
HERE=$PWD; HOB=$(cd ../hobasis && pwd)
[ -f ../local.env ] && . ../local.env
PY=${PYTHON:-python3}
PRE=$(realpath "$1"); NT=$2; TH=$3
OUT=$(realpath -m "${4:-$HERE/output/compton60}"); CFP=$(realpath -m "${5:-$HERE/output/cfp}")
T3=$(printf "%03d" "$TH"); N2=$(printf "%02d" "$NT")
EN=${ENERGY:-60}; E3=$(printf "%03d" "$EN"); OMG=${OMEGA:-24}
SRGD=${SRGDIR:-output/om$OMG}; UF=${UFILE:-$HOB/output/u_sms450_fine_4He_srg1.88.bin}
NUC=${NUCLEUS:-6Li}; MA=${NUC_A:-6}; MZ=${NUC_Z:-3}; MN=$((MA - MZ))
TAG=${TEMPLATE:-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax14omegaH18}
DL=${DENSITIES_ROOT:-$(cd -P ../.. && pwd)}/densities-$NUC/2Ndensities/${EN}MeV
TMPL=$(ls $DL/twobody-$NUC.${E3}MeV-${T3}deg.dens-$TAG.denshash=*.v2.0.h5)
W=$OUT/work-$N2-$T3; [ "$EN" = 60 ] || W=$OUT/work-$N2-${E3}MeV-$T3
mkdir -p "$W"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
tm() { /usr/bin/time -f "%e s, %M kB: $1" -a -o $W/times.log "${@:2}"; }
: > $W/times.log

if [ ! -f ${PRE}_nat_states.bin ]; then
  ( cd $HERE && tm rho3_export ./rho3_export ${PRE}_rho.bin $SRGD/srg3_T1 $SRGD/srg3_T3 ${PRE}_nat nat 1e-12 \
      "$CFP" ${PRE}_rhoq_n3.bin > $W/rho3_export.log )
fi

# layout and kinematics of the downloaded file
$PY -I $HOB/tools/dump_2N.py "$TMPL" $W/orig_dump.bin > $W/dump.log
Q=$($PY -I -c "
import numpy as np
with open('$W/orig_dump.bin','rb') as f:
    np.fromfile(f, np.int32, 3); print(repr(float(np.fromfile(f, np.float64, 4)[2])))")
echo "$EN MeV, theta $TH deg, q = $Q fm^-1"

# evolved pair density, and the pair density inside the transformed triples (pair j <= 2)
( cd $HERE && tm rhoq_to_rd $PY tools/rhoq_to_rd.py ${PRE}_rhoq_n2.bin $Q $EN $TH $MZ $MN $W/rd2.bin 5 -1 > $W/rhoq_to_rd.log )
( cd $HERE && tm rho2_from3 ./rho2_from3 ${PRE}_nat_states.bin ${PRE}_nat_rho3q.bin $Q $EN $TH $MZ $MN $W/rd2u3.bin 2 -1 > $W/rho2_from3.log )

cat > $W/back2.nml <<EOT
&run
 load = '$W/rd2.bin'
 dump = '$W/orig_dump.bin'
 table = '$W/u2'
 ufile = '$UF'
 homega = $(printf '%.6f' "$OMG")
 npair = 80
/
EOT
cat > $W/u3.nml <<EOT
&run
 load = '$W/rd2u3.bin'
 dump = '$W/orig_dump.bin'
 table = '$W/u3'
/
EOT
( cd $HOB && tm rho2_table_u2 ./rho2_table $W/back2.nml > $W/back2.log && tm rho2_table_u3 ./rho2_table $W/u3.nml > $W/u3.log )
U2=$(ls $W/u2_*_backpairs.bin)
U3=$(ls $W/u3_*_stored.bin)

# back3N = (A-2) rho_2[U_3] - (A-3) rho_2[U_2], and the HDF5 file
( cd $HERE && $PY tools/combine_2n_tables.py $MA 2 $U3 $U2 $W/back3N.bin > $W/combine.log )
H5=$OUT/twobody-$NUC.${E3}MeV-${T3}deg.dens-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax${N2}omegaH${OMG}-phi3-qrev-back3N.h5
$PY -I $HOB/tools/write_2N_h5.py "$TMPL" $W/back3N.bin "$H5" > $W/write_h5.log
rm -f $W/u2_*_stored.bin $W/u2_*_backpairs.bin $W/u3_*_stored.bin $W/back3N.bin $W/orig_dump.bin
cat $W/times.log
echo "written $H5"
