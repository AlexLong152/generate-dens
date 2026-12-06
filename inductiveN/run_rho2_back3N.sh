#!/bin/bash
# Two-nucleon density of 6Li (N_max 8, hbar omega 24, SRG transformation undone with three-nucleon clusters,
# 'back3N' = 4 rho_2[U_3] - 3 rho_2[U_2]) at 60 MeV and one angle, in the layout of the downloaded file of that
# angle (lambda 450, SRG 1.880, Ntotmax 14, omegaH 18; q orientation of the 6Li NCSM files, QDIR = -1).
# The chain of README.md, section "Two-nucleon density for Compton scattering", for any angle.
#
#   ./run_rho2_back3N.sh THETA [OUTDIR]        THETA in degrees (1 40 55 75 90 110 125 145 159 180)
#
# Needs output/li6_om24_Nmax8q_{rhoq_n2,nat_states,nat_rho3q}.bin (nucl_rho, ../directphi/rho3_export),
# ../directphi/rho2_from3 and its tools, ../he4/rho2_ind and ../he4/output/u_sms450_fine_4He_srg1.88.bin.
# Output: OUTDIR/twobody-6Li.060MeV-TTTdeg.dens-...setNtotmax10omegaH24-inductive-qrev-back3N.h5
# (default OUTDIR = output/compton60); intermediate files and logs in OUTDIR/work-TTT/.  A copy is filed in
# densities-6Li/2Ndensities/60MeV/generated-back3N/ (in DENSITIES_ROOT, default: next to the repository) under the name of the reaction-code tools
# (twobody-6Li.060MeV-TTTdeg.dens-generated-back3N-...setNtotmax10omegaH24.denshash=<sha256>.v2.0.h5): run the
# reaction codes on that copy.
set -e
cd "$(dirname "$0")"
LI6=$PWD
DIR=$(cd ../directphi && pwd)
HE4=$(cd ../he4 && pwd)
[ -f ../local.env ] && . ../local.env
PY=${PYTHON:-python3}
TH=$1
OUT=${2:-$LI6/output/compton60}
T3=$(printf "%03d" "$TH")
DL=${DENSITIES_ROOT:-$(cd -P ../.. && pwd)}/densities-6Li/2Ndensities/60MeV
TMPL=$(ls $DL/twobody-6Li.060MeV-${T3}deg.dens-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax14omegaH18.denshash=*.v2.0.h5)
W=$OUT/work-$T3
mkdir -p "$W"

# layout and kinematics of the downloaded file
$PY -I $HE4/tools/dump_2N.py "$TMPL" $W/orig_dump.bin | tee $W/dump.log
Q=$($PY -I -c "
import numpy as np
with open('$W/orig_dump.bin','rb') as f:
    np.fromfile(f, np.int32, 3); print(repr(float(np.fromfile(f, np.float64, 4)[2])))")
echo "theta $TH deg, q = $Q fm^-1"

# evolved pair density, and the pair density inside the transformed triples (pair j <= 2)
$PY $DIR/tools/rhoq_to_rd.py output/li6_om24_Nmax8q_rhoq_n2.bin $Q 60 $TH 3 3 $W/rd2.bin 5 -1 > $W/rhoq_to_rd.log
$DIR/rho2_from3 output/li6_om24_Nmax8q_nat_states.bin output/li6_om24_Nmax8q_nat_rho3q.bin $Q 60 $TH 3 3 $W/rd2u3.bin 2 -1 > $W/rho2_from3.log

# tables in the layout of the downloaded file: rho_2[U_2] ('backpairs') and rho_2[U_3]
cat > $W/back2.nml <<EOF
&run
 load = '$W/rd2.bin'
 dump = '$W/orig_dump.bin'
 table = '$W/u2'
 ufile = '$HE4/output/u_sms450_fine_4He_srg1.88.bin'
 homega = 24.0
 npair = 80
/
EOF
cat > $W/u3.nml <<EOF
&run
 load = '$W/rd2u3.bin'
 dump = '$W/orig_dump.bin'
 table = '$W/u3'
/
EOF
( cd $HE4 && ./rho2_ind $W/back2.nml > $W/back2.log && ./rho2_ind $W/u3.nml > $W/u3.log )
U2=$(ls $W/u2_*_backpairs.bin)
U3=$(ls $W/u3_*_stored.bin)

# back3N = 4 rho_2[U_3] - 3 rho_2[U_2], and the HDF5 file
$PY $DIR/tools/combine_2n_tables.py 6 2 $U3 $U2 $W/back3N.bin > $W/combine.log
H5=$OUT/twobody-6Li.060MeV-${T3}deg.dens-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax10omegaH24-inductive-qrev-back3N.h5
$PY -I $HE4/tools/write_2N_h5.py "$TMPL" $W/back3N.bin "$H5" > $W/write_h5.log
[ -n "$W" ] && rm -f $W/u2_*_stored.bin $W/u2_*_backpairs.bin $W/u3_*_stored.bin $W/back3N.bin $W/orig_dump.bin
echo "written $H5"
# filed copy under the convention of ../README.md, section Filing (name with 'dens-generated-back3N-', denshash = sha256)
echo "filed   $($PY -I ../file_generated.py density "$H5" 6Li twobody 60 "$TH" 450 1.880 10 24 back3N \
  --note "inductiveN/run_rho2_back3N.sh: N_max 8, hbar omega 24, 4 rho2[U3] - 3 rho2[U2], q orientation of the downloaded 6Li files; layout of the downloaded Ntotmax14 omegaH18 file")"
