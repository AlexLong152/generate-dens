#!/bin/bash
# Test of the SRG-and-back procedure on the triton with the NN force only (no three-nucleon force, no induced one):
# 1N densities at 60 MeV, 180 deg from the bare state, the evolved state, and the evolved state with the two-nucleon
# transformation back (cluster formula of cluster_1N.py).  Reduced angular mesh; nothing is saved to the store.
#   run_3H_density_test.sh LAMBDA [JOUT [NOMEGA]]   (JOUT: pair partial waves of the wave functions and densities, default 5;
#                                                    NOMEGA: points of the inner angular grid, default 110)
set -e
cd "$(dirname "$0")"
L=$1; J=${2:-5}; LAMO=$((J + 2)); T=j$J; OM=${3:-110}
POT=../nn/data/vnn_sms_n4lop_lam450.bin
[ -f ../local.env ] && . ../local.env
PY=${PYTHON:-python3}
W=${SRG_SCRATCH:-/tmp/srg_density_test}; mkdir -p $W output logs inputs
[ -f output/u_sms450_srg$L.bin ] || ./srg_nn $POT $L output/vnn_sms450_srg$L.bin output/u_sms450_srg$L.bin > logs/srg_nn_lam$L.log
mk() { # name potfile e1 e2
cat > inputs/$1.nml <<EOT
&input
  nucleus = '3H', pot = 'FILE', potfile = '$2', t32 = .true., coulomb = .true.,
  e1 = $3, e2 = $4, check_h = .false., check3d = 0, write_files = .true., full_wf = .true., lsumout = 99,
  prefix = 'output/$1',
  np1 = 44, np2 = 20, pa = 1.0, pb = 7.0, pc = 35.0, nq1 = 52, nq2 = 12, qa = 1.0, qb = 5.0, qc = 18.0, nx = 24,
  j12max = 5, jout = $J, lamout = $LAMO, npo1 = 44, npo2 = 20, poa = 1.0, pob = 7.0, poc = 35.0,
/
EOT
}
mk 3H_nn_bare_${T}_umesh $POT -8.2 -7.6
mk 3H_nn_srg${L}_$T $PWD/output/vnn_sms450_srg$L.bin -8.8 -7.8
for n in 3H_nn_bare_${T}_umesh 3H_nn_srg${L}_$T; do
  [ -f output/${n}_full.wf ] || ../faddeev/fad3n_tnf inputs/$n.nml > logs/$n.log 2>&1
done
./srg_back output/3H_nn_srg${L}_${T}_full.wf output/u_sms450_srg$L.bin output/3H_nn_srg${L}_${T}_back_umesh_full.wf 0 0 0 0 0 $POT output/vnn_sms450_srg$L.bin \
  > logs/srg_back_3H_nn_srg${L}_$T.log
O=../run/output
ln -sf $PWD/output/3H_nn_bare_${T}_umesh_full.wf $O/sms450_3H_tbare_full.wf
ln -sf $PWD/output/3H_nn_srg${L}_${T}_full.wf $O/sms450_3H_tsrg_full.wf
ln -sf $PWD/output/3H_nn_srg${L}_${T}_back_umesh_full.wf $O/sms450_3H_tback_full.wf
C=../construct/construct; A="--energy 60 --angle 180 --Z 1 --N 2 --n 1 --leb 26 --jdens $J"
LOG=logs/dens_test_3H_nn_srg${L}_$T.log
# classic generation (nucleon 3 active): bare and evolved state.  Inductive generation (nucleon 1 active, pair (2,3) as
# spectators, all pair states including those forbidden by the Pauli principle): evolved and back-transformed state.
# E: the evolved state once more without the forbidden pair states (they must not contribute for an antisymmetric state).
{ $C $A --wfset tbare --out $W/A.bin; $C $A --wfset tsrg --out $W/B.bin
  $C $A --wfset tsrg --inductive --omega $OM --allpairs --out $W/C.bin; $C $A --wfset tback --inductive --omega $OM --allpairs --out $W/D.bin
  $C $A --wfset tsrg --inductive --omega $OM --out $W/E.bin; } > $LOG 2>&1
rm -f $O/sms450_3H_tbare_full.wf $O/sms450_3H_tsrg_full.wf $O/sms450_3H_tback_full.wf
{ echo "lambda = $L fm^-1, pair partial waves j <= $J"; grep -a "^ E = " logs/3H_nn_bare_${T}_umesh.log logs/3H_nn_srg${L}_$T.log | cut -c1-90
  grep -a "norm of Phi" $LOG; $PY cluster_1N.py $W/A.bin $W/B.bin $W/C.bin $W/D.bin 3 $W/E.bin; } | tee logs/cluster_1N_3H_nn_srg${L}_$T.log
rm -f $W/A.bin $W/B.bin $W/C.bin $W/D.bin $W/E.bin
