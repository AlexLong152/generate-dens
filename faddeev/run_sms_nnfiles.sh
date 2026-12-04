#!/bin/bash
# 3H and 3He, j12max = 5, with the potential files provided in ../nn/data (mesh radial_mesh(44, 20, 1, 7, 35)):
# set default and the alternative pp/nn 1S0 sets lo, hi.   ./run_sms_nnfiles.sh [Lambda = 450]
# Inputs: inputs/sms/, logs: logs/sms<Lambda>_*_nnfile*.log, logs/compare_potfiles_<Lambda>.log
set -u
cd "$(dirname "$0")"
export OMP_NUM_THREADS=12
LAM=${1:-450}
[ -f ../local.env ] && . ../local.env
PY=${PYTHON:-python3}
NN=../nn/data
make >/dev/null || exit 1
mkdir -p inputs/sms logs
MESH="np1 = 44, np2 = 20, pa = 1.0, pb = 7.0, pc = 35.0, nq1 = 52, nq2 = 12, qa = 1.0, qb = 5.0, qc = 18.0, nx = 24"
[ -s output/vnn_sms${LAM}_44+20_1_7_35.bin ] && $PY checks/compare_potfiles.py output/vnn_sms${LAM}_44+20_1_7_35.bin $NN/vnn_sms_n4lop_lam${LAM}.bin > logs/compare_potfiles_${LAM}.log 2>&1
for set in default lo hi; do
  f=$NN/vnn_sms_n4lop_lam${LAM}.bin; [ $set != default ] && f=$NN/vnn_sms_n4lop_lam${LAM}_$set.bin
  [ -s "$f" ] || { echo "missing $f"; continue; }
  for nuc in 3H 3He; do
    n=sms${LAM}_${nuc}_j5_nnfile_$set
    printf '&input\n  %s\n/\n' "nucleus = '$nuc', pot = 'FILE', potfile = '$f', t32 = .true., coulomb = .true., e1 = -8.0, e2 = -7.5, check_h = .true., j12max = 5, write_files = .false., $MESH" > inputs/sms/$n.nml
    ./fad3n inputs/sms/$n.nml > logs/$n.log 2>&1
    printf '%-34s %s\n' "$n" "$(grep -E '^ E =' logs/$n.log | sed -e 's/(eta.*//')"
  done
done
