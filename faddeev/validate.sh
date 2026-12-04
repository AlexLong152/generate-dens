#!/bin/bash
# Validation runs of the Faddeev solver. Every run keeps its input (inputs/validation/NAME.nml) and its log
# (logs/NAME.log). Usage: ./validate.sh [section ...]   sections: perm coul mt rsc opeg iso hf tnf file  (default: all)
set -u
cd "$(dirname "$0")"
export OMP_NUM_THREADS=12
make >/dev/null || exit 1
mkdir -p inputs/validation logs output
[ -f ../local.env ] && . ../local.env
PY=${PYTHON:-python3}

# run NAME "namelist entries"
run() {
  printf '&input\n  %s\n/\n' "$2" > inputs/validation/$1.nml
  ./fad3n inputs/validation/$1.nml > logs/$1.log 2>&1
  printf '%-28s %s\n' "$1" "$(grep -E '^ E =' logs/$1.log | sed -e 's/(eta.*//')"
}

REF="np1 = 44, np2 = 20, pa = 1.0, pb = 7.0, pc = 35.0, nq1 = 52, nq2 = 12, qa = 1.0, qb = 5.0, qc = 18.0, nx = 24"
BIG="np1 = 60, np2 = 30, pa = 1.0, pb = 10.0, pc = 80.0, nq1 = 60, nq2 = 20, qa = 1.0, qb = 8.0, qc = 40.0, nx = 32"
HUGE="np1 = 80, np2 = 40, pa = 1.0, pb = 10.0, pc = 150.0, nq1 = 80, nq2 = 30, qa = 1.0, qb = 8.0, qc = 60.0, nx = 48"
want() { [ $# -eq 0 ] && return 0; for s in "${SECTIONS[@]}"; do [ "$s" = "$1" ] && return 0; done; [ ${#SECTIONS[@]} -eq 0 ]; }
SECTIONS=("$@")

if want perm; then
  for m in 1 4 6 8; do ./test_perm $m 24 4 > logs/test_perm_mode$m.log; done
  ./test_perm 6 48 4 > logs/test_perm_mode6_nx48.log
  grep -H "Psi_pw\|1 3 2\|P Psi\|r_p" logs/test_perm_mode*.log
fi

if want coul; then
  ./test_coul > logs/test_coul.txt
  $PY checks/check_coulomb.py logs/test_coul.txt 2>/dev/null | tee logs/check_coulomb.log
fi

if want mt; then
  MT13="nucleus = '3H', pot = 'MT13', hb2m_in = 41.47, j12max = 1, l12max = 0, e1 = -8.0, e2 = -8.5, write_files = .false."
  run mt13_ref  "$MT13, $REF, check_h = .true."
  run mt13_big  "$MT13, $BIG, check_h = .true., full_wf = .false."
  run mt13_huge "$MT13, $HUGE, full_wf = .false."
  MTV="nucleus = '3H', hb2m_in = 41.47, e1 = -7.0, e2 = -7.5, full_wf = .false."
  run mtv_s_ref   "$MTV, pot = 'MTV', j12max = 1, l12max = 0, $REF"
  run mtv_s_big   "$MTV, pot = 'MTV', j12max = 1, l12max = 0, $BIG"
  run mtv_s_huge  "$MTV, pot = 'MTV', j12max = 1, l12max = 0, $HUGE"
  run mtv_s_task  "$MTV, pot = 'MTV', j12max = 1, l12max = 0, $BIG, mtv_va = -570.316, mtv_vr = 1438.4723"
  run mtvl_s_big  "$MTV, pot = 'MTVL', j12max = 1, l12max = 0, $BIG"
  run mtvl_l2_big "$MTV, pot = 'MTVL', j12max = 3, l12max = 2, $BIG"
  run mtvl_l4_big "$MTV, pot = 'MTVL', j12max = 5, l12max = 4, $BIG"
  run mtvl_l4_ref "$MTV, pot = 'MTVL', j12max = 5, l12max = 4, $REF"
fi

if want rsc; then
  RSC="nucleus = '3H', pot = 'RSC', hb2m_in = 41.47, j12max = 1, e1 = -7.0, e2 = -7.5, write_files = .false."
  run rsc5_a "$RSC, np1 = 70, np2 = 40, pa = 1.0, pb = 12.0, pc = 120.0, nq1 = 60, nq2 = 20, qa = 1.0, qb = 8.0, qc = 40.0, nx = 32"
  run rsc5_a_signflip "$RSC, np1 = 70, np2 = 40, pa = 1.0, pb = 12.0, pc = 120.0, nq1 = 60, nq2 = 20, qa = 1.0, qb = 8.0, qc = 40.0, nx = 32, tensor_sign = -1, full_wf = .false., e1 = -6.0, e2 = -5.0"
  run rsc5_b "$RSC, np1 = 90, np2 = 50, pa = 1.0, pb = 12.0, pc = 200.0, nq1 = 70, nq2 = 30, qa = 1.0, qb = 8.0, qc = 60.0, nx = 40, full_wf = .false."
fi

OPEG="nucleus = '3H', pot = 'OPEG', e1 = -8.0, e2 = -7.5, write_files = .false."
if want opeg; then
  # convergence in j12max, with all checks
  for j in 1 2 3 4 5 6; do
    run opeg_3H_j$j "$OPEG, j12max = $j, $REF, check_h = .true., check3d = 50, check_p = .true."
  done
  # size of the output basis (antisymmetry and norm of the solution)
  run opeg_3H_j2_jout7  "$OPEG, j12max = 2, $REF, check3d = 50, check_p = .true., jout = 7, lamout = 9, lsumout = 12"
  run opeg_3H_j2_jout9  "$OPEG, j12max = 2, $REF, check3d = 50, check_p = .true., jout = 9, lamout = 11, lsumout = 16"
  run opeg_3H_j2_jout11 "$OPEG, j12max = 2, $REF, check3d = 50, check_p = .true., jout = 11, lamout = 13, lsumout = 20"
  # meshes and interpolation (j12max = 2 and 5)
  for j in 2 5; do
    O="$OPEG, j12max = $j, check_h = .true."
    run opeg_3H_j${j}_nx48    "$O, $REF, nx = 48, nxo = 48"
    run opeg_3H_j${j}_mode8   "$O, $REF, interp_mode = 8"
    run opeg_3H_j${j}_mode4   "$O, $REF, interp_mode = 4"
    run opeg_3H_j${j}_mode1   "$O, $REF, interp_mode = 1"
    run opeg_3H_j${j}_nosmooth "$O, $REF, smooth_interp = .false."
    run opeg_3H_j${j}_dense   "$O, np1 = 60, np2 = 28, pa = 1.0, pb = 7.0, pc = 35.0, nq1 = 70, nq2 = 16, qa = 1.0, qb = 5.0, qc = 18.0, nx = 24"
    run opeg_3H_j${j}_cut     "$O, np1 = 44, np2 = 20, pa = 1.0, pb = 7.0, pc = 50.0, nq1 = 52, nq2 = 12, qa = 1.0, qb = 5.0, qc = 25.0, nx = 24"
    run opeg_3H_j${j}_coarse  "$O, np1 = 32, np2 = 12, pa = 1.0, pb = 7.0, pc = 35.0, nq1 = 36, nq2 = 10, qa = 1.0, qb = 5.0, qc = 18.0, nx = 16"
    run opeg_3H_j${j}_map     "$O, np1 = 44, np2 = 20, pa = 0.7, pb = 5.0, pc = 35.0, nq1 = 52, nq2 = 12, qa = 1.5, qb = 6.0, qc = 18.0, nx = 24"
    run opeg_3H_j${j}_pwf     "$O, np1 = 44, np2 = 12, pa = 1.0, pb = 5.0, pc = 18.0, nq1 = 52, nq2 = 12, qa = 1.0, qb = 5.0, qc = 18.0, nx = 24"
  done
  run opeg_3H_j2_large "$OPEG, j12max = 2, check_h = .true., np1 = 80, np2 = 40, pa = 1.0, pb = 10.0, pc = 60.0, nq1 = 80, nq2 = 30, qa = 1.0, qb = 8.0, qc = 30.0, nx = 32"
fi

if want iso; then
  I="pot = 'OPEG', j12max = 2, $REF, e1 = -7.5, e2 = -7.0, check_h = .true., write_files = .false."
  run iso_3H_ci_t12  "nucleus = '3H', $I, t32 = .false."
  run iso_3H_ci_t32  "nucleus = '3H', $I, t32 = .true."
  run iso_3He_ci_t32 "nucleus = '3He', $I, t32 = .true., coulomb = .false."
  for c in 0.999 0.99 0.98 0.96 0.92; do
    run iso_3H_cd${c}_t32 "nucleus = '3H', $I, t32 = .true., cd_like = $c"
    run iso_3H_cd${c}_t12 "nucleus = '3H', $I, t32 = .false., cd_like = $c"
  done
  run iso_3He_cd0.98_t32 "nucleus = '3He', $I, t32 = .true., coulomb = .false., cd_like = 0.98"
  run iso_3He_coul_t32 "nucleus = '3He', $I, t32 = .true., coulomb = .true."
  run iso_3He_coul_t12 "nucleus = '3He', $I, t32 = .false., coulomb = .true."
fi

if want hf; then
  # Hellmann-Feynman: dE/d(scale) against the expectation values (3He, charge dependence, Coulomb, T = 3/2)
  H="nucleus = '3He', pot = 'OPEG', j12max = 2, $REF, t32 = .true., coulomb = .true., e1 = -7.0, e2 = -6.5, etol = 1.0e-9, atol = 1.0e-11, full_wf = .false."
  run hf_base "$H, cd_like = 0.98"
  run hf_vs_p "$H, cd_like = 0.98, vscale = 1.001"
  run hf_vs_m "$H, cd_like = 0.98, vscale = 0.999"
  run hf_cd_p "$H, cd_like = 0.981"
  run hf_cd_m "$H, cd_like = 0.979"
  run hf_cs_p "$H, cd_like = 0.98, coul_scale = 1.01"
  run hf_cs_m "$H, cd_like = 0.98, coul_scale = 0.99"
  $PY checks/hellmann_feynman.py | tee logs/hellmann_feynman.log
fi

if want tnf; then
  T="nucleus = '3H', pot = 'OPEG', j12max = 2, $REF, t32 = .true., cd_like = 0.98, e1 = -8.0, e2 = -7.5, check_h = .true., full_wf = .false."
  run tnf_scaled1.1   "$T, vscale = 1.1"
  run tnf_dummy0.1    "$T, tnf = .true., tnf_ce = 0.1"
  run tnf_dummy0.1_j3 "$T, tnf = .true., tnf_ce = 0.1, tnf_jmax = 3"
  run tnf_scaled0.95  "$T, vscale = 0.95"
  run tnf_dummy-0.05  "$T, tnf = .true., tnf_ce = -0.05"
fi

if want file; then
  run mesh_ref "$REF, meshfile = 'output/pmesh_44+20_1_7_35.txt', mesh_only = .true."
  ./write_testpot output/pmesh_44+20_1_7_35.txt output/testpot_opeg.bin 0.98 0.97 > logs/write_testpot.log
  F="j12max = 3, $REF, t32 = .true., e1 = -7.5, e2 = -7.0, full_wf = .false."
  run file_3H_builtin  "nucleus = '3H', pot = 'OPEG', cd_like = 0.98, $F"
  run file_3H_file     "nucleus = '3H', pot = 'FILE', potfile = 'output/testpot_opeg.bin', $F"
  run file_3He_builtin "nucleus = '3He', pot = 'OPEG', cd_like = 0.97, $F"
  run file_3He_file    "nucleus = '3He', pot = 'FILE', potfile = 'output/testpot_opeg.bin', $F"
fi
