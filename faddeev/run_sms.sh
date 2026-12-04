#!/bin/bash
# 3H and 3He with the SMS N4LO+ potential (file of SPEC Sec. 3), without three-nucleon force.
#   ./run_sms.sh [Lambda = 450] [ppset = default]
# 1. writes the t-matrix mesh radial_mesh(44, 20, 1, 7, 35) as a text file,
# 2. lets ../nn/make_vnn.py tabulate the potential on it (skipped if the file exists),
# 3. solves for j12max = 1 ... 6 (T = 1/2 and 3/2, pp Coulomb force in 3He); the j12max = 5 runs write the
#    wave-function files output/sms<Lambda>_<nucleus>_j5_{faddeev,full}.wf and the channel table,
# 4. repeats the j12max = 5 runs with other q meshes, angular points and interpolation order, the T = 1/2-only
#    approximation, and (if make_vnn.py can be run for them) other p meshes.
# Inputs: inputs/sms/, logs: logs/sms<Lambda>_*.log
set -u
cd "$(dirname "$0")"
export OMP_NUM_THREADS=12
LAM=${1:-450}; PPSET=${2:-default}
[ -f ../local.env ] && . ../local.env
PY=${PYTHON:-python3}
TOOL=../nn/make_vnn.py
make >/dev/null || exit 1
mkdir -p inputs/sms logs output
TAG=sms${LAM}; [ "$PPSET" != default ] && TAG=sms${LAM}${PPSET}

run() {
  printf '&input\n  %s\n/\n' "$2" > inputs/sms/$1.nml
  ./fad3n inputs/sms/$1.nml > logs/$1.log 2>&1
  printf '%-34s %s\n' "$1" "$(grep -E '^ E =' logs/$1.log | sed -e 's/(eta.*//')"
}
# potfile MESHTAG "mesh parameters": writes the mesh, runs the tool, echoes the potential file name
potfile() {
  local mesh=output/pmesh_$1.txt pot=output/vnn_${TAG}_$1.bin
  printf '&input\n  %s, meshfile = "%s", mesh_only = .true.\n/\n' "$2" "$mesh" > inputs/sms/mesh_$1.nml
  ./fad3n inputs/sms/mesh_$1.nml > /dev/null
  if [ ! -s "$pot" ]; then
    [ -f "$TOOL" ] || { echo "missing $TOOL" >&2; return 1; }
    $PY "$TOOL" --mesh "$mesh" --lambda "$LAM" --out "$pot" --ppset "$PPSET" > logs/make_vnn_${TAG}_$1.log 2>&1 || { echo "make_vnn.py failed, see logs/make_vnn_${TAG}_$1.log" >&2; rm -f "$pot"; return 1; }
  fi
  echo "$pot"
}

PREF="np1 = 44, np2 = 20, pa = 1.0, pb = 7.0, pc = 35.0"
QREF="nq1 = 52, nq2 = 12, qa = 1.0, qb = 5.0, qc = 18.0, nx = 24"
POT=$(potfile 44+20_1_7_35 "$PREF") || exit 1
for nuc in 3H 3He; do
  B="nucleus = '$nuc', pot = 'FILE', potfile = '$POT', t32 = .true., coulomb = .true., e1 = -8.0, e2 = -7.5, check_h = .true., check3d = 50"
  for j in 1 2 3 4 5 6; do
    W=".false."; [ $j -eq 5 ] && W=".true."
    run ${TAG}_${nuc}_j$j "$B, $PREF, $QREF, j12max = $j, write_files = $W, prefix = 'output/${TAG}_${nuc}_j$j'"
  done
  M="$B, j12max = 5, write_files = .false., full_wf = .false."
  run ${TAG}_${nuc}_j5_t12     "$M, $PREF, $QREF, t32 = .false."
  run ${TAG}_${nuc}_j5_npall   "$M, $PREF, $QREF, t32 = .false., cib_np = .true., coulomb = .false."
  run ${TAG}_${nuc}_j5_nx48    "$M, $PREF, $QREF, nx = 48"
  run ${TAG}_${nuc}_j5_mode8   "$M, $PREF, $QREF, interp_mode = 8"
  run ${TAG}_${nuc}_j5_mode4   "$M, $PREF, $QREF, interp_mode = 4"
  run ${TAG}_${nuc}_j5_qdense  "$M, $PREF, nq1 = 70, nq2 = 16, qa = 1.0, qb = 5.0, qc = 18.0, nx = 24"
  run ${TAG}_${nuc}_j5_qcut    "$M, $PREF, nq1 = 52, nq2 = 12, qa = 1.0, qb = 5.0, qc = 12.0, nx = 24"
  run ${TAG}_${nuc}_j5_qmap    "$M, $PREF, nq1 = 52, nq2 = 12, qa = 1.5, qb = 6.0, qc = 18.0, nx = 24"
  run ${TAG}_${nuc}_j5_nocoul  "$M, $PREF, $QREF, coulomb = .false."
  # output basis without the limit on l + lambda (all 62 channels with j <= 5)
  run ${TAG}_${nuc}_j5_lsum99  "$B, $PREF, $QREF, j12max = 5, write_files = .false., lsumout = 99"
  for w in full faddeev; do $PY checks/read_wf.py output/${TAG}_${nuc}_j5_$w.wf; done > logs/read_wf_${TAG}_${nuc}_j5.log 2>&1
done
# other p meshes (each needs its own potential file)
P2="np1 = 60, np2 = 28, pa = 1.0, pb = 7.0, pc = 35.0"
P3="np1 = 44, np2 = 20, pa = 1.0, pb = 7.0, pc = 25.0"
P4="np1 = 44, np2 = 12, pa = 1.0, pb = 5.0, pc = 18.0"
P5="np1 = 90, np2 = 30, pa = 1.0, pb = 7.0, pc = 35.0"
for cfg in "60+28_1_7_35|$P2" "90+30_1_7_35|$P5" "44+20_1_7_25|$P3" "44+12_1_5_18|$P4"; do
  tagm=${cfg%%|*}; pm=${cfg#*|}
  POTM=$(potfile $tagm "$pm") || continue
  for nuc in 3H 3He; do
    run ${TAG}_${nuc}_j5_p$tagm "nucleus = '$nuc', pot = 'FILE', potfile = '$POTM', t32 = .true., coulomb = .true., e1 = -8.0, e2 = -7.5, check_h = .true., j12max = 5, write_files = .false., full_wf = .false., $pm, $QREF"
  done
done
