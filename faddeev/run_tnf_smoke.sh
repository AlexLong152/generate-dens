#!/bin/bash
# Smoke test of the three-nucleon-force hook with the module of ../tnf (not part of the validation of the solver):
# 3He and 3H with the SMS N4LO+ potential file (written by ./run_sms.sh) and the N2LO three-nucleon force of SPEC.md.
#   ./run_tnf_smoke.sh [snapshot]
# Without argument the copy build_tnf/snapshot/tnf_mod.f90 is used (taken from ../tnf/src/tnf_mod.f90 at the time
# given in build_tnf/snapshot/timestamp.txt); with the argument "snapshot" a new copy is taken first.
# Inputs: inputs/tnf_smoke/*.nml, logs: logs/tnf_smoke_*.log
set -u
cd "$(dirname "$0")"
export OMP_NUM_THREADS=12
SRC=../tnf/src/tnf_mod.f90
mkdir -p build_tnf/snapshot logs
if [ "${1:-}" = snapshot ] || [ ! -f build_tnf/snapshot/tnf_mod.f90 ]; then
  cp "$SRC" build_tnf/snapshot/tnf_mod.f90
  ls -la --time-style=full-iso "$SRC" | awk '{print $6, $7}' > build_tnf/snapshot/timestamp.txt
fi
make OBJ_DIR=build_tnf SUFFIX=_tnf TNF_SRC=build_tnf/snapshot/tnf_mod.f90 fad3n_tnf >/dev/null || exit 1
for f in inputs/tnf_smoke/*.nml; do
  n=$(basename $f .nml); n=tnf_smoke_${n%_tnf*}${n#*_tnf}
  ./fad3n_tnf $f > logs/$n.log 2>&1
  printf '%-36s %s  %s\n' "$n" "$(grep -E '^ E =' logs/$n.log | sed -e 's/(eta.*//')" "$(grep 'V_3N' logs/$n.log | sed -e 's/.*Psi>//')"
done
