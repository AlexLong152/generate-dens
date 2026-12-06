#!/bin/bash
# compare.sh old|new N TAG [THREADS]: one timed run of the same 6Li calculation (J = 1+, T = 0, omega 24 MeV, N <= N)
#   old: ../inductiveN/nucl_rho with input/cmp_old_N<N>.nml (tables of 4, 5, 6 nucleons, Hamiltonian, wave function, chain)
#   new: ./phi3_solve    with input/cmp_new_N<N>.nml (tables of 2, 3, 4 nucleons, Lanczos for Phi_3)
# Log with the output of /usr/bin/time -v: output/compare/<old|new>_N<N>_<TAG>.log.  Runs are made one after the other.
# The run is stopped when less than 1.5 GB of memory is left on the machine.
here=$(cd "$(dirname "$0")" && pwd)
which=$1; n=$2; tag=$3; export OMP_NUM_THREADS=${4:-16}
log=$here/output/compare/${which}_N${n}_${tag}.log
if [ "$which" = old ]; then cd "$here/../inductiveN"; exe=./nucl_rho; else cd "$here"; exe=./phi3_solve; fi
/usr/bin/time -v $exe "$here/input/cmp_${which}_N${n}.nml" > "$log" 2>&1 &
tpid=$!
while kill -0 $tpid 2>/dev/null; do
  avail=$(awk '/MemAvailable/ {print $2}' /proc/meminfo)
  if [ "$avail" -lt 1572864 ]; then
    echo "compare.sh: less than 1.5 GB left, run stopped" >> "$log"; pkill -P $tpid; kill $tpid
  fi
  sleep 1
done
wait $tpid
grep -E "Elapsed|Maximum resident|Exit status|stopped" "$log"
