#!/bin/bash
# Runs the test programs and keeps their output, each with its command line, in logs/.
#   ./run_tests.sh            the short tests (about 5 minutes on 12 threads)
#   ./run_tests.sh long       in addition the long ones (about 1.5 hours on 12 threads) and the driver on the
#                             wave-function files of ../faddeev/output, if they exist
# Threads: NT (default 12). Some of the logs kept in logs/ were written with NT = 4 or 8 while other runs were
# going on (first line of each log).
set -u
cd "$(dirname "$0")"
NT=${NT:-12}
[ -f ../local.env ] && . ../local.env
PY=${PYTHON:-python3}
make >/dev/null || exit 1
mkdir -p logs
run() {   # run <log name> <program> [arguments]
  local log=$1; shift
  ( cd logs
    echo "# command (in logs/): OMP_NUM_THREADS=$NT ../bin/$*"
    echo "# date: $(date -Is)"
    OMP_NUM_THREADS=$NT ../bin/"$@" ) > logs/$log 2>&1
  echo "$log: exit $?"
}
run test_radial.log test_radial                              # radial functions, Bessel functions
run test_me_nth14.log test_me 14                             # matrix elements against Eq. (1); operator identities
run test_pw.log test_pw                                      # model wave function: partial waves, accuracy, timing
run test_sym.log test_sym                                    # symmetries
run test_limits.log test_limits                              # large cutoff, closed forms
run driver_model_3He.log tnf_driver model_3He.bin            # driver on the file written by test_pw
if [ "${1:-}" = long ]; then
  run test_me_nth14_rmax30.log test_me 14 450 1 48 0 30 21   # the same with r <= 30 fm, R <= 21 fm
  run test_me_nth20_rmax30.log test_me 20 450 1 48 0 30 21   # finer direct evaluation
  run test_me_lam900.log test_me 14 900 2 96 1               # Lambda = 900 MeV, finer coordinate meshes
  run test_me_cutoff_series.log test_me 10 450 1 48 2        # Eq. (1) for Lambda -> infinity
  run test_mc.log test_mc 480 1000000 12345                  # Monte Carlo, 4.8e8 points
  run test_mc_seed2026.log test_mc 480 1000000 2026          # second sample
  run test_mc_seed777.log test_mc 480 1000000 777            # third sample
  { echo "# command (in tnf/): $PY combine_mc.py logs/test_mc.log logs/test_mc_seed2026.log logs/test_mc_seed777.log"
    echo "# date: $(date -Is)"
    $PY combine_mc.py logs/test_mc.log logs/test_mc_seed2026.log logs/test_mc_seed777.log
  } > logs/test_mc_combined.log 2>&1
  # wave functions of the Faddeev solver (SPEC Sec. 4)
  O=$(cd ../faddeev/output 2>/dev/null && pwd)
  for nuc in 3He 3H; do
    [ -f "$O/tnf_smoke_sms450_${nuc}_j5_full.wf" ] && run driver_sms450_${nuc}_with3NF.log tnf_driver $O/tnf_smoke_sms450_${nuc}_j5_full.wf
    [ -f "$O/sms450_${nuc}_j5_full.wf" ] && run driver_sms450_${nuc}_NNonly.log tnf_driver $O/sms450_${nuc}_j5_full.wf
    [ -f "$O/sms500_${nuc}_j5_full.wf" ] && run driver_sms500_${nuc}_NNonly.log tnf_driver $O/sms500_${nuc}_j5_full.wf lambda=500
  done
fi
