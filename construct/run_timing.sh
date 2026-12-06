#!/bin/bash
# run_timing.sh: the 3He chain of the momentum-space route, every step timed (/usr/bin/time: wall time, peak memory),
# for the table of ../README.md.  Kinematics of the downloaded "132 MeV, 60 deg" files (131.857 MeV, 59.98 deg).
#
#   1. faddeev    ../faddeev/fad3n_tnf with the production input of ../run (set 'fit'): the wave function (= Phi_3)
#   2. construct  ./construct --n 1 --n 2 --save --fresh: the array Phi_1 = Phi_2 of eq. (uncoupled) at this q, rho_1,
#                 rho_2, all written to the store (construct.log gives the time of each part)
#   3. files      write_densfiles.py: rho_1 and rho_2 in the layout of the downloaded files
#
# Step 2 reads the production wave function ../run/output/sms450_3He_fit_full.wf; step 1 solves the same
# bound state again into output/timing-3He/ (its log gives the energy for comparison).  Folder output/timing-3He/:
# logs, times.txt, sizes.txt; the store (Phi and rho_2, several GB) and ours.bin are deleted at the end unless KEEP=1.
# Threads: OMP_NUM_THREADS (default 16).
set -e
cd "$(dirname "$0")"
[ -f ../local.env ] && . ../local.env
PY=${PYTHON:-python3}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
D=output/timing-3He
rm -rf $D; mkdir -p $D/store
A="--energy 131.8570188509 --angle 59.9799999802 --Z 2 --N 1 --store $D/store"
DL=${DENSITIES_ROOT:-$(cd -P ../.. && pwd)}/densities-3He
F1=$(ls $DL/1Ndensities/132MeV/60deg/onebody-3He.132MeV-060deg.dens-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG0.000setNtotmax00omegaH00.denshash=*.h5 | head -1)
F2=$(ls $DL/2Ndensities/132MeV/60deg/twobody-3He.132MeV-060deg.dens-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG0.000setNtotmax00omegaH00.denshash=*.h5 | head -1)
sed "s|prefix = 'output/sms450_3He_fit'|prefix = '../construct/$D/sms450_3He_fit'|" ../run/inputs/sms450_3He_fit.nml > $D/faddeev.nml
grep -q "construct/$D" $D/faddeev.nml || { echo "prefix not replaced in $D/faddeev.nml"; exit 1; }
: > $D/times.txt
step() {   # step NAME COMMAND...
  local name=$1; shift
  /usr/bin/time -f "%e %M" -o $D/time_$name.txt "$@" > $D/$name.log 2>&1 || { tail -5 $D/$name.log; exit 1; }
  echo "$name $(cat $D/time_$name.txt)" >> $D/times.txt; rm $D/time_$name.txt
  echo "$name: $(tail -1 $D/times.txt)"
}
# the Faddeev input refers to files relative to ../run
( cd ../run && /usr/bin/time -f "%e %M" -o ../construct/$D/time_faddeev.txt ../faddeev/fad3n_tnf ../construct/$D/faddeev.nml \
    > ../construct/$D/faddeev.log 2>&1 ) || { tail -5 $D/faddeev.log; exit 1; }
echo "faddeev $(cat $D/time_faddeev.txt)" >> $D/times.txt; rm $D/time_faddeev.txt; echo "faddeev: $(tail -1 $D/times.txt)"
step construct ./construct $A --n 1 --n 2 --fresh --save --out $D/ours.bin
grep -E "computed in" $D/construct.log
step files $PY -I write_densfiles.py $D/ours.bin "$F1" "$F2" $D/files
: > $D/sizes.txt
for f in $D/sms450_3He_fit_full.wf $D/store/phi/* $D/store/rho/* $D/ours.bin $D/files/*; do
  echo "$(basename $f) $(stat -c %s $f)" >> $D/sizes.txt
done
echo "downloaded-1N $(stat -c %s "$F1")" >> $D/sizes.txt; echo "downloaded-2N $(stat -c %s "$F2")" >> $D/sizes.txt
cat $D/sizes.txt
[ "${KEEP:-0}" = 1 ] || rm -rf $D/store $D/ours.bin
