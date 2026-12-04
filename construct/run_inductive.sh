#!/bin/bash
# gen. classic and gen. inductive densities of 3He at the kinematics stored in the downloaded "132 MeV, 60 deg" files
# (131.857 MeV, 59.98 deg), written as ours.bin files (layout of he3dens) for ../dens/deviation.py and
# write_densfiles.py.
#   ./run_inductive.sh [DIR] [options passed on to construct, e.g. --save]
# DIR: where the files go (DIR/gen-classic/ours.bin, ...); default: output/3He-132MeV-060deg in this folder. The
# reaction tests (inductiveN/test-densGeneration, a separate project) use their dens/3He-132MeV-060deg.
#   gen-classic        eq. (uncoupled): one array, pair (1,2) and nucleon 3         (read from the store if present)
#   gen-inductive      successor step C(Phi_1, Phi_1) with the pair states of the same wave function (j12 <= 5)
#   gen-inductive-j10  the same with the pair states up to j12 = 10 (wave function sms450_3He_fitj10_full.wf)
HERE="$(cd "$(dirname "$0")" && pwd)"
C=$HERE/construct
K=$HERE/output/3He-132MeV-060deg
if [ $# -gt 0 ] && [ "${1#--}" = "$1" ]; then K=$1; shift; fi
A="--energy 131.8570188509 --angle 59.9799999802 --Z 2 --N 1 --n 1 --n 2"
mkdir -p $K/gen-classic $K/gen-inductive $K/gen-inductive-j10
/usr/bin/time -f "%e s" $C $A --out $K/gen-classic/ours.bin > $K/construct-gen-classic.log 2>&1
/usr/bin/time -f "%e s" $C $A --inductive "$@" --out $K/gen-inductive/ours.bin > $K/construct-gen-inductive.log 2>&1
/usr/bin/time -f "%e s" $C $A --inductive --wfset fitj10 "$@" --out $K/gen-inductive-j10/ours.bin > $K/construct-gen-inductive-j10.log 2>&1
tail -n 3 $K/construct-gen-*.log
