#!/bin/bash
# all tests and timings of README.md (logs in output/logs); run from the folder exchange
export OMP_NUM_THREADS=12
T="/usr/bin/time -f %e_s_wall_%M_kB_maxRSS"
L=output/logs
for n in 2 4; do $T ./x_test $n cross > $L/cross_N$n.log 2>&1; done
$T ./x_test 6 dense > $L/dense_N6.log 2>&1
for n in 6 8 10 12; do $T ./x_test $n time 3 > $L/time_N$n.log 2>&1; done
for n in 8 10 12; do $T ./x_test $n time 1 0 > $L/time_nokeep_N$n.log 2>&1; done
$T ./x_test 8 phi ../../inductiveN/output/li6_om24_Nmax6q_phi.bin > $L/phi_N8.log 2>&1
$T ./x_test 10 phi ../../inductiveN/output/li6_om24_Nmax8q_phi.bin > $L/phi_N10.log 2>&1
python3 -I checks/geometry.py > $L/geometry.log 2>&1
echo finished
