#!/bin/bash
# run_timing.sh NTOT: 4He (J = 0+, T = 0) at N <= NTOT (= N_max) on this route, timed, for the table of ../README.md.
# Hamiltonian and SRG files of the 6Li runs (hbar omega = 24 MeV, ../directphi/output/om24), tables in a fresh folder.
# nucl_rho prints the time since its start after every stage (tables, Hamiltonian, Phi_1, rho_1(q), Phi_2, ...).
# Folder output/timing-he4-N<NTOT>/: he4.log, times.txt, sizes.txt; the tables and the moments of rho_3(q) are
# deleted at the end unless KEEP=1.  Threads: OMP_NUM_THREADS (default 16).
set -e
cd "$(dirname "$0")"
NT=$1
[ -n "$NT" ] || { echo "usage: run_timing.sh NTOT"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
D=output/timing-he4-N$NT
rm -rf $D; mkdir -p $D
cat > $D/he4.nml <<EOF
&run ma=4, twoJ=0, par=0, twoT=0, twoMT=0, ntot=$NT, nact=3, omega=24.0, wcoul=0.3333333333333333,
 fpot='../he4/output/vnn_sms450_fine_4He_srg1.88.bin',
 srg1='../directphi/output/om24/srg3_T1', srg3='../directphi/output/om24/srg3_T3',
 out='$D/he4', towerdir='$D/tower', qmom=.true. /
EOF
/usr/bin/time -f "nucl_rho %e %M" -o $D/times.txt ./nucl_rho $D/he4.nml > $D/he4.log 2>&1 || { tail -5 $D/he4.log; exit 1; }
grep -E "level|basis|Hamiltonian|state 1|Phi_|\(q\)|q = 0\) against|total time" $D/he4.log
cat $D/times.txt
: > $D/sizes.txt
for f in $D/he4_*; do echo "$(basename $f) $(stat -c %s $f)" >> $D/sizes.txt; done
echo "tables $(du -sb $D/tower | cut -f1)" >> $D/sizes.txt
cat $D/sizes.txt
[ "${KEEP:-0}" = 1 ] || rm -rf $D/tower $D/he4_rhoq_n3.bin
