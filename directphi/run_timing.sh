#!/bin/bash
# run_timing.sh NTOT [THETA]: the 6Li chain of this folder from nothing at N <= NTOT (N_max = NTOT - 2), every
# step timed with /usr/bin/time (wall time, peak memory), for the table of ../README.md:
#
#   1. phi3_solve   level-4 tables (in a fresh folder), Phi_3
#   2. phi3_dens    Phi_2 = S^T Phi_3, rho_2(q); Phi_1 = S^T Phi_2 (product spectators), rho_1(q)
#   3. phi3_dens    rho_3(q) (stream)
#   4. run_rho2.sh  natural states of rho_3 with the SRG transformation undone (rho3_export) and the two-nucleon
#                   density file at 60 MeV, THETA (default 125)
#
# Folder output/timing-N<NTOT>/: logs, times.txt (step, wall s, peak kB) and sizes.txt (file, bytes).  At the end
# the large files are deleted (tables, moments of rho_3(q), natural states and rho_3(q) between them); the small ones
# (Phi_n, moments of rho_1(q), rho_2(q), the HDF5 file) and the logs stay.  KEEP=1 keeps everything.
# Threads: OMP_NUM_THREADS (default 16).  The three-nucleon blocks are those of output/cfp (the SRG files).
set -e
cd "$(dirname "$0")"
NT=$1; TH=${2:-125}
[ -n "$NT" ] || { echo "usage: run_timing.sh NTOT [THETA]"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
D=output/timing-N$NT
rm -rf $D; mkdir -p $D/tower
NML="ma=6, twoJ=2, par=0, twoT=0, ntot=$NT, omega=24.0, wcoul=0.3333333333333333,
 fpot='../he4/output/vnn_sms450_fine_4He_srg1.88.bin', srg1='output/om24/srg3_T1', srg3='output/om24/srg3_T3',
 cfpdir='output/cfp', towerdir='$D/tower'"
cat > $D/solve.nml <<EOF
&run $NML, out='$D/li6', mode='lanczos', nlanc=400, tol=1.0e-7 /
EOF
cat > $D/dens12.nml <<EOF
&run $NML, twoMT=0, phi='$D/li6_phi.bin', out='$D/li6', qmom=.false., pair=.true., single=.true. /
EOF
cat > $D/dens3.nml <<EOF
&run $NML, twoMT=0, phi='$D/li6_phi.bin', out='$D/li6', qmom=.true., stream=.true. /
EOF
: > $D/times.txt
step() {   # step NAME COMMAND...
  local name=$1; shift
  /usr/bin/time -f "%e %M" -o $D/time_$name.txt "$@" > $D/$name.log 2>&1 || { tail -5 $D/$name.log; exit 1; }
  echo "$name $(cat $D/time_$name.txt)" >> $D/times.txt; rm $D/time_$name.txt
  echo "$name: $(tail -1 $D/times.txt)"
}
step solve ./phi3_solve $D/solve.nml
step dens12 ./phi3_dens $D/dens12.nml
step dens3 ./phi3_dens $D/dens3.nml
step rho2file ./run_rho2.sh $D/li6 $NT $TH $D/c60
: > $D/sizes.txt
for f in $D/li6_* $D/c60/*.h5; do echo "$(basename $f) $(stat -c %s $f)" >> $D/sizes.txt; done
echo "tables $(du -sb $D/tower | cut -f1)" >> $D/sizes.txt
cat $D/sizes.txt
if [ "${KEEP:-0}" != 1 ]; then
  rm -rf $D/tower $D/li6_rhoq_n3.bin $D/li6_nat_rho3q.bin $D/li6_nat_rho3.bin $D/li6_nat_states.bin $D/li6_rho.bin
fi
