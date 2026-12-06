#!/bin/bash
# run_compton2n.sh NTOT [file]: two-body Compton amplitudes of 6Li at 60 MeV, Odelta2, on the filed two-nucleon
# densities '...dens-generated-back3N-...setNtotmax<NTOT>omegaH24...' (ten angles), with the settings of the stored
# results (j12max 2, radial points 14 + 2 up to 1.1 / 5.0 / 15.0 fm^-1, 50 Lebedev-Laikov directions).
# One thread per angle, all angles at once.  Run folders: output/compton60/twobody-N<NTOT>/rO2-<angle>/.
# An angle without a filed density is skipped, and so is one that was started before (file 'started' in its folder),
# so the script can be called again when more densities are filed.
# With the second argument 'file' the results are filed (../file_generated.py result, generated-back3N).
#   MANTLE: checkout of DensityScattering (default: next to this repository); executable
#   $MANTLE/Compton.2n/twobodyvia2Ndensity.Compton, whose kernel revision goes into the name of the result.
set -e
cd "$(dirname "$0")"
HERE=$PWD
[ -f ../local.env ] && . ../local.env
PY=${PYTHON:-python3}
MANTLE=${MANTLE:-$(cd ../../DensityScattering && pwd)}
EXE=$MANTLE/Compton.2n/twobodyvia2Ndensity.Compton
NT=$(printf "%02d" "$1")
DL=${DENSITIES_ROOT:-$(cd -P ../.. && pwd)}/densities-6Li/2Ndensities/60MeV/generated-back3N
W=$HERE/output/compton60/twobody-N$NT
REV=$($EXE --kernel)
[ "$REV" = dev ] && { echo "kernel revision 'dev': commit and rebuild the kernel first"; exit 1; }
mkdir -p "$W"
export OMP_NUM_THREADS=1
for TH in 1 40 55 75 90 110 125 145 159 180; do
  T3=$(printf "%03d" $TH)
  DENS=$(ls $DL/twobody-6Li.060MeV-${T3}deg.dens-generated-back3N-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax${NT}omegaH24.denshash=*.v2.0.h5 2>/dev/null || true)
  [ -z "$DENS" ] && { echo "theta $TH deg: no filed density, skipped"; continue; }
  NAME=$(PYTHONPATH=$MANTLE/tools/package $PY -c "
import sys, runfolderTwobody as r
print(r.generate2BodOutputName(sys.argv[1], Odelta=2, j12max=2, kernel=sys.argv[2]))" "$(basename "$DENS")" "$REV")
  D=$W/rO2-$T3
  [ -e $D/started ] && continue          # running or done (remove the folder to run the angle again)
  mkdir -p $D
  cp $MANTLE/Compton.2n/amplitudes.dat $MANTLE/Compton.2n/book-para.dat $MANTLE/Compton.2n/parallel.dat $MANTLE/Compton.2n/rmeshpoints.dat $D/
  cat > $D/in.dat <<EOT
60 60 10                   omegaLow, omegaHigh, omegaStep
$TH $TH 15                             thetaLow, thetaHigh, thetaStep
../$NAME
'$DENS'
cm_ymmetry_verbos                     frame, symmetry, verbosity of STDOUT
Odelta2_j12max=2 		    Calctype, maximal total ang mom in (12) subsystem
14 2 		    		    NP12A, NP12B
1.1 5.0 15.0 			    P12A, P12B, P12C
2 50     			    AngularType12,(Nordth12 OR Nanggrid12),Nthbins12,Nordphi12,Nphibins12
COMMENTS:_v2.0
EOT
  echo "$NAME" > $D/name.txt
  touch $D/started
  ( cd $D; /usr/bin/time -f "rO2-$T3 %e s" $EXE in.dat > log.txt 2>&1; tail -1 log.txt ) &
done
wait
if [ "$2" = file ]; then
  for D in $W/rO2-*/; do
    NAME=$(cat $D/name.txt)
    [ -s "$W/$NAME" ] || { echo "$D: no output"; continue; }
    $PY -I ../file_generated.py result "$W/$NAME" 6Li 2 60 generated-back3N --log $D/log.txt --input $D/in.dat \
      --note "directphi/run_compton2n.sh: Compton.2n Odelta2 on the generated back3N density, Ntotmax $NT, hbar omega 24"
  done
fi
