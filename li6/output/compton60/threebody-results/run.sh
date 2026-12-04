# Run in the folder that holds the inputs compton3N-*.nml.  MANTLE = checkout of DensityScattering.
B=${MANTLE:?set MANTLE to the checkout of DensityScattering}/Compton.threebody/threebodyvia3Ndensity.Compton.kc2
for f in compton3N-*.nml; do n=${f%.nml}; [ -s $n.dat ] && continue; /usr/bin/time -f "$n %e s" $B $f > $n.out 2>&1; tail -1 $n.out; done
