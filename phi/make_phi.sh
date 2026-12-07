#!/bin/bash
# Writes the amplitudes of 3He and 3H for the wave functions ../run/output/sms450_<nuc>_<set>_full.wf:
#   Phi3_sms450_<nuc>_<set>.h5   Phi_3 = psi_alpha3(p12, p3), all 62 channels with j12 <= 5 (both sets)
#   Phi2_sms450_<nuc>_<set>.bin  Phi_2(p12 alpha_2 | p3 vector, ms3) = Phi_1(ms3 mt3 | p3 vector; p12 alpha_2) on a grid
# usage: ./make_phi.sh [sets, default "fit pub"]
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-12}
[ -f ../local.env ] && . ../local.env
PY=${PYTHON:-python3}
for set in ${1:-fit pub}; do
  for nuc in 3He 3H; do
    wf=../run/output/sms450_${nuc}_${set}_full.wf
    $PY phi_io.py pack $wf Phi3_sms450_${nuc}_${set}.h5 $nuc $set || exit 1
    cat > phi2_${nuc}_${set}.nml <<EOT
&dens
 wffile = '$wf', outfile = 'phi2_${nuc}_${set}_dens.bin', phifile = 'Phi2_sms450_${nuc}_${set}.bin',
 omega_fm = 0.0, theta_rad = 0.0, jdens = 99, np3a = 20, np3b = 6, p3a = 1.0, p3b = 4.0, p3c = 10.0, nth = 8, nph = 16,
 write_rho2 = .false., rho2_diag = .false.
/
EOT
    ../dens/he3dens phi2_${nuc}_${set}.nml > phi2_${nuc}_${set}.log 2>&1 || { echo "he3dens failed for $nuc $set"; exit 1; }
    grep -E "alpha_2|norm of Phi_2" phi2_${nuc}_${set}.log | cut -c1-120
  done
done
ls -la --time-style=+%H:%M Phi*
