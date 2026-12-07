#!/bin/bash
# Bound states of 3He and 3H for the Hamiltonian of the downloaded densities (SMS N4LO+ 450 MeV, N2LO 3NF, pp Coulomb)
# and their full wave functions in all 62 channels with j12 <= 5.
#   set "pub": constants as published (c_E = -0.38595)
#   set "fit": c_E = -0.384809, chosen so that E(3He) equals the value of the density index, -7.7396739 MeV
# Solver: ../faddeev/fad3n_tnf (linked with ../tnf/src/tnf_mod.f90); potential: ../nn/data/vnn_sms_n4lop_lam450.bin
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-12}
POT=../nn/data/vnn_sms_n4lop_lam450.bin
md5sum ../faddeev/fad3n_tnf ../tnf/src/tnf_mod.f90 ../faddeev/build_tnf/snapshot/tnf_mod.f90 $POT > logs/production_md5.txt
for set in pub fit; do
  ce=-0.38595; [ $set = fit ] && ce=-0.384809
  for nuc in 3He 3H; do
    n=sms450_${nuc}_${set}
    cat > inputs/$n.nml <<EOT
&input
  nucleus = '$nuc', pot = 'FILE', potfile = '$POT', t32 = .true., coulomb = .true.,
  e1 = -8.0, e2 = -7.5, check_h = .true., check3d = 20, write_files = .true., full_wf = .true., lsumout = 99,
  prefix = 'output/$n',
  np1 = 44, np2 = 20, pa = 1.0, pb = 7.0, pc = 35.0, nq1 = 52, nq2 = 12, qa = 1.0, qb = 5.0, qc = 18.0, nx = 24,
  j12max = 5,
  tnf = .true., tnf_lambda = 450.0, tnf_c1 = -1.23, tnf_c3 = -4.65, tnf_c4 = 3.28, tnf_cd = 0.8918, tnf_ce = $ce
/
EOT
    ../faddeev/fad3n_tnf inputs/$n.nml > logs/$n.log 2>&1
    echo "$n: exit $?  $(grep -E '^ E =' logs/$n.log | cut -c1-28)"
  done
done
