# Running the programs by hand

`generateDens.py` runs the steps below and skips a step whose output exists and was made from the same inputs (`LOG.key` next to the log of the step). Its namelists and the log of every
step are in `{nucName}-output/work/<parameters>/`, so a step can be repeated by hand with the same input. The
programs of `faddeev/`, `hobasis/` and `directphi/` are started from the folders shown, and the paths in their
namelists are relative to these folders. The READMEs of the folders describe the inputs.

## A = 3

A = 3 (³He and ³H), from the top folder (`faddeev/` is compiled with the three-nucleon force of `tnf/`, see `BUILD`
in `generateDens.py`):

```
python3 nn/make_vnn.py --mesh nn/data/mesh_44_20_1_7_35.dat --lambda 450 --out nn/data/vnn_sms_n4lop_lam450.bin --ppset default
cd run; mkdir -p output; ../faddeev/fad3n_tnf inputs/sms450_3He_fit.nml      # bound state and wave function, run/output/
cd phi; python3 phi_io.py pack WFFILE OUT.h5 3He fit        # the wave function as a Φ₃ file
cd construct; GENDENS_WFDIR=DIR ./construct --energy 60 --angle 180 --Z 2 --N 1 --wfset fit --n 1 --n 2 --out OURS.bin   # Φ, ρ₁, ρ₂
python3 construct/write_densfiles.py OURS.bin TEMPLATE1N TEMPLATE2N OUTDIR   # files in the downloaded layout (top folder)
```

## A ≥ 4

Here ⁶Li (N_max = 10 is `ntot = 12` in the namelists). ⁴He differs in the namelists (`ma = 4, twoJ = 0`,
`ntot` = N_max) and in the environment of the last step (`NUCLEUS=4He NUC_A=4 NUC_Z=2 QDIR=1 ENERGY=133` and
`TEMPLATE`, see the head of `run_rho2.sh`). The three-nucleon SRG is the frequency-converted one, FC-SRG 32→16
([fc-srg/fc-srg.pdf](fc-srg/fc-srg.pdf)):

```
cd nn; python3 make_mesh.py 200 48 5 10 36 MESH; python3 make_vnn.py --mesh MESH --lambda 450 --out BARE
cd hobasis; ./vnn_avg BARE AVG 0.3333333333333333 0.3333333333333333 0.3333333333333333    # charge average
cd hobasis; ../srg/srg_nn AVG 1.88 EVOLVED UFILE 200 48 5 10 36      # NN SRG (12 min)
cd directphi; SRG_CUTS=large ./run_srg_om.sh 32 16 AVG output/om32-large-full full   # three-nucleon force and SRG at 32 MeV, whole space (55 min)
cd directphi; ./run_freqconv.sh output/om32-large-full 16 output/om16-from32-large 16 EVOLVED   # converted to ħω = 16 MeV (below 1 min)
cd directphi; ./phi3_solve solve.nml                                 # Φ₃ (9 s, 0.9 GB at N_max = 10)
cd directphi; ./phi3_dens dens12.nml                                 # Φ₂, Φ₁, ρ₂(q), ρ₁(q)
cd directphi; ./phi3_dens dens3nat.nml                               # ρ₃(q) between its natural states (1.4 GB; dens3.nml: all states, 29 GB)
cd directphi; OMEGA=16 SRGDIR=output/om16-from32-large UFILE=UFILE ./run_rho2.sh PREFIX 12 125 OUTDIR   # two-nucleon density file at 60 MeV, 125°
```

The second argument of `run_srg_om.sh` and the fourth of `run_freqconv.sh` are the threads. The namelists have
`omega = 16.0` and the converted folder as `srg1 = 'output/om16-from32-large/srg3_T1'` and
`srg3 = 'output/om16-from32-large/srg3_T3'`; those of `generateDens.py` are written this way. `run_rho2.sh` takes
the downloaded file of that energy and angle below `DENSITIES_ROOT` as its template.

The old set-up of ⁶Li, with the three-nucleon SRG evolved at ħω = 24 MeV itself (`--omega 24 --srg-direct`; also the
default of ⁴He), has one line in place of the two SRG lines, `omega = 24.0` and `output/om24` in the namelists, and
`run_rho2.sh` without `OMEGA` and `SRGDIR` (its defaults):

```
cd directphi; ./run_srg_om.sh 24 16                                        # three-nucleon force and SRG at ħω = 24 MeV (20 min)
```

`hobasis/` and `directphi/` link the OpenBLAS inside the numpy wheel. Their Makefiles find it through the
interpreter `PYTHON`; set `OBDIR` and `OBLIB` if it is somewhere else. `faddeev/` and `srg/` link `LAPACK_LIB` and
`BLAS_LIB`.

## Files for the three-nucleon kernels of DensityScattering

`3n-core`, `Compton.3n` and `Pion.3n` read two files in the format of `directphi/INTERFACE.md`:
`PREFIX_nat_states.bin` with the three-nucleon natural states (SRG transformation undone), written by
`directphi/rho3_export` (a step of `run_rho2.sh`), and `PREFIX_nat_rho3q.bin` with the moments of ρ₃(q) between them,
written by `phi3_dens` with `dens3nat.nml`. The `&run` namelist of the kernel takes them as `states` and `rho3q`,
together with the energy and the angle. One pair of files is valid for all kinematics. At N_max = 10 it has 1.4 GB (at
ħω = 24 MeV 1.2 GB, and 2.6 GB with `--all-natural`); file it with `file_generated.py raw … 6Li 3 store`.

The Φ files and the moment files `*_rhoq_n<n>.bin` are not read by DensityScattering. They are what the density
files for new kinematics are made from.

With FC-SRG the states file is of version 2 of `directphi/INTERFACE.md`: the states are written in the oscillator
basis of the source energy (32 MeV), and the header gives the ħω of the density as well. The reader of `3n-core`
accepts version 1 only and stops at such a file.
