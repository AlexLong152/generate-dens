# generate-dens

Bound states of ³H, ³He, ⁴He and ⁶Li from chiral interactions, and the transition densities and amplitudes Φ that
follow from them.

Reaction calculations on light nuclei in the density formalism [5, 6] see the nucleus only through a set of one-
and two-nucleon transition densities. Normally these are downloaded as finished files, computed elsewhere from
Faddeev or no-core shell model wave functions. The codes here compute them again from the Hamiltonian: the
semilocal momentum-space (SMS) chiral NN potential at N⁴LO⁺ [1], the N²LO three-nucleon force [2] and the Coulomb
force between the protons, all at Λ = 450 MeV. There were two reasons to do this. One is an independent check of
the downloaded files. The other is that we need the amplitudes Φ_n themselves, for things the files do not
contain, above all densities with three active nucleons.

Each folder has its own README with the method, the tests and the numbers. This file is the overview;
`VALIDATION.md` has the full comparison for ³He and ³H, and `SPEC.md` the conventions (basis, units, file
formats) that the parts share. The method of the direct route is written up in `directphi.pdf` (source
`directphi.tex`); `inductiveApproach/` keeps the description of the earlier, inductive method.

To start: `python3 generateDens.py` (section Quick start below).

## Two routes to Φ_n

Φ_n is the state of the nucleus written with n active nucleons and A − n spectators; the density ρ_n is its square
summed over the spectators. There are two ways to calculate it.

- **Direct (`directphi/`), the standard route since December 2026.** The ground state is found as the lowest
  eigenvector of an eigenvalue problem for Φ_n itself. The Hamiltonian is a sum over the sets of n nucleons, and a
  projector built from the step Φ_n → Φ_{n+1} enforces the antisymmetry between active nucleons and spectators.
  Only the antisymmetric states of up to n + 1 nucleons and of the spectators are needed; the basis and the
  Hamiltonian of all A nucleons are never built.
- **Inductive (`inductiveN/`), the route used before.** The wave function of all A nucleons is calculated first, in
  the antisymmetric basis of A nucleons. Φ₁ follows from it, and Φ₂ and Φ₃ by successor steps. The cost is that of
  the tables and the Hamiltonian of A nucleons.

For ⁶Li with n = 3 at N_max = 8 the direct route takes 41 s and 1.8 GB, the inductive one 19.5 min and 54 GB.
Energy, Φ₃ and the densities agree to 3e-10 or better. The direct route has reached N_max = 12; the inductive one
stops at 8.

| | direct | inductive |
|---|---|---|
| nuclei | ground state, A = 5, 6, 7 (densities for A = 6); run for ⁶Li (J = 1⁺, T = 0) | any A ≥ 3, J, T; run for ³H, ³He, ⁴He, ⁶Li |
| Φ₃, ρ₃(q) | yes | yes |
| Φ₂, ρ₂(q) | yes, Φ₂ from Φ₃ by the transposed step | yes |
| Φ₁, ρ₁(q) | yes, Φ₁ = SᵀΦ₂ with the five spectators in a product basis (no table of five nucleons) | yes |
| largest N_max for ⁶Li | 12 | 8 |

`inductiveN/` is kept as the reference that the direct route is tested against, and for A ≤ 4, where the basis of
all A nucleons is small.
What both routes use (tables of antisymmetric states, the three-nucleon Hamiltonian, the step, the densities,
the export of the natural states, the three-nucleon SRG) is in `directphi/`, and `inductiveN/` compiles it from
there. The codes for ³He, ³H and ⁴He below start from the wave function as well; for A ≤ 4 that costs little, and
they are unchanged. The successor step in momentum space is `dens/src/successor.f90` (`construct --inductive`).

## Cost of Φ_n and ρ_n (6 Dec 2026)

Wall times with 16 threads on this computer (32 cores, 62 GB), every chain from nothing: `construct/run_timing.sh`,
`inductiveN/run_timing.sh 10`, `directphi/run_timing.sh 12` (logs, `times.txt`, `sizes.txt` in their
`output/timing-*`).

How to read the columns:
- Φ_n: the time of the step that makes Φ_n, and the size of its file.
- Φ_n → ρ_n: the time of ρ_n from Φ_n; the total time from nothing along the shortest path; the size of ρ_n.
- For ⁴He and ⁶Li, ρ_n is the file of q-independent moments. It holds every momentum transfer:
  ρ_n(q) = e^(−Y) s^L Σ_p Y^p C_p, exactly.
- For ³He it is the density at one kinematic point, the only form the momentum-space route has.

**³He**, momentum space (Faddeev, 62 channels with j12 ≤ 5, set `fit`, E = −7.7396737 MeV); kinematics 131.857 MeV,
59.98° (q = 0.668 fm⁻¹), 110 directions of p⃗₃:

| n | Φ_n: time, file | Φ_n → ρ_n: time | total | ρ_n |
|---|---|---|---|---|
| 1 | 0.5 s from the wave function; 6.4 GB (one array Φ₁ = Φ₂ at this q, eq. (uncoupled)) | 2.0 s | 8.0 s | 5.9 kB (downloaded layout: 7 kB) |
| 2 | the same array | 137.5 s | 143.5 s | 4.3 GB (store, float64); downloaded layout 131 MB (the downloaded file: 138 MB) |
| 3 | 5.5 s (Faddeev solve; Φ₃ is the wave function); 1.8 MB | none: ρ₃ = \|Ψ⟩⟨Ψ\| | 5.5 s | the wave function |

**⁴He**, N_max 10, ħω = 24 MeV, the route through the wave function (`inductiveN/nucl_rho`; 384 states,
E = −28.0966 MeV):

| n | Φ_n: time, file | Φ_n → ρ_n: time | total | ρ_n |
|---|---|---|---|---|
| 1 | 0.3 s (tables 0.1 s, Hamiltonian and its lowest state 0.2 s; Φ₁ itself < 0.05 s); 14 kB | < 0.05 s | 0.3 s | 0.2 kB |
| 2 | < 0.05 s; 73 kB | 0.1 s | 0.4 s | 0.53 MB |
| 3 | < 0.05 s; 14 kB | 0.1 s | 0.5 s | 451 MB |

The whole program takes 0.7 s and 0.5 GB.

**⁶Li**, N_max 10 (N ≤ 12), ħω = 24 MeV, the direct route (`directphi/`; E = −28.8506 MeV, 976 337 amplitudes in Φ₃):

| n | Φ_n: time, file | Φ_n → ρ_n: time | total | ρ_n |
|---|---|---|---|---|
| 3 | 160 s, of which tables of levels 2–4 64 s (4.3 GB on disk) and Lanczos 93 s; 8.4 MB | 118 s | 279 s | 29.3 GB (basis of the tower); between the natural states with the SRG transformation undone: 2.6 GB (+22 s) |
| 2 | 1.3 s (Φ₂ = SᵀΦ₃); 6.3 MB | 24 s | 187 s | 12 MB |
| 1 | 0.1 s (Φ₁ = SᵀΦ₂); 11.7 MB | 0.1 s | 164 s | 0.7 kB |

Peak memory: 5.5 GB for Φ₃, 4.6 GB for Φ₂ and ρ₂, and 2.9 GB for ρ₃(q), which is written channel by channel. At
N_max 8 (N ≤ 10, the size used for tests), the same steps take:
- tables 7 s; Φ₃ 13 s (2.3 MB);
- Φ₂ 0.2 s (1.7 MB) and ρ₂(q) 5.5 s (4.8 MB);
- Φ₁ < 0.1 s (3.1 MB) and ρ₁(q) 0.1 s;
- ρ₃(q) 26 s (5.1 GB); natural states 5 s (0.54 GB).

**One kinematic point**, the two-nucleon density file in the layout of the downloaded ones:
- ⁶Li at 60 MeV, 125°, with the SRG transformation undone at the three-nucleon level (`directphi/run_rho2.sh`): 67 s
  per angle at N_max 10 and 46 s at N_max 8, almost all in `rho2_from3`. The result is 10 MB.
- ³He: the ρ₂ row above, 138 s per point.

Since 6 Dec 2026 these files store RHO as the downloaded files do: float32 with the ZFP filter at fixed accuracy
1e-8. Before, they used float64 with gzip. The ⁶Li file shrinks from 41 MB to 10 MB (the downloaded one: 9.6 MB),
and the stored values change by at most 2.3e-7 of 5.4. `he4/tools/write_2N_h5.py` and `construct/write_densfiles.py`
keep the old form with the argument `exact`. The files filed before keep their form, because their hashes are in the
names of the results computed from them.

### What is computed once

- **Across n.** Only Φ₃ is solved for. Φ₂ = SᵀΦ₃ and Φ₁ = SᵀΦ₂ hold exactly for the ground state (Q Φ = Φ), and each
  is one transposed step: 1.3 s and 0.1 s at N_max 10. Every ρ_n is bilinear in its Φ_n. The Φ₃ file (8 MB) is
  therefore enough to make all densities again (`directphi/phi3_dens`). The moments of ρ₃(q) in the basis of the
  tower (29 GB, 2 min) need not be kept.
- **Across kinematics, oscillator routes (⁴He, ⁶Li).** Nothing up to the moments depends on the photon energy or the
  angle: not Φ_n, not the moments of ρ_n(q), and not the natural states of ρ₃ with ρ₃(q) between them (made once in
  22 s). The kinematics enters only in the last step, which evaluates the moments at q and projects onto the
  momentum mesh of the file: 67 s per angle at N_max 10.
- **Across kinematics, momentum space (³He, ³H).** Φ is the wave function at the shifted momenta p⃗₃ + s q⃗, so
  Φ, ρ₁ and ρ₂ are made again for each kinematic point (140 s). Only the wave function (5.5 s) is reused.

## The chain

For ³He and ³H:

1. `nn/` tabulates the SMS N⁴LO⁺ potential for np, pp and nn on a momentum mesh. We did not find a complete public
   implementation. The np part is the Python port that comes with the BUQEYE emulators [9] (unmodified copy in
   `nn/port/`); the pp and nn ¹S₀ contact terms are printed only to three decimals in Ref. [1], which is too coarse,
   so they are refitted here. The pp and nn potentials are therefore close to, but not identical with, the original.
2. `tnf/` has the partial-wave matrix elements of the N²LO three-nucleon force, Eq. (1) of Ref. [2], with the
   low-energy constants of Refs. [3, 4].
3. `faddeev/` solves the Faddeev equation in momentum space with the set-up of the reference calculation
   [2, 3, 10]: pair angular momentum j12 ≤ 5, total isospin 1/2 and 3/2, point Coulomb force cut off at 20 fm.
   It is benchmarked against Malfliet–Tjon and Reid results from the literature, among them Ref. [11]. The
   production inputs and wave functions are in `run/`.
4. `dens/` turns a wave function into Φ and into the densities ρ_1 and ρ_2 as defined in Ref. [5], and compares
   them with the downloaded files. `construct/` wraps the same kernels into two Fortran routines, `constructPhi`
   and `constructRho`, with a small store on disk. `phi/` keeps the amplitudes.

Beyond three nucleons:

5. `srg/` evolves the NN potential with the similarity renormalisation group [8] and applies the transformation
   back to the bare wave function at the two-nucleon level ("SRG-and-back", Ref. [7]).
6. `he4/` solves ⁴He in a Jacobi oscillator basis with NN and 3N forces evolved to λ = 1.88 fm⁻¹ and transforms
   its one-nucleon density back with clusters of up to three nucleons.
7. `directphi/` solves ⁶Li directly for Φ₃ (previous section): tables of antisymmetric states of up to four
   nucleons, three-nucleon SRG in the oscillator basis, the solver, ρ₃(q), Φ₂, ρ₂(q), Φ₁ and ρ₁(q), the natural
   states with the SRG transformation undone, and two-nucleon density files in the layout of the downloaded ones.
8. `inductiveN/` is the route through the wave function for any number of nucleons: antisymmetric bases of all A
   nucleons, the chain Φ₁ → Φ₂ → Φ₃, and the densities of one, two and three nucleons.

`densfiles/` holds the scripts that inspect and verify the downloaded reference files, and `file_generated.py`
files what we generate next to them (see Filing below).

## Where things stand (December 2026)

### ³He and ³H

Two sets of constants are used throughout. `pub` takes everything as published (c_E = −0.38595). In `fit`, c_E is
changed by 0.3 % to −0.384809, so that E(³He) equals the energy quoted with the reference densities.

| | ³He pub | ³He fit | ³He reference | ³H pub | ³H fit | ³H reference |
|---|---|---|---|---|---|---|
| E (MeV) | −7.738245 | −7.739674 | −7.7396739 | −8.481229 | −8.482730 | −8.4831 |
| ⟨T⟩ (MeV) | 34.7168 | 34.7214 | 34.72 | 35.4554 | 35.4600 | 35.46 |
| ⟨V_NN⟩ strong + Coulomb (MeV) | −42.0065 | −42.0112 | −42.0112 | −43.4809 | −43.4856 | |
| ⟨V_3N⟩ (MeV) | −0.4485 | −0.4499 | −0.452 | −0.4557 | −0.4571 | −0.460 |
| norm in the 62 channels with j12 ≤ 5 | 0.999564 | 0.999564 | 0.999534 | 0.999614 | 0.999615 | 0.999588 |
| point proton radius (fm) | 1.77042 | 1.77025 | 1.76999 | 1.58036 | 1.58024 | |
| P_D (%), in the 62 channels | 7.220 | 7.220 | | 7.244 | 7.244 | |
| P_D (%), overlap form 3⟨ψ\|P_L\|Ψ⟩ (cross-check) | 7.258 | | 7.26 | 7.278 | | 7.28 |
| E with T = 1/2 only (MeV) | −7.750897 | | | −8.481787 | | exp. −8.481798 |
| P(T = 3/2) (%) | 5.5e-3 | 5.5e-3 | | 1.0e-3 | 1.0e-3 | |

The reference norm is f1bp + f1bn of the q = 0 file; the experimental E(³H) is −8.4818 MeV.

One-nucleon densities against all 29 bare reference files per nucleus (60 to 170 MeV, q up to 1.40 fm⁻¹, 128
entries per file, K = 0 and 1). The numbers are |ours − file|; the largest entries themselves are 0.34 (K = 0) and
0.11 (K = 1):

| nucleus | set | f1bp ours − file | f1bn ours − file | K = 0: max over files (median) | K = 1: max over files (median) |
|---|---|---|---|---|---|
| ³He | fit | +5.3e-6 … +1.8e-5 | +1.2e-5 … +1.6e-5 | 1.1e-5 (8.0e-6) | 2.9e-6 (2.5e-6) |
| ³He | pub | −3.1e-5 … +1.7e-5 | −4.6e-6 … +1.5e-5 | 1.8e-5 (8.5e-6) | 1.5e-5 (4.2e-6) |
| ³H | fit | +7.0e-6 … +1.4e-5 | −3.9e-6 … +1.5e-5 | 8.5e-6 (5.6e-6) | 5.1e-6 (2.3e-6) |
| ³H | pub | −9.0e-6 … +1.4e-5 | −4.0e-5 … +1.4e-5 | 2.2e-5 (1.0e-5) | 1.8e-5 (5.6e-6) |

Two-nucleon densities of ³He (set `fit`, all 207 pair channels with j12 ≤ 5):

| | f2b np: ours, reference | f2b pp: ours, reference | max \|ours − file\| | where |
|---|---|---|---|---|
| 0°, q = 0 | 0.666468, 0.666458 | 0.333095, 0.333081 | 1.9e-3 of 16.06 | ¹S0–¹S0 (pp) at p12 < 0.1 fm⁻¹; next: ³S1–¹S0 1.4e-4 of 9.9, ³S1–³S1 5e-5 of 12.5 |
| 60°, q = 0.668 fm⁻¹ | 0.629303, 0.629292 | 0.317724, 0.317710 | 1.8e-3 of 14.84 | the same; ¹S0–¹S0 (np) 2.4e-4 of 7.26, ³S1–³S1 5e-5 of 11.5 |

So the downloaded files are reproduced to 1e-5 absolute with the energy-matched set and to 2e-5 with the published
constants. That is good enough for any reaction calculation we know of, but it is not the six or seven digits
printed in the files, and the difference is systematic, not noise. Two things are not understood:

- The norm in the channels with j12 ≤ 5 is 0.999564 here and 0.999534 in the files. The S waves agree to 5e-6; the
  excess sits in the higher partial waves. None of the numerical parameters we varied moves it by more than 5e-6.
- With the published constants ³He comes out 1.43 keV and ³H 1.9 keV less bound than the reference. Restricted to
  total isospin 1/2, the same constants give E(³H) = −8.4817872 MeV, within 0.011 keV of the experimental value
  that c_E was fitted to. Different values of F_π and g_A in the three-nucleon force would explain part of the
  pattern but spoil other numbers.

`VALIDATION.md` goes through both in detail, together with the second, independent implementation of each part
that was written to look for errors (none was found).

### ⁴He and ⁶Li

- ⁴He (`he4/`): E = −28.2560 MeV in the oscillator basis with N ≤ 20, against −28.3098 MeV quoted with the
  downloaded densities. The one-nucleon density agrees with the SRG-evolved files to 3.0e-4 of the largest entry,
  and after the transformation back with the bare files to 2.5e-4 (files divided by their norm). There is no
  induced four-nucleon force.
- ⁶Li (`directphi/`): J = 1⁺, T = 0, ħω = 24 MeV. E = −27.1563, −28.2550, −28.8506, −29.1988 MeV for N_max = 6, 8,
  10, 12 (experiment: −31.99 MeV), so the energy is not converged. N_max = 12 takes 26 min and 26 GB. Filed for
  N_max 10 and 12: the two-nucleon densities at 60 MeV and ten angles with the SRG transformation undone at the
  three-nucleon level, Φ₃, Φ₂, and the three-nucleon density in natural states (1834 and 3293 states).
- ⁶Li, Φ₁ and ρ₁(q) (`directphi/`, 6 Dec 2026): Φ₁ = SᵀΦ₂, equal to the inductive route to 9e-12 in ρ₁(q).
- ⁶Li (`inductiveN/`): the same energies, Φ₃ and densities at N_max 6 and 8, and the one-nucleon density. With
  ħω = 32 MeV and N_max = 6, E = −25.4814 MeV in 2647 states. The same code gives the ⁴He energy of `he4/` to all
  digits.
- `construct/` reproduces the downloaded ³H densities at 60 MeV, 180° to 2.1e-5 (ρ_1) and 6.1e-5 (ρ_2) of the
  largest value, and those of ³He at 132 MeV, 60° to 2.8e-5 and 1.2e-4.

## Quick start: `generateDens.py`

One script sets up a computer, builds the programs and runs the chains:

```
python3 generateDens.py                      # first start on a computer: set-up, then help and state
python3 generateDens.py build                # compiles all folders (30 s)
python3 generateDens.py density 6Li --angles 125          # two-nucleon density file at 60 MeV, 125°
python3 generateDens.py density 3He --energy 60 --angles 180
python3 generateDens.py list                 # stored Φ: N_max, ħω, energy, potential
python3 generateDens.py show FILE            # every parameter stored with a Φ or a density file
```

**Set-up.** It runs by itself at the first start on a computer (again with `setup`). It looks for gfortran with
OpenMP, LAPACK and BLAS, the OpenBLAS inside the numpy wheel, the Python modules, the checkout of DensityScattering
and the downloaded densities, and it asks for the target folders and the number of threads. The answers go to
`local.env` in the top folder, which the Makefiles and run scripts read and git ignores. The Python modules are
listed in `requirements.txt`: give the set-up the interpreter of an environment that has them. A separate
environment is made only if that check fails and you then answer `y` to the question whether to create one in
`./.venv` of this folder; with `--yes` or without a terminal nothing is installed. No Fortran program here
links HDF5 or the H5Z-ZFP filter: the density files are written from Python through `h5py` and `hdf5plugin`, and
the set-up only checks that these two provide them.

**Φ is calculated once.** Φ_n is the state of the nucleus and does not depend on the probe, its energy or the
angle. `phi` calculates it for a nucleus, a model space and an interaction and stores it; `density` makes every
density from the stored Φ.

- Without `--Nmax`, `density` uses the stored Φ with the largest N_max.
- If no Φ is stored, the script proposes the largest N_max whose memory (table in `generateDens.py`, measured
  values) fits into the free memory of the computer, with the expected time, and starts after `y`.
- `--potential FILE` takes another NN potential (format of `SPEC.md` Sec. 3; for ⁶Li on the mesh
  `radial_mesh(200, 48, 5, 10, 36)`, for ³He and ³H on `nn/data/mesh_44_20_1_7_35.dat`). What is derived from it
  (charge average, SRG, three-nucleon SRG: about 15 min) is kept in a folder named by the sha256 of the file. The
  three-nucleon force stays the N²LO force of Λ = 450 MeV.

**Target folders** (settings `PHI_DIR`, `DENSITY_DIR`; `{nucName}` is the nucleus):

```
6Li-output/phi-N_max=8-omegaH=24-lambdaSRG=1.880-LambdaCut=450.h5      stored Φ
6Li-output/densities/rho-n=2-N_max=8-omegaH=24-lambdaSRG=1.880-LambdaCut=450.bin    moments of ρ_2(q), every q
6Li-output/densities/twobody-6Li.060MeV-125deg. … -back3N.h5          layout of the downloaded files
6Li-output/work/<parameters>/                                          namelists, logs, files of the programs
```

**A stored Φ** is one HDF5 file: `/parameters` (nucleus, quantum numbers, model space, interaction with the
sha256 of the potential file, SRG), `/result` (energy, binding energy, kinetic energy, residual, dimensions,
memory, time), `/provenance` (date, computer, threads, compiler, revision of this repository, command), `/files`
(the amplitudes exactly as the programs wrote them), `/text` (inputs and logs) and `/tables`. A density file
carries the parameters of its Φ and its own kinematics, as the attribute `generateDens` of an HDF5 file and as
`FILE.json` next to a file in another format.

The amplitudes of ⁶Li are coefficients in the basis of the antisymmetric three-nucleon states of
`directphi/output/cfp`. These states are eigenvectors of a degenerate eigenvalue, so another computer may produce
another basis. `/tables` holds the sha256 of every table file, and `density` refuses a stored Φ whose tables are
not the ones on disk. A Φ file of ⁶Li is therefore usable only together with the `cfp` folder it was made with.

Not wired into the script yet: ⁴He (`he4/README.md`), the one-nucleon density file of ⁶Li in the layout of the
downloaded files, and the conversion of the ³He and ³H densities to that layout
(`construct/write_densfiles.py`, which needs the downloaded files as templates).

## Building and running by hand

You need gfortran with OpenMP (we use 13.3), LAPACK and BLAS, and Python 3 with numpy, scipy, sympy, mpmath, h5py,
hdf5plugin, pandas, pyyaml and f90nml (`requirements.txt`; `densfiles/verify_files.py` also uses `nucdens`). Every folder has its
own Makefile. Two things are less standard:

- `he4/`, `directphi/` and `inductiveN/` link the 64-bit-integer OpenBLAS that ships inside the numpy wheel. The
  Makefiles find it through the interpreter `PYTHON`; set `OBDIR` and `OBLIB` by hand if yours is elsewhere.
  `faddeev/`, `srg/` and `nn/` link `LAPACK_LIB` and `BLAS_LIB` (default `-llapack -lblas`).
- `dens/` and `construct/` compile three routines (Lebedev–Laikov grids, a Gauss–Legendre map, Clebsch–Gordan
  coefficients) from the reaction code [DensityScattering](https://github.com/AlexLong152/DensityScattering),
  which is a separate project. `MANTLE` points to its checkout.

The main steps for ³He and ³H, from the top folder:

```
python3 nn/make_vnn.py --mesh nn/data/mesh_44_20_1_7_35.dat --lambda 450 --out nn/data/vnn_sms_n4lop_lam450.bin   # potential table
run/run_production.sh                                   # bound states, wave functions (2 min each, 12 threads)
python3 dens/run_onebody.py WFFILE 3He --tag fit --nth 12 --nph 24 --np3a 20 --np3b 6     # ρ_1 for all reference files
dens/he3dens NAMELIST; python3 dens/compare.py OURS.bin FILE1N FILE2N              # ρ_2 (5 GB, 4 min with 16 threads)
construct/construct --energy 60 --angle 180 --Z 1 --N 2 --n 1 --n 2 [--save] --out OURS.bin   # Φ, ρ_1, ρ_2 (store optional)
phi/make_phi.sh                                         # Φ_3 and Φ_2 files
```

The main steps for ⁶Li, from `directphi/` (it needs the NN potential in the oscillator basis and the programs
`a3_tnf` and `rho2_ind` of `he4/`):

```
./run_srg_om.sh 24 24                           # three-nucleon SRG at ħω = 24 MeV (once, 12 min on 24 threads)
./phi3_solve input/cmp_new_N12.nml              # Φ_3 at N_max 10 (4 min, 6 GB)
./phi3_dens input/dens_N12_pair.nml             # Φ_2 and ρ_2(q)
./phi3_dens input/dens_N12.nml                  # ρ_3(q) (29 GB)
./run_rho2.sh output/compare/new_N12 12 125     # two-nucleon density file at 60 MeV, 125°
```

The run scripts change into their own folder first. The programs of `faddeev/`, `srg/`, `tnf/`, `he4/`, `directphi/` and
`inductiveN/` are meant to be started from their folder, and the paths in the namelist inputs are relative to it. The READMEs of
the folders list the commands for the other parts.

Only sources, inputs and run scripts are under version control. Potential tables, wave functions, densities, logs
and executables are written by the codes and ignored by git. The reference densities are not included either;
they have to be downloaded separately.

### Settings

| variable | meaning | default |
|---|---|---|
| `FC` | Fortran compiler | `gfortran` |
| `PYTHON` | interpreter used by the run scripts and by the Makefiles of `he4/`, `directphi/` and `inductiveN/` | `python3` |
| `LAPACK_LIB`, `BLAS_LIB` | libraries of `faddeev/`, `srg/`, `nn/` | `-llapack`, `-lblas` |
| `OBDIR`, `OBLIB` | folder and file of the OpenBLAS with 64-bit integers | inside the numpy wheel of `PYTHON` |
| `PHI_DIR`, `DENSITY_DIR` | target folders of `generateDens.py` | `./{nucName}-output`, `./{nucName}-output/densities` |
| `THREADS` | threads of a run of `generateDens.py` | number of cores, at most 16 |
| `NN_POTENTIAL_FINE`, `NN_POTENTIAL_FADDEEV` | NN potential files used instead of the tables of `nn/` (as `--potential`) | none |
| `MANTLE` | checkout of DensityScattering (for `dens/`, `construct/`, `densfiles/dbrows.py`) | `DensityScattering` next to this repository |
| `DENSITIES_ROOT` | folder that holds the downloaded densities, `densities-<nucleus>/` | the folder that contains this repository |
| `RESULTS_ROOT` | folder that holds the trees of stored results (used by `file_generated.py`) | `~/Dropbox` |
| `DENS_SAVED` | store of `construct` and of the `he4/` density codes | `~/.dens-saved` |
| `INDUCTIVEN_WFDIR` | wave functions read by `construct` | `run/output` |

`generateDens.py setup` writes these to the file `local.env` in the top folder (one `KEY=value` per line, no
blanks), which the Makefiles and the run scripts read and git ignores; it can be edited by hand. The tables of antisymmetric states that are kept between
runs live in `he4/output/cfp`, `directphi/output/cfp`, `directphi/output/tower` and `inductiveN/output/tower`; the
Makefiles compile the location of the repository into the programs for that, so rebuild after moving it.

Some READMEs and comments mention `inductiveN/checks/…`, `inductiveN/testSuite/…`, `inductiveN/test-densGeneration/…`,
`DensityScattering/…` or `Compton-fixes/…`. These are companion projects (checks of the notes, test suite, reaction codes) that
are not part of this repository. The folder `inductiveN/` here holds only the code described above.

## Filing

Anything our own codes compute (densities, Φ files, results of the reaction codes on them) is kept apart from the
downloaded densities and the stored results, but in the same directory trees, so that the existing tools find it.
`file_generated.py` does the copying (`--help` gives the syntax and the target paths). It never overwrites, and it
records every file in a `GENERATED.md` at the top of the nucleus directory.

- A density goes to `densities-<nuc>/{1N,2N,3N}densities/<E>MeV/[<θ>deg/]generated-<variant>/`. Its name is the
  name of a downloaded file with `generated-<variant>-` inserted after `dens-`, and `denshash` is the sha256 of the
  file. `<variant>` says how it was made (`classic`, `inductive`, `evolved`, `back3N`, `nat`, …); `lambdaSRG`,
  `Ntotmax` and `omegaH` are those of our calculation (`0.000`, `00`, `00` without SRG and oscillator basis).
- A Φ file goes to `densities-<nuc>/Phi/[<E>MeV/[<θ>deg/]]`, a file in one of our own formats to
  `<n>Ndensities/generated-store/`; both keep their names.
- A result goes to `results-<nuc>/<n>bod/<E>MeV/generated-<variant>/`, in the layout of the stored results. The
  reaction code is run on the filed density, so the mark `generated-<variant>` ends up in every result name.
  Results of a kernel revision other than the original one end in `.kernel=<revision>.dat`.

## Using the densities in DensityScattering

The densities are made to be read by the reaction code
[DensityScattering](https://github.com/AlexLong152/DensityScattering) (github.com/AlexLong152/DensityScattering).
It has kernels for Compton scattering, pion photoproduction and pion scattering, which combine an operator on one,
two or three nucleons with the density of the nucleus. Its README explains how to build it (HDF5 with the h5z-zfp
filter, MPI) and the input files. A generated density goes in where a downloaded one would.

**One- and two-nucleon densities** (`Compton.1n`, `Compton.2n`, `Pion.1n`, `varsub-Pion.2n`, …). Our files have the
datasets, attributes and storage (float32, ZFP) of the downloaded ones, so every one- and two-nucleon kernel reads them
unchanged.

1. Write the file for one energy and angle:
   - ³He, ³H: `construct/construct … --n 1 --n 2 --out OURS.bin`, then
     `construct/write_densfiles.py OURS.bin TEMPLATE1N TEMPLATE2N OUTDIR`. The templates are downloaded files of the
     same kinematics, whose mesh and labels are copied.
   - ⁶Li: `directphi/run_rho2.sh PREFIX NTOT ANGLE OUTDIR`, at 60 MeV. Φ₃ and the moments of ρ₃(q) are made once
     (previous section); each angle then takes about a minute at N_max 10.
   - ⁴He: `he4/tools/write_2N_h5.py`.
2. File it, for example
   `file_generated.py density OUTDIR/twobody-….h5 6Li twobody 60 125 450 1.880 12 24 back3N`.
   This gives the name a kernel expects, with `generated-back3N-` after `dens-` and the sha256 as `denshash`.
3. In the kernel folder, set the line `densityFileName` of `input.dat` to the filed path. The kernel puts the energy
   and the angle of its loop into that name, so the files of all angles must be in one folder; `file_generated.py`
   puts them there. Run as usual: `./twobodyvia2Ndensity.Compton input.dat`, or `tools/package/runfolderTwobody.py`
   for all files of a folder. Its `generate2BodOutputName` builds the output name from the density name, so
   `generated-<variant>` is carried into the result.
4. File the result: `file_generated.py result OUT NUC 2 60 generated-back3N --log LOG --input input.dat`.

**Three-nucleon densities** (`3n-core`, `Compton.3n`, `Pion.3n`). These kernels read two files written by
`directphi/rho3_export` (step `rho3_export` of `run_rho2.sh`), in the format of `directphi/INTERFACE.md`:
- `PREFIX_nat_states.bin`: the three-nucleon natural states with the SRG transformation undone;
- `PREFIX_nat_rho3q.bin`: ρ₃(q) between them as moments, valid for every momentum transfer.

The `&run` namelist of the kernel takes them as `states` and `rho3q`, together with the energy and angle. One pair of
files serves every kinematics. At N_max 10 the pair takes 2.6 GB; file it with
`file_generated.py raw … 6Li 3 store`.

**Φ amplitudes and ρ_n(q) moments.** `Φ_n` files (`phi/`, `directphi`, `inductiveN`) and the moments `*_rhoq_n<n>.bin`
are not read by DensityScattering. They are the input for writing the files above for new kinematics, without
solving again.

## References

1. P. Reinert, H. Krebs, E. Epelbaum, *Semilocal momentum-space regularized chiral two-nucleon potentials up to
   fifth order*, Eur. Phys. J. A 54, 86 (2018), [arXiv:1711.08821](https://arxiv.org/abs/1711.08821).
2. P. Maris et al. (LENPIC Collaboration), *Light nuclei with semilocal momentum-space regularized chiral
   interactions up to third order*, Phys. Rev. C 103, 054001 (2021),
   [arXiv:2012.12396](https://arxiv.org/abs/2012.12396).
3. P. Maris et al. (LENPIC Collaboration), *Nuclear properties with semilocal momentum-space regularized chiral
   interactions beyond N²LO*, Phys. Rev. C 106, 064002 (2022),
   [arXiv:2206.13303](https://arxiv.org/abs/2206.13303).
4. H. Le, J. Haidenbauer, U.-G. Meißner, A. Nogga, *Separation energies of light Λ hypernuclei and their
   theoretical uncertainties*, [arXiv:2308.01756](https://arxiv.org/abs/2308.01756).
5. H. W. Grießhammer, J. A. McGovern, A. Nogga, D. R. Phillips, *Scattering observables from one- and two-body
   densities: formalism and application to γ ³He scattering*, Few-Body Syst. 61, 48 (2020),
   [arXiv:2005.12207](https://arxiv.org/abs/2005.12207).
6. H. W. Grießhammer, J. Liao, J. A. McGovern, A. Nogga, D. R. Phillips, *Compton scattering on ⁴He with nuclear
   one- and two-body densities*, [arXiv:2401.16995](https://arxiv.org/abs/2401.16995).
7. X.-X. Sun, H. Le, U.-G. Meißner, A. Nogga, *Universality of nucleon short-range behavior with chiral forces*,
   [arXiv:2512.15454](https://arxiv.org/abs/2512.15454).
8. S. K. Bogner, R. J. Furnstahl, R. J. Perry, *Similarity renormalization group for nucleon-nucleon
   interactions*, Phys. Rev. C 75, 061001 (2007), [arXiv:nucl-th/0611045](https://arxiv.org/abs/nucl-th/0611045).
9. A. J. Garcia, C. Drischler, R. J. Furnstahl, J. A. Melendez, X. Zhang, *Wave-function-based emulation for
   nucleon-nucleon scattering in momentum space*, Phys. Rev. C 107, 054001 (2023),
   [arXiv:2301.05093](https://arxiv.org/abs/2301.05093).
10. S. Binder et al. (LENPIC Collaboration), *Few- and many-nucleon systems with semilocal coordinate-space
    regularized chiral nucleon-nucleon forces*, Phys. Rev. C 98, 014002 (2018),
    [arXiv:1802.08584](https://arxiv.org/abs/1802.08584).
11. Ch. Elster, W. Schadow, A. Nogga, W. Glöckle, *Three-body bound-state calculations without angular-momentum
    decomposition*, Few-Body Syst. 27, 83 (1999), [arXiv:nucl-th/9805018](https://arxiv.org/abs/nucl-th/9805018).

Further references for individual benchmarks are given where they are used, in the READMEs of the folders.

## Licence

MIT, see `LICENSE`. The files in `nn/port/` are an unmodified copy from the BUQEYE `scattering-emulators`
repository and carry their own MIT licence (`nn/port/LICENSE`).
