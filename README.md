# generate-dens

Bound states of ³H, ³He and ⁶Li from chiral interactions, and the transition densities and amplitudes Φ that
follow from them.

Reaction calculations on light nuclei in the density formalism [5, 6] see the nucleus only through a set of one-
and two-nucleon transition densities. Normally these are downloaded as finished files, computed elsewhere from
Faddeev or no-core shell model wave functions. The codes here compute them again from the Hamiltonian: the
semilocal momentum-space (SMS) chiral NN potential at N⁴LO⁺ [1], the N²LO three-nucleon force [2] and the Coulomb
force between the protons, all at Λ = 450 MeV. There were two reasons to do this. One is an independent check of
the downloaded files. The other is that we need the amplitudes Φ_n themselves, for things the files do not
contain, above all densities with three active nucleons.

**The method is written up in [`doc/directphi.pdf`](doc/directphi.pdf)** (LaTeX source in `doc/`): the amplitude
Φ_n, the density ρ_n that follows from it, and the direct solution for Φ_n that is used for ⁶Li, with its cost and
its checks.

Each folder has its own README with the method, the tests and the numbers. This file is the overview;
`VALIDATION.md` has the full comparison for ³He and ³H, and `SPEC.md` the conventions (basis, units, file
formats) that the parts share.

## Example: a density file for DensityScattering

The two-nucleon density of ⁶Li for Compton scattering at 60 MeV and 125°, in the oscillator basis with N_max = 8:

```
python3 generateDens.py density 6Li --Nmax 8 --energy 60 --angles 125
```

At the first start on a computer the script asks for the settings and compiles the programs (section Quick start).
It then makes what is missing, each thing once:

| step | time (10–16 threads) | kept in |
|---|---|---|
| NN potential on the fine mesh, its SRG evolution, the three-nucleon force and its SRG evolution | about half an hour | `hobasis/output/`, `directphi/output/` |
| Φ₃ of ⁶Li at N_max = 8 | 13 s, 1.8 GB of memory | `6Li-output/phi-N_max=8-….h5` |
| the density file for this energy and angle | 46 s | `6Li-output/densities/` |

A second angle or energy needs only the last step. The file is written in the layout of the downloaded
densities, and the script takes the mesh and the labels from the downloaded ⁶Li file of the same energy and
angle, which must be in `DENSITIES_ROOT/densities-6Li/2Ndensities/60MeV/`. The result is

```
6Li-output/densities/twobody-6Li.060MeV-125deg.dens-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax10omegaH24-phi3-qrev-back3N.h5
```

(`Ntotmax10` is the total number of oscillator quanta, N_max + 2 for ⁶Li.) The two-nucleon Compton kernel of
[DensityScattering](https://github.com/AlexLong152/DensityScattering) reads this file as it reads a downloaded
one. In its folder `Compton.2n`, line 4 of `input.dat` is the absolute path of the density file in quotes, and
lines 1 and 2 are the energy and the angle of that file:

```
60 60 10                   omegaLow, omegaHigh, omegaStep
125 125 15                 thetaLow, thetaHigh, thetaStep
output.dat
'/absolute/path/to/generate-dens/6Li-output/densities/twobody-6Li.060MeV-125deg.dens-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax10omegaH24-phi3-qrev-back3N.h5'
cm_ymmetry_verbos          frame, symmetry, verbosity of STDOUT
Odelta2_j12max=2           Calctype, maximal total ang mom in (12) subsystem
14 2                       NP12A, NP12B
1.1 5.0 15.0               P12A, P12B, P12C
2 50                       AngularType12,(Nordth12 OR Nanggrid12),Nthbins12,Nordphi12,Nphibins12
COMMENTS:_v2.0
```

```
cd DensityScattering/Compton.2n
./twobodyvia2Ndensity.Compton input.dat      # amplitudes in output.dat
```

The other lines are those of the `input.dat` that comes with the kernel; the README of DensityScattering
explains them. Section "Using the densities in DensityScattering" below has the other kernels, the three-nucleon
densities and the filing of the files next to the downloaded ones.

## What is in the repository

The repository holds the two chains that `generateDens.py` runs, and their documentation:

| folder | content | chain |
|---|---|---|
| `doc/` | the note on the method: `directphi.pdf`, with its LaTeX source `directphi.tex` and `directphi.bib` | documentation |
| `nn/` | tables of the SMS N⁴LO⁺ NN potential | both |
| `faddeev/`, `tnf/` | Faddeev equation in momentum space; N²LO three-nucleon force in partial waves | ³He, ³H |
| `construct/`, `dens/` | Φ, ρ₁ and ρ₂ from the wave function (`constructPhi`, `constructRho`) | ³He, ³H |
| `phi/`, `run/inputs/` | file of Φ₃; the four production inputs of the Faddeev code | ³He, ³H |
| `srg/` | SRG evolution of the NN potential | ⁶Li |
| `hobasis/` | Jacobi oscillator basis (modules shared with `directphi/`), three-nucleon force in it, charge average of the NN potential, two-nucleon density with the SRG transformation undone | ⁶Li |
| `directphi/` | the direct solution for Φ₃, the densities, the three-nucleon SRG, the export for the reaction code | ⁶Li |

The READMEs of the folders also keep the record of tests and results that were obtained with programs, inputs and
check scripts removed on 7 Dec 2026. A file or folder named there that is not in the repository is one of these;
they are in its history (`git log --diff-filter=D --name-only`). `hobasis/` was called `he4/` until that date.

## The direct solution for Φ_n

Φ_n is the state of the nucleus written with n active nucleons and A − n spectators; the density ρ_n is its square
summed over the spectators (`doc/directphi.pdf`, Sec. 3).

For ⁶Li the ground state is found as the lowest eigenvector of an eigenvalue problem for Φ₃ itself
(`directphi/`). The Hamiltonian is a sum over the sets of three nucleons, and a projector built from the step
Φ_n → Φ_{n+1} enforces the antisymmetry between active nucleons and spectators. Only the antisymmetric states of
up to four nucleons and of the three spectators are needed; the basis and the Hamiltonian of all six nucleons are
never built. Φ₂ and Φ₁ follow from Φ₃ with one transposed step each, and every ρ_n(q) from its Φ_n.

| | |
|---|---|
| nuclei | ground state for A = 5, 6, 7; densities for A = 6; run for ⁶Li (J = 1⁺, T = 0) |
| Φ₃, ρ₃(q) | from the eigenvalue problem |
| Φ₂, ρ₂(q) | Φ₂ = SᵀΦ₃ |
| Φ₁, ρ₁(q) | Φ₁ = SᵀΦ₂, with the five spectators in a product basis (no table of five nucleons) |
| largest N_max so far | 12 |

At N_max = 8 the solution takes 41 s and 1.8 GB. The calculation through the wave function of the six nucleons
takes 19.5 min and 54 GB there, and gives the same energy, Φ₃ and densities to 3e-10 or better
(`directphi/README.md`).

For ³He and ³H, Φ₃ is the wave function, which the Faddeev equation gives in seconds. Φ and the densities ρ₁ and
ρ₂ are made from it in momentum space (`construct/`).

## Cost of Φ_n and ρ_n (6 Dec 2026)

Wall times with 16 threads on a computer with 32 cores and 62 GB, every chain from nothing.

How to read the columns:
- Φ_n: the time of the step that makes Φ_n, and the size of its file.
- Φ_n → ρ_n: the time of ρ_n from Φ_n; the total time from nothing along the shortest path; the size of ρ_n.
- For ⁶Li, ρ_n is the file of q-independent moments. It holds every momentum transfer:
  ρ_n(q) = e^(−Y) s^L Σ_p Y^p C_p, exactly.
- For ³He it is the density at one kinematic point, the only form the momentum-space route has.

**³He**, momentum space (Faddeev, 62 channels with j12 ≤ 5, set `fit`, E = −7.7396737 MeV); kinematics 131.857 MeV,
59.98° (q = 0.668 fm⁻¹), 110 directions of p⃗₃:

| n | Φ_n: time, file | Φ_n → ρ_n: time | total | ρ_n |
|---|---|---|---|---|
| 1 | 0.5 s from the wave function; 6.4 GB (one array Φ₁ = Φ₂ at this q) | 2.0 s | 8.0 s | 5.9 kB (downloaded layout: 7 kB) |
| 2 | the same array | 137.5 s | 143.5 s | 4.3 GB (store, float64); downloaded layout 131 MB (the downloaded file: 138 MB) |
| 3 | 5.5 s (Faddeev solve; Φ₃ is the wave function); 1.8 MB | none: ρ₃ = \|Ψ⟩⟨Ψ\| | 5.5 s | the wave function |

**⁶Li**, N_max 10 (N ≤ 12), ħω = 24 MeV (`directphi/`; E = −28.8506 MeV, 976 337 amplitudes in Φ₃):

| n | Φ_n: time, file | Φ_n → ρ_n: time | total | ρ_n |
|---|---|---|---|---|
| 3 | 160 s, of which tables of levels 2–4 64 s (4.3 GB on disk) and Lanczos 93 s; 8.4 MB | 118 s | 279 s | 29.3 GB (oscillator basis); between the natural states with the SRG transformation undone: 2.6 GB (+22 s) |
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

These files store RHO as the downloaded files do: float32 with the ZFP filter at fixed accuracy 1e-8. Before
6 Dec 2026 they used float64 with gzip. The ⁶Li file shrinks from 41 MB to 10 MB (the downloaded one: 9.6 MB), and
the stored values change by at most 2.3e-7 of 5.4. `hobasis/tools/write_2N_h5.py` and `construct/write_densfiles.py`
keep the old form with the argument `exact`. The files filed before keep their form, because their hashes are in the
names of the results computed from them.

### What is computed once

- **Across n.** Only Φ₃ is solved for. Φ₂ = SᵀΦ₃ and Φ₁ = SᵀΦ₂ hold exactly for the ground state (Q Φ = Φ), and each
  is one transposed step: 1.3 s and 0.1 s at N_max 10. Every ρ_n is bilinear in its Φ_n. The Φ₃ file (8 MB) is
  therefore enough to make all densities again (`directphi/phi3_dens`). The moments of ρ₃(q) in the oscillator
  basis (29 GB, 2 min) need not be kept.
- **Across kinematics, oscillator basis (⁶Li).** Nothing up to the moments depends on the photon energy or the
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
   It was benchmarked against Malfliet–Tjon and Reid results from the literature, among them Ref. [11]. The
   production inputs are in `run/inputs/`.
4. `construct/` turns the wave function into Φ and into the densities ρ_1 and ρ_2 as defined in Ref. [5], with two
   Fortran routines, `constructPhi` and `constructRho`; the kernels are the modules of `dens/`. `phi/phi_io.py`
   packs the wave function as the file of Φ₃.

For ⁶Li:

5. `nn/` tabulates the potential on a fine mesh, `hobasis/vnn_avg` averages it over the charge states, and
   `srg/srg_nn` evolves it with the similarity renormalisation group [8] to λ = 1.88 fm⁻¹.
6. `directphi/run_srg_om.sh` puts the three-nucleon force into the Jacobi oscillator basis (`hobasis/a3_tnf`) and
   evolves the three-nucleon Hamiltonian in it (`a3_srg_t`), channel by channel.
7. `directphi/` solves for Φ₃ (section The direct solution): tables of antisymmetric states of up to four nucleons,
   the solver, ρ₃(q), Φ₂, ρ₂(q), Φ₁ and ρ₁(q), the natural states with the SRG transformation undone
   ("SRG-and-back", Ref. [7]), and with `hobasis/rho2_ind` the two-nucleon density files in the layout of the
   downloaded ones.

`file_generated.py` files what we generate next to the downloaded densities (see Filing below).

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

### ⁶Li

- `directphi/`: J = 1⁺, T = 0, ħω = 24 MeV. E = −27.1563, −28.2550, −28.8506, −29.1988 MeV for N_max = 6, 8, 10, 12
  (experiment: −31.99 MeV), so the energy is not converged. N_max = 12 takes 26 min and 26 GB. Filed for N_max 10
  and 12: the two-nucleon densities at 60 MeV and ten angles with the SRG transformation undone at the
  three-nucleon level, Φ₃, Φ₂, and the three-nucleon density in natural states (1834 and 3293 states).
- Φ₁ and ρ₁(q) (6 Dec 2026): Φ₁ = SᵀΦ₂. ρ₁(q) equals that of the calculation through the six-nucleon wave function
  to 9e-12.
- That calculation gave the same energies, Φ₃ and densities at N_max 6 and 8 (`directphi/README.md`).

### ³He and ³H densities at single kinematic points

`construct/` reproduces the downloaded ³H densities at 60 MeV, 180° to 2.1e-5 (ρ_1) and 6.1e-5 (ρ_2) of the
largest value, and those of ³He at 132 MeV, 60° to 2.8e-5 and 1.2e-4.

## Quick start: `generateDens.py`

One script sets up a computer, builds the programs and runs the chains:

```
python3 generateDens.py                      # first start on a computer: set-up, then help and state
python3 generateDens.py build                # compiles all folders (half a minute)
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
  values) fits into the free memory of the computer, with the expected time of the solution, and starts after `y`.
  The first run on a computer also evolves the forces (about half an hour, see the example above).
- `--potential FILE` takes another NN potential (format of `SPEC.md` Sec. 3; for ⁶Li on the mesh
  `radial_mesh(200, 48, 5, 10, 36)`, for ³He and ³H on `nn/data/mesh_44_20_1_7_35.dat`). What is derived from it
  (charge average, SRG, three-nucleon SRG) is kept in a folder named by the sha256 of the file. The three-nucleon
  force stays the N²LO force of Λ = 450 MeV.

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

Not wired into the script yet: the one-nucleon density file of ⁶Li in the layout of the downloaded files, and
the conversion of the ³He and ³H densities to that layout (`construct/write_densfiles.py`, which needs the
downloaded files as templates).

## Building and running by hand

You need gfortran with OpenMP (we use 13.3), LAPACK and BLAS, and Python 3 with numpy, scipy, sympy, h5py,
hdf5plugin and f90nml (`requirements.txt`). Every folder with programs has its own Makefile. Two things are less
standard:

- `hobasis/` and `directphi/` link the 64-bit-integer OpenBLAS that ships inside the numpy wheel. The Makefiles
  find it through the interpreter `PYTHON`; set `OBDIR` and `OBLIB` by hand if yours is elsewhere. `faddeev/` and
  `srg/` link `LAPACK_LIB` and `BLAS_LIB` (default `-llapack -lblas`).
- `construct/` (with the modules of `dens/`) compiles three routines (Lebedev–Laikov grids, a Gauss–Legendre
  map, Clebsch–Gordan coefficients) from the reaction code
  [DensityScattering](https://github.com/AlexLong152/DensityScattering), which is a separate project. `MANTLE`
  points to its checkout.

`generateDens.py` runs the steps below and skips a step whose output exists. Its namelists and the log of every
step are in `{nucName}-output/work/<parameters>/`, so a step can be repeated by hand with the same input.

³He and ³H, from the top folder (`faddeev/Makefile` is called with the three-nucleon force of `tnf/`, see
`BUILD` in `generateDens.py`):

```
python3 nn/make_vnn.py --mesh nn/data/mesh_44_20_1_7_35.dat --lambda 450 --out nn/data/vnn_sms_n4lop_lam450.bin --ppset default
cd run; ../faddeev/fad3n_tnf inputs/sms450_3He_fit.nml      # bound state and wave function, run/output/
cd phi; python3 phi_io.py pack WFFILE OUT.h5 3He fit        # the wave function as the file of Φ_3
cd construct; GENDENS_WFDIR=DIR ./construct --energy 60 --angle 180 --Z 2 --N 1 --wfset fit --n 1 --n 2 --out OURS.bin   # Φ, ρ_1, ρ_2
```

⁶Li (N_max 10 is `ntot = 12` in the namelists):

```
cd nn; python3 make_mesh.py 200 48 5 10 36 MESH; python3 make_vnn.py --mesh MESH --lambda 450 --out BARE
cd hobasis; ./vnn_avg BARE AVG 0.3333333333333333 0.3333333333333333 0.3333333333333333    # charge average
cd hobasis; ../srg/srg_nn AVG 1.88 EVOLVED UFILE 200 48 5 10 36      # NN SRG (10 min)
cd directphi; ./run_srg_om.sh 24 24                                  # three-nucleon force and SRG at ħω = 24 MeV (20 min)
cd directphi; ./phi3_solve solve.nml                                 # Φ_3 (4 min, 6 GB at N_max 10)
cd directphi; ./phi3_dens dens12.nml                                 # Φ_2, Φ_1, ρ_2(q), ρ_1(q)
cd directphi; ./phi3_dens dens3.nml                                  # ρ_3(q) (29 GB at N_max 10)
cd directphi; ./run_rho2.sh PREFIX 12 125 OUTDIR                     # two-nucleon density file at 60 MeV, 125°
```

The programs of `faddeev/`, `hobasis/` and `directphi/` are meant to be started from the folders shown, and the
paths in the namelists are relative to them. The READMEs of the folders describe the inputs.

Only sources, inputs and run scripts are under version control, and in `doc/` the note with its PDF. Potential
tables, wave functions, densities, logs and executables are written by the codes and ignored by git. The reference
densities are not included either; they have to be downloaded separately.

### Settings

| variable | meaning | default |
|---|---|---|
| `FC` | Fortran compiler | `gfortran` |
| `PYTHON` | interpreter used by the run scripts and by the Makefiles of `hobasis/` and `directphi/` | `python3` |
| `LAPACK_LIB`, `BLAS_LIB` | libraries of `faddeev/`, `srg/` | `-llapack`, `-lblas` |
| `OBDIR`, `OBLIB` | folder and file of the OpenBLAS with 64-bit integers | inside the numpy wheel of `PYTHON` |
| `PHI_DIR`, `DENSITY_DIR` | target folders of `generateDens.py` | `./{nucName}-output`, `./{nucName}-output/densities` |
| `THREADS` | threads of a run of `generateDens.py` | number of cores, at most 16 |
| `NN_POTENTIAL_FINE`, `NN_POTENTIAL_FADDEEV` | NN potential files used instead of the tables of `nn/` (as `--potential`) | none |
| `MANTLE` | checkout of DensityScattering (for `construct/` with the modules of `dens/`) | `DensityScattering` next to this repository |
| `DENSITIES_ROOT` | folder that holds the downloaded densities, `densities-<nucleus>/` | the folder that contains this repository |
| `RESULTS_ROOT` | folder that holds the trees of stored results (used by `file_generated.py`) | `~/Dropbox` |
| `DENS_SAVED` | store of `construct` (`--save`) and of `hobasis/rho2_ind` | `~/.dens-saved` |
| `GENDENS_WFDIR` | wave functions read by `construct` | `run/output` |

`generateDens.py setup` writes these to the file `local.env` in the top folder (one `KEY=value` per line, no
blanks), which the Makefiles and the run scripts read and git ignores; it can be edited by hand. The tables of
antisymmetric states that are kept between runs live in `directphi/output/cfp`, `directphi/output/tower` and
`hobasis/output/cfp` (the three-nucleon states of `hobasis/a3_tnf`, the same as those of `directphi/output/cfp`);
the Makefiles compile the location of the repository into the programs for that, so rebuild after moving it.

Paths in READMEs and comments that begin with `DensityScattering/…` or `Compton-fixes/…` belong to companion
projects (reaction codes, checks of the notes); they are not part of this repository.

## Filing

Anything our own codes compute (densities, Φ files, results of the reaction codes on them) is kept apart from the
downloaded densities and the stored results, but in the same directory trees, so that the existing tools find it.
`file_generated.py` does the copying (`--help` gives the syntax and the target paths). It never overwrites, and it
records every file in a `GENERATED.md` at the top of the nucleus directory.

- A density goes to `densities-<nuc>/{1N,2N,3N}densities/<E>MeV/[<θ>deg/]generated-<variant>/`. Its name is the
  name of a downloaded file with `generated-<variant>-` inserted after `dens-`, and `denshash` is the sha256 of the
  file. `<variant>` says how it was made (`classic`, `evolved`, `back3N`, `nat`, …); `lambdaSRG`, `Ntotmax` and
  `omegaH` are those of our calculation (`0.000`, `00`, `00` without SRG and oscillator basis).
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
filter, MPI) and the input files. A generated density goes in where a downloaded one would; the example at the top
of this file is the shortest case.

**One- and two-nucleon densities** (`Compton.1n`, `Compton.2n`, `Pion.1n`, `varsub-Pion.2n`, …). Our files have the
datasets, attributes and storage (float32, ZFP) of the downloaded ones, so every one- and two-nucleon kernel reads them
unchanged.

1. Write the file for one energy and angle:
   - ⁶Li: `generateDens.py density 6Li --energy 60 --angles 125` (by hand: `directphi/run_rho2.sh PREFIX NTOT ANGLE
     OUTDIR`). Φ₃ and the moments of ρ₃(q) are made once; each angle then takes about a minute at N_max 10.
   - ³He, ³H: `construct/construct … --n 1 --n 2 --out OURS.bin`, then
     `construct/write_densfiles.py OURS.bin TEMPLATE1N TEMPLATE2N OUTDIR`. The templates are downloaded files of the
     same kinematics, whose mesh and labels are copied.
2. Set the line `densityFileName` of `input.dat` in the kernel folder to the path of the file and run the kernel,
   as in the example at the top.
3. To keep the file and the result with the downloaded ones, file the density first, for example
   `file_generated.py density OUTDIR/twobody-….h5 6Li twobody 60 125 450 1.880 12 24 back3N`.
   This gives it the name of a downloaded file, with `generated-back3N-` after `dens-` and the sha256 as
   `denshash`, and puts the files of all angles into one folder. `tools/package/runfolderTwobody.py` of
   DensityScattering then runs all files of that folder; its `generate2BodOutputName` builds the output name from
   the density name, so `generated-<variant>` is carried into the result.
4. File the result: `file_generated.py result OUT NUC 2 60 generated-back3N --log LOG --input input.dat`.

**Three-nucleon densities** (`3n-core`, `Compton.3n`, `Pion.3n`). These kernels read two files written by
`directphi/rho3_export` (step `rho3_export` of `run_rho2.sh`), in the format of `directphi/INTERFACE.md`:
- `PREFIX_nat_states.bin`: the three-nucleon natural states with the SRG transformation undone;
- `PREFIX_nat_rho3q.bin`: ρ₃(q) between them as moments, valid for every momentum transfer.

The `&run` namelist of the kernel takes them as `states` and `rho3q`, together with the energy and angle. One pair of
files serves every kinematics. At N_max 10 the pair takes 2.6 GB; file it with
`file_generated.py raw … 6Li 3 store`.

**Φ amplitudes and ρ_n(q) moments.** `Φ_n` files (`phi/`, `directphi/`) and the moments `*_rhoq_n<n>.bin`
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
