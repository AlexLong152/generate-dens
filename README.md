# generate-dens

Bound states of ³H, ³He, ⁴He and ⁶Li from chiral interactions, and the transition densities and amplitudes Φ that
follow from them.

Reaction calculations on light nuclei in the density formalism [5, 6] see the nucleus only through a set of one-
and two-nucleon transition densities. Normally these are downloaded as finished files, computed elsewhere from
Faddeev or no-core shell model wave functions. The codes here compute them again from the Hamiltonian: the
semilocal momentum-space (SMS) chiral NN potential at N⁴LO⁺ [1], the N²LO three-nucleon force [2] and the Coulomb
force between the protons, all at Λ = 450 MeV. There were two reasons to do this. One is an independent check of
the downloaded files. The other is that we need the wave functions and the amplitudes Φ_n themselves, for things
the files do not contain: the inductive construction, in which Φ_2 is built from Φ_1 by a successor step, and
densities with three active nucleons.

Each folder has its own README with the method, the tests and the numbers. This file is the overview;
`VALIDATION.md` has the full comparison for ³He and ³H, and `SPEC.md` the conventions (basis, units, file
formats) that the parts share.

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
7. `li6/` does the same for any number of nucleons: antisymmetric Jacobi oscillator bases, the chain
   Φ₁ → Φ₂ → Φ₃, and the three-nucleon density. So far it has been run for ⁶Li.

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
- ⁶Li (`li6/`): J = 1⁺, T = 0, N_max = 6, ħω = 32 MeV gives E = −25.4814 MeV in 2647 states. This is far from
  converged (experiment: −31.99 MeV), and the point of the run is the machinery, not the energy: the three-nucleon
  density with the three-nucleon SRG transformation undone, in 432 natural states. The same code gives the ⁴He
  energy of `he4/` to all digits.
- `construct/` reproduces the downloaded ³H densities at 60 MeV, 180° to 2.1e-5 (ρ_1) and 6.1e-5 (ρ_2) of the
  largest value, and those of ³He at 132 MeV, 60° to 2.8e-5 and 1.2e-4.

## Building and running

You need gfortran with OpenMP (we use 13.3), LAPACK and BLAS, and Python 3 with numpy, scipy, sympy, mpmath, h5py,
hdf5plugin, pandas, pyyaml and f90nml (`densfiles/verify_files.py` also uses `nucdens`). Every folder has its
own Makefile. Two things are less standard:

- `he4/` and `li6/` link the 64-bit-integer OpenBLAS that ships inside the numpy wheel. The Makefiles find it
  through the interpreter `PYTHON`; set `OBDIR` and `OBLIB` by hand if yours is elsewhere.
- `dens/` and `construct/` compile three routines (Lebedev–Laikov grids, a Gauss–Legendre map, Clebsch–Gordan
  coefficients) from the reaction code DensityScattering, which is a separate project. `MANTLE` points to its
  checkout.

The main steps for ³He and ³H, from the top folder:

```
python3 nn/make_vnn.py --mesh nn/data/mesh_44_20_1_7_35.dat --lambda 450 --out nn/data/vnn_sms_n4lop_lam450.bin   # potential table
run/run_production.sh                                   # bound states, wave functions (2 min each, 12 threads)
python3 dens/run_onebody.py WFFILE 3He --tag fit --nth 12 --nph 24 --np3a 20 --np3b 6     # ρ_1 for all reference files
dens/he3dens NAMELIST; python3 dens/compare.py OURS.bin FILE1N FILE2N              # ρ_2 (5 GB, 4 min with 16 threads)
construct/construct --energy 60 --angle 180 --Z 1 --N 2 --n 1 --n 2 [--save] --out OURS.bin   # Φ, ρ_1, ρ_2 (store optional)
phi/make_phi.sh                                         # Φ_3 and Φ_2 files
```

The run scripts change into their own folder first. The programs of `faddeev/`, `srg/`, `tnf/`, `he4/` and `li6/`
are meant to be started from their folder, and the paths in the namelist inputs are relative to it. The READMEs of
the folders list the commands for the other parts.

Only sources, inputs and run scripts are under version control. Potential tables, wave functions, densities, logs
and executables are written by the codes and ignored by git. The reference densities are not included either;
they have to be downloaded separately.

### Settings

| variable | meaning | default |
|---|---|---|
| `PYTHON` | interpreter used by the run scripts and by the Makefiles of `he4/` and `li6/` | `python3` |
| `MANTLE` | checkout of DensityScattering (for `dens/`, `construct/`, `densfiles/dbrows.py`) | `DensityScattering` next to this repository |
| `DENSITIES_ROOT` | folder that holds the downloaded densities, `densities-<nucleus>/` | the folder that contains this repository |
| `RESULTS_ROOT` | folder that holds the trees of stored results (used by `file_generated.py`) | `~/Dropbox` |
| `DENS_SAVED` | store of `construct` and of the `he4/` density codes | `~/.dens-saved` |
| `INDUCTIVEN_WFDIR` | wave functions read by `construct` | `run/output` |

`PYTHON` can also be set once in a file `local.env` in the top folder (one line, `PYTHON=/path/to/python`), which
the Makefiles and the run scripts read and git ignores. The tables of antisymmetric states that `he4/` and `li6/`
keep between runs live in `he4/output/cfp`, `li6/output/cfp` and `li6/output/tower`; the Makefiles compile the
location of the repository into the programs for that, so rebuild after moving it.

Some READMEs and comments mention `inductiveN/…`, `DensityScattering/…` or `Compton-fixes/…`. These are companion
projects (notes, test suite, reaction codes) that are not part of this repository.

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
