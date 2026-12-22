# generate-dens

Fortran and Python codes that solve for the ground states of ³H, ³He, ⁴He and ⁶Li with chiral forces and write
transition densities for [DensityScattering](https://github.com/AlexLong152/DensityScattering): two-nucleon density
files of ⁴He and ⁶Li, and one- and two-nucleon densities of ³H and ³He.

Part 1 says how to use them, part 2 what they are good for, part 3 why we trust the numbers. The physics is in
[`docs/`](docs/README.md).

## 1. How to use

### Requirements

- Linux with gfortran and OpenMP (tested with 13.3), make, bash, GNU time (`/usr/bin/time`), LAPACK and BLAS
- Python 3 with the packages of `requirements.txt`; if they are missing, the set-up offers to install them into
  `.venv`. numpy must be the pip wheel, version 2 or later, because `hobasis/` and `directphi/` link the OpenBLAS
  with 64-bit integers inside it
- for ³H and ³He: a checkout of DensityScattering (`construct/` compiles two of its files)
- for a density file of ⁴He or ⁶Li: the downloaded two-nucleon density file of the same nucleus, energy and angle
  (`tools/DownloadDens.py` of DensityScattering fetches them; ⁶Li uses those with `Ntotmax14omegaH18`). Ours takes
  its momentum mesh, partial waves and kinematics, so a file can be written only for an energy and angle that has
  been downloaded. The set-up asks for the folder that holds `densities-<nucleus>/`

### Installation

```
python3 generateDens.py          # the first call asks for the settings and writes local.env
python3 generateDens.py build    # compiles everything, half a minute
```

### Making a density file

```
python3 generateDens.py density 6Li --Nmax 12 --angles 40 125
```

writes the two-nucleon density of ⁶Li for Compton scattering at 60 MeV, one file per angle:

```
6Li-output/densities/twobody-6Li.060MeV-125deg.dens-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax14omegaH16-srg3=from32-large-phi3-qrev-back3N.h5
```

The script skips a step whose output exists and was made from the same Φ and settings, also after an interrupted
run. It asks before it makes a Φ that is not stored (unless `phi` is given `--Nmax`) and before the FC-SRG set; the
time in the first question is that of Φ alone. All other steps start at once, and `--yes` answers both questions.

1. The SRG evolution, once per computer: the NN potential (12 min), then the three-nucleon force. For ⁶Li that is
   the FC-SRG set (see Defaults): 55 min on 16 threads, 8.9 GB of memory, 6.1 GB of disk. For ⁴He it takes 20 min.
2. The amplitudes Φ, once per nucleus and N_max. They do not depend on the probe. `phi` stops here.
3. The density file, once per energy and angle. The downloaded file is looked for only at this step, so check that
   it is there before a long run.

⁶Li on 16 threads (20 Dec 2026). The file name carries `Ntotmax` = N_max + 2.

| N_max (`Ntotmax`) | E (MeV) | Φ and the first file | each further file | peak memory | disk |
|---|---|---|---|---|---|
| 6 (08) | −29.2318 | 27 s | 23 s | 1.2 GB | 0.13 GB |
| 8 (10) | −30.3448 | 56 s | 40 s | 1.2 GB | 0.5 GB |
| 10 (12) | −30.8705 | 2.3 min | 63 s | 1.4 GB | 1.7 GB |
| 12 (14) | −31.1174 | 7.6 min | 86 s | 3.7 GB | 3.9 GB |
| 14 (16) | −31.2399 | 24 min | 109 s | 9.6 GB | 7.0 GB |

Without `--Nmax`, `density` uses the stored Φ with the largest N_max. If there is none, it proposes the largest
N_max that fits into the free memory (at most 12 for ⁶Li) and asks.

### Defaults

| | ³H, ³He | ⁴He | ⁶Li |
|---|---|---|---|
| state | J = 1/2⁺ | J = 0⁺, T = 0 | J = 1⁺, T = 0 |
| Φ₃ from | Faddeev equation in momentum space | Jacobi oscillator basis, ħω = 24 MeV | Jacobi oscillator basis, ħω = 16 MeV |
| forces | bare | SRG to λ = 1.88 fm⁻¹ | SRG to λ = 1.88 fm⁻¹ with FC-SRG 32→16 |
| photon energy | `--energy` required | `--energy` required | 60 MeV |

The forces are the SMS N⁴LO⁺ NN potential with Λ = 450 MeV [1], the N²LO three-nucleon force [2–4] and the Coulomb
force. For ³H and ³He the default c_E = −0.384809 (`--set fit`) is 0.3 % from the published −0.38595 (`--set pub`),
so that E(³He) equals the energy quoted with the reference densities. For A ≥ 4 the SRG transformation is undone in
the density file up to the three-nucleon level.

FC-SRG (frequency-converted SRG) is our name for evolving the three-nucleon SRG once at ħω = 32 MeV and converting
it to the ħω of the calculation [12]. ⁶Li does not converge without it (part 3), so it is the default for ⁶Li and
the set-up intended for heavier nuclei; the density programs stop at A = 6 for now.
[`docs/fc-srg/fc-srg.pdf`](docs/fc-srg/fc-srg.pdf) is a short guide to it.

### Other commands and options

```
python3 generateDens.py phi 6Li --Nmax 10                     # Φ only
python3 generateDens.py density 6Li --angles 40 125           # density files from the stored Φ
python3 generateDens.py density 4He --Nmax 14 --energy 133 --angles 60
python3 generateDens.py density 3He --energy 60 --angles 180  # ρ₁ of ³He in the format of construct/ (docs/filing.md)
python3 generateDens.py list                                  # stored Φ: N_max, ħω, energy, SRG
python3 generateDens.py show FILE                             # parameters stored with a Φ or a density file
python3 generateDens.py status                                # settings and what has been built
```

| option | meaning |
|---|---|
| `--omega W` | ħω in MeV. For ⁶Li the FC-SRG set is converted to W. |
| `--srg-direct` | No FC-SRG: the three-nucleon SRG is evolved at ħω itself (24 MeV unless `--omega` is given). This was the ⁶Li set-up before FC-SRG. |
| `--srg-omega W`, `--srg-cuts` | Source energy and N cuts of the FC-SRG set (⁶Li: 32 MeV, `large`). `--srg-omega 32` turns FC-SRG on for ⁴He. |
| `--potential FILE` | Another NN potential, in the format of `SPEC.md` Sec. 3. Its files carry its name and the start of its sha256. `density` without this option uses the standard potential only. |
| `--rho3` | Also the moments of ρ₃(q) for all states (29 GB at N_max = 10). |
| `--all-natural` | Keep all natural states of ρ₃ and all multipoles (default: weight above 1e-8, multipoles up to 8, which changes the density file by about 1e-5). |
| `--threads N`, `--yes`, `--force` | Threads; no questions; repeat the Φ and density steps whose output exists. |

`density` only uses a stored Φ whose set-up matches the options, and lists the others. `--help` of each command
has the remaining options.

### Running DensityScattering on the file

The two-nucleon files of ⁴He and ⁶Li have the datasets, attributes and storage of the downloaded ones, so the
two-nucleon kernels read them unchanged (³H and ³He: [`docs/filing.md`](docs/filing.md)). For `Compton.2n`, line 4
of `input.dat` is the absolute path of the file, and lines 1 and 2 are its energy and angle:

```
60 60 10                   omegaLow, omegaHigh, omegaStep
125 125 15                 thetaLow, thetaHigh, thetaStep
output.dat
'/absolute/path/to/the/density/file.h5'
cm_ymmetry_verbos          frame, symmetry, verbosity of STDOUT
Odelta2_j12max=2           Calctype, maximal total ang mom in (12) subsystem
14 2                       NP12A, NP12B
1.1 5.0 15.0               P12A, P12B, P12C
2 50                       AngularType12,(Nordth12 OR Nanggrid12),Nthbins12,Nordphi12,Nphibins12
COMMENTS:_v2.0
```

`./twobodyvia2Ndensity.Compton input.dat` runs on one core and takes 5 to 10 min for ⁶Li at Odelta2, 20 to 40 min
at Odelta4. The three-nucleon kernels read the natural states of ρ₃ instead ([`docs/by-hand.md`](docs/by-hand.md));
with FC-SRG that file has version 2, which `3n-core` does not read yet. `file_generated.py` files a density or a
result next to the downloaded ones, under a name that marks it as generated ([`docs/filing.md`](docs/filing.md)).

### Output, settings, tests

```
6Li-output/phi-N_max=….h5         Φ with the parameters, energy, logs and provenance of its calculation (HDF5)
6Li-output/densities/             density files, and the moments of ρ₂(q), which serve all momentum transfers
6Li-output/work/<parameters>/     namelists, logs and intermediate files of every step
directphi/output/                 SRG sets and tables of antisymmetric states, shared by all runs
```

A Φ of ⁴He or ⁶Li is tied to the tables in `directphi/output/cfp`, which can differ between computers, and to its
SRG files. Copy `cfp` and the SRG folder (`show FILE` names it) along with a Φ file; `density` refuses a Φ whose
tables or SRG files differ.

`local.env` holds the settings: compiler, libraries, `PYTHON`, `THREADS`, the output folders, and the locations
of DensityScattering and of the downloaded densities. `python3 generateDens.py setup` rewrites it, and
[`docs/settings.md`](docs/settings.md) lists the variables.

```
python3 tests/run_tests.py       # 20 s, needs no input files
```

Use the `PYTHON` of `local.env` in place of `python3` if the set-up made `.venv`. The test `sources` needs the git
checkout.

### Directory layout

```
docs/               documentation; docs/direct-phi/ is the note on the method, docs/fc-srg/ the guide to FC-SRG
nn/                 SMS N⁴LO⁺ NN potential on a momentum mesh
srg/                SRG evolution of the NN potential
tnf/                N²LO three-nucleon force in partial waves
faddeev/            A = 3: Φ₃ from the Faddeev equation
run/                inputs of the Faddeev runs
phi/                phi_io.py: the Faddeev wave function as a Φ₃ file
construct/          A = 3: Φ₂, Φ₁, ρ₁ and ρ₂ from Φ₃ (modules in dens/)
hobasis/            Jacobi oscillator basis and the three-nucleon force in it
directphi/          A ≥ 4: Φ₃ in the oscillator basis, Φ₂, Φ₁, densities, three-nucleon SRG and FC-SRG
bisection/          prototype for antisymmetric states from two halves; not used by generateDens.py
inductiveApproach/  notes on the earlier route through the A-nucleon wave function; its code was removed
tests/              regression tests
```

Git tracks sources, inputs, run scripts and documentation. Everything the codes write is ignored.

## 2. What it is good for

- Reaction calculations in the density formalism [5, 6] take the nucleus from transition densities, which are
  normally downloaded. These codes compute Φ and the moments of the densities from the Hamiltonian for any model
  space, in minutes on a workstation. The moments hold all momentum transfers; a density file is written for an
  energy and angle that has a downloaded file as a template.
- They solve for the amplitude Φ₃ of three active nucleons and never build the A-nucleon wave function
  ([`docs/direct-phi/directphi.pdf`](docs/direct-phi/directphi.pdf)). For ⁶Li at N_max = 8, Φ₃ with its tables took
  51 s and 1.7 GB on 6 Dec 2026; the eigenvalue problem alone now takes 2.6 s and 0.24 GB. The route through the
  six-nucleon wave function takes 19.5 min and 54 GB and gives the same numbers.
- Φ and the moments of the densities are stored, so a further energy or angle costs one to two minutes.
- Two kinds of density cannot be downloaded: the three-nucleon density, and two-nucleon densities with the SRG
  transformation undone at the three-nucleon level. The downloaded ⁶Li files undo it for pairs only [7].
- The results are an independent check of the downloaded files.

## 3. Why we trust the results

| check | result |
|---|---|
| ³He and ³H: the 29 downloaded one-nucleon density files of each | reproduced to 1e-5 (largest entry 0.34); 2e-5 with the published c_E |
| ⁶Li at N_max = 6 and 8: Φ₃ against the six-nucleon wave function | energy, Φ₃ and densities agree to 3e-10 |
| ⁴He: Φ₃ against the four-nucleon wave function | energy to ten digits, two-nucleon densities to 2e-10 |
| A = 3 to 10 bound by an oscillator force | energy (A = 3, 4, 6, 8, 10) and form factors (A = 3, 4) equal the closed-form values (`tests/run_tests.py`) |
| ⁴He with FC-SRG | −28.268 MeV, the same to 1 keV for ħω = 16 to 24 MeV; experiment −28.296 MeV |
| ⁶Li energy at N_max = 12, 14, 16 | −31.117, −31.240, −31.302 MeV; published for this Hamiltonian −31.32(6) MeV [3] |
| ⁶Li: our pair-level density against the downloaded files | Compton cross section at 60 MeV, 40° within 0.4 % |

The full tables are in [`docs/results.md`](docs/results.md) and `VALIDATION.md`. Two differences from the ³He
reference calculation are unexplained: 3e-5 in the norm, and 1.4 keV in the energy with the published constants.

### ⁶Li convergence

![⁶Li convergence with N_max, FC-SRG against the standard SRG](docs/figures/6Li-convergence.png)

With the standard SRG, evolved at the ħω of the calculation (24 MeV), the oscillator space of the three-nucleon SRG
is too small. ⁶Li ends 1.8 MeV above the published energy [3] and above its own α + d threshold, and the
two-nucleon Compton amplitude drifts by 1 % per step of N_max. With FC-SRG each energy step is half the one before,
the energy at N_max = 16 lies within the uncertainty of the published one, and the amplitude changes by 0.02 % from
N_max = 12 to 14.

The density at low pair momentum is not converged in either set-up. From N_max = 12 to 14 it grows by 2.5 % with
FC-SRG and by 4.3 % with the standard SRG; the Compton amplitude changes far less. The cross section at 60 MeV
changes per step of N_max by

| | N_max | at 1° | at 180° |
|---|---|---|---|
| standard, ħω = 24 MeV | 8 → 10 → 12 | −0.78 %, −0.69 % | −1.42 %, −1.19 % |
| FC-SRG 32→16 | 10 → 12 → 14 | +0.24 %, +0.01 % | −0.21 %, −0.34 % |

We do not extrapolate in N_max. Two points are open: the steps at back angles are small but do not shrink, and the
cross section has been calculated at ħω = 16 MeV only (the amplitude at 16 and at 18 MeV differs by 0.9 % at
N_max = 12). See [`docs/fc-srg/fc-srg.pdf`](docs/fc-srg/fc-srg.pdf).

### ⁶Li Compton scattering against experiment

![⁶Li Compton scattering against experiment](docs/figures/6Li-compton-vs-experiment.png)

The calculation (one- and two-nucleon currents, two-nucleon density of N_max = 14, downloaded one-nucleon density)
disagrees with the data [13, 14]. The
60 MeV data lie 13 % below it, the 86 MeV data 10 to 78 % above it. We do not think the densities are the cause:

- The model space moves the cross section by at most 0.8 %, and our density and the downloaded one give results
  within 3 % of each other (dashed line).
- The data are below the calculation at one energy and above it at the other, so no change of the nucleon
  polarisabilities or of the order of the kernels removes both. The three-nucleon kernel changes the result by
  less than 0.1 %.
- The measured cross section is about as large at 86 MeV as at 60 MeV (ratio 0.84 to 1.19), while the calculated
  elastic one falls to 0.56 to 0.67 of its 60 MeV value. ⁶Li breaks up at 1.47 MeV and has an excited state at
  2.19 MeV, the beam had an energy spread of 6 %, and Ref. [14] puts the inelastic part at 1 to 25 % of the elastic
  yield and neglects it. We suspect inelastic strength in the 86 MeV data.
- At 60 MeV the difference looks like a normalisation. The calculation omits the coherent propagation of the
  nucleus between the two photons and truncates the two-nucleon currents, and the data have a normalisation
  uncertainty of their own.

Numbers and fits are in [`docs/compton-6Li.md`](docs/compton-6Li.md).

## Documentation

- [`docs/fc-srg/fc-srg.pdf`](docs/fc-srg/fc-srg.pdf): guide to FC-SRG, how to use it, how to check a result and why it
  works
- [`docs/method.md`](docs/method.md): interaction, model space and the steps of the calculation
- [`docs/direct-phi/directphi.pdf`](docs/direct-phi/directphi.pdf): note on solving for Φ₃
- [`docs/results.md`](docs/results.md), [`docs/timings.md`](docs/timings.md): energies and comparisons with the
  downloaded densities; time and memory of every step
- [`docs/compton-6Li.md`](docs/compton-6Li.md): ⁶Li Compton scattering against experiment
- [`docs/by-hand.md`](docs/by-hand.md), [`docs/settings.md`](docs/settings.md),
  [`docs/filing.md`](docs/filing.md): running the programs by hand; settings, output files and tests; filing
  generated files
- `VALIDATION.md`, `SPEC.md`: comparison with the downloaded ³He and ³H densities; conventions and file formats

Every code folder except `dens/`, `run/` and `tests/` has its own README.

## References

The numbers are those of [`docs/references.md`](docs/references.md), which has the titles.

- [1] P. Reinert, H. Krebs, E. Epelbaum, Eur. Phys. J. A 54, 86 (2018), [arXiv:1711.08821](https://arxiv.org/abs/1711.08821).
- [2] P. Maris et al. (LENPIC), Phys. Rev. C 103, 054001 (2021), [arXiv:2012.12396](https://arxiv.org/abs/2012.12396).
- [3] P. Maris et al. (LENPIC), Phys. Rev. C 106, 064002 (2022), [arXiv:2206.13303](https://arxiv.org/abs/2206.13303).
- [4] H. Le, J. Haidenbauer, U.-G. Meißner, A. Nogga, [arXiv:2308.01756](https://arxiv.org/abs/2308.01756).
- [5] H. W. Grießhammer, J. A. McGovern, A. Nogga, D. R. Phillips, Few-Body Syst. 61, 48 (2020),
  [arXiv:2005.12207](https://arxiv.org/abs/2005.12207).
- [6] H. W. Grießhammer, J. Liao, J. A. McGovern, A. Nogga, D. R. Phillips,
  [arXiv:2401.16995](https://arxiv.org/abs/2401.16995).
- [7] X.-X. Sun, H. Le, U.-G. Meißner, A. Nogga, [arXiv:2512.15454](https://arxiv.org/abs/2512.15454).
- [12] R. Roth, A. Calci, J. Langhammer, S. Binder, Phys. Rev. C 90, 024325 (2014),
  [arXiv:1311.3563](https://arxiv.org/abs/1311.3563).
- [13] L. S. Myers et al., Phys. Rev. C 86, 044614 (2012).
- [14] L. S. Myers et al., Phys. Rev. C 90, 027603 (2014), [arXiv:1405.5049](https://arxiv.org/abs/1405.5049).

## Citing and licence

`CITATION.cff` has the data of this repository; please cite the papers above for the methods and the densities.
MIT licence, see `LICENSE`. The files in `nn/port/` are an unmodified copy from the BUQEYE `scattering-emulators`
repository and carry their own MIT licence (`nn/port/LICENSE`).
