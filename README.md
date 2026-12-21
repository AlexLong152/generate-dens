# generate-dens

Fortran and Python codes that calculate the ground states of ³H, ³He, ⁴He and ⁶Li from chiral interactions, and
from them the transition densities used by the reaction code
[DensityScattering](https://github.com/AlexLong152/DensityScattering).

In the density formalism [5, 6] the nucleus enters a reaction calculation through one- and two-nucleon transition
densities. These are usually downloaded as files that were computed elsewhere from Faddeev or no-core shell model
wave functions. The codes here calculate them from the Hamiltonian: the semilocal momentum-space (SMS) chiral NN
potential at N⁴LO⁺ [1], the N²LO three-nucleon force [2] and the Coulomb force, with Λ = 450 MeV. We use them to
check the downloaded files and to obtain the amplitudes Φ_n, from which we make densities that cannot be
downloaded, such as those with three active nucleons.

The method is described in [`doc/directphi.pdf`](doc/directphi.pdf); the LaTeX source is in the same folder.
`VALIDATION.md` has the comparison with the downloaded ³He and ³H densities and `SPEC.md` the conventions and file
formats. Every code folder has its own README.

## Requirements

- gfortran with OpenMP (we use 13.3), LAPACK and BLAS.
- Python 3 with numpy, scipy, sympy, h5py, hdf5plugin and f90nml (`requirements.txt`). numpy has to be the pip
  wheel, because `hobasis/` and `directphi/` link the OpenBLAS with 64-bit integers that is shipped inside it.
- A checkout of DensityScattering. `construct/` compiles two of its files (Lebedev–Laikov grids, Clebsch–Gordan
  coefficients).
- The downloaded density files of the nucleus. Our density files are written in their layout, with the momentum
  mesh and the labels of the downloaded file of the same energy and angle.

The Fortran programs do not link HDF5. The density files are written from Python with h5py and hdf5plugin.

## Installation

```
python3 generateDens.py          # first call: asks for the settings
python3 generateDens.py build    # compiles all folders, about half a minute
```

The first call looks for the compiler, the libraries, the Python modules, DensityScattering and the downloaded
densities, and asks for the output folders and the number of threads. It writes the answers to `local.env`, which
git ignores and which can be edited by hand (see Settings). If Python modules are missing it asks whether to
create an environment in `./.venv`, and does so only after the answer `y`.

## Example

To make the two-nucleon density of ⁶Li for Compton scattering at 60 MeV and 125°, with N_max = 8:

```
python3 generateDens.py density 6Li --Nmax 8 --energy 60 --angles 125
```

Everything else takes its default:

- State: the ground state of ⁶Li, J = 1⁺, T = 0.
- NN potential: SMS N⁴LO⁺ with Λ = 450 MeV [1]. The np, pp and nn potentials are averaged with weights 1/3, and
  the Coulomb force acts in the pairs with isospin 1 with the weight 1/3. `--potential FILE` takes another
  potential.
- Three-nucleon force: N²LO with Λ = 450 MeV, c₁ = −1.23, c₃ = −4.65, c₄ = 3.28 GeV⁻¹, c_D = 0.8918 and
  c_E = −0.38595 [2–4]. It cannot be changed from the command line.
- SRG: λ = 1.88 fm⁻¹, also fixed. The NN force is evolved in the two-nucleon space, and the NN and three-nucleon
  forces together in the three-nucleon space. Induced three-nucleon forces are therefore kept, and induced forces
  of four and more nucleons are neglected.
- Basis: Jacobi oscillator states with ħω = 24 MeV (`--omega`). Without `--Nmax` the script takes the largest
  N_max for which a Φ is stored.
- Density file: photon energy 60 MeV if `--energy` is not given. The SRG transformation is undone with clusters
  of up to three nucleons. The momentum mesh and the partial waves are those of the downloaded file.
- Threads: `THREADS` of the settings, or `--threads N`.

Before the first ⁴He or ⁶Li calculation on a computer the forces are evolved with the SRG. This takes about half an
hour with 10 threads (NN potential 12 min, three-nucleon force 19 min). It is done once for a potential and ħω; the
files are kept in `hobasis/output/` and `directphi/output/` and are used for both nuclei and every N_max.

The calculation itself then takes the following times and memory (16 threads, measured on 20 Dec 2026).
`Ntotmax` = N_max + 2 is the number in the name of the density file.

| N_max (`Ntotmax`) | Φ₃ | Φ₂, Φ₁, moments of ρ₁(q), ρ₂(q) | moments of ρ₃(q) | density file, one angle | disk space during the run | total time without the SRG evolution |
|---|---|---|---|---|---|---|
| 6 (08) | 1 s, 0.1 GB | 1 s, 0.1 GB | 3 s, 0.1 GB | 11 s, 0.6 GB | 0.1 GB | 15 s |
| 8 (10) | 3 s, 0.2 GB | 2 s, 0.4 GB | 12 s, 0.1 GB | 13 s, 0.6 GB | 0.5 GB | 29 s |
| 10 (12) | 11 s, 0.9 GB | 5 s, 1.4 GB | 55 s, 0.4 GB | 16 s, 0.7 GB | 1.4 GB | 1.4 min |
| 12 (14) | 39 s, 3.0 GB | 12 s, 3.7 GB | 3.9 min, 0.8 GB | 19 s, 0.9 GB | 2.9 GB | 5.1 min |

The total is the time from nothing to the first density file. The moments of ρ₃(q) are those between the natural
states of ρ₃ with a weight above 1e-8 and with multipoles up to 8; the density file changes by about 1e-5 against
all states and multipoles (`--all-natural`: 104 s and 2.6 GB of disk at N_max = 10, 19 min and 11 GB at N_max = 12).
`--rho3` writes the moments for all states of the basis: 0.7, 5, 29, 131 GB. Φ₃, Φ₂, Φ₁ and the moments are made
once for an N_max, so a further angle or energy needs only the density file. The times at ħω = 16 MeV
(`--srg-omega 32`, next section) and up to N_max = 16 are in the section Timings. The
downloaded ⁶Li file of the same energy and angle has to be in `DENSITIES_ROOT/densities-6Li/2Ndensities/60MeV/`.
For the command above the output is

```
6Li-output/densities/twobody-6Li.060MeV-125deg.dens-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax10omegaH24-phi3-qrev-back3N.h5
```

To use the file, go to `Compton.2n` in DensityScattering and put its absolute path into line 4 of `input.dat`.
Lines 1 and 2 must have the energy and the angle of the file:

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
./twobodyvia2Ndensity.Compton input.dat
```

The amplitudes are written to `output.dat`; the run takes about five minutes. The other lines of `input.dat` are
explained in the README of DensityScattering.

⁴He takes the same command and the same defaults (state J = 0⁺, T = 0). The energy has to be given, as one of
the energies of the downloaded ⁴He files:

```
python3 generateDens.py density 4He --Nmax 14 --energy 133 --angles 60
```

writes `4He-output/densities/twobody-4He.133MeV-060deg.dens-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax14omegaH24-phi3-back3N.h5`.
The lowest configuration of ⁴He has no oscillator quanta, so `Ntotmax` = N_max.

| N_max (`Ntotmax`) | Φ₃ | Φ₂, Φ₁, moments of ρ₁(q), ρ₂(q) | moments of ρ₃(q) | density file, one angle | disk space during the run | total time without the SRG evolution |
|---|---|---|---|---|---|---|
| 10 (10) | 0.3 s, 0.1 GB | 1 s | 1 s | 11 s, 1.8 GB | 0.02 GB | 13 s |
| 12 (12) | 1 s, 0.1 GB | 1 s | 1 s | 14 s, 1.8 GB | 0.03 GB | 17 s |
| 14 (14) | 3 s, 0.2 GB | 3 s | 3 s | 10 s, 1.8 GB | 0.07 GB | 19 s |

Φ₃ of ⁴He alone is cheap up to N_max = 20 (17 s and 2.4 GB; Φ₂ and Φ₁ 47 s). Before 20 Dec 2026 the disk space for the
moments of ρ₃(q) limited a density file (11 GB at N_max = 14); between the natural states they take 0.07 GB there.

## Usage

```
python3 generateDens.py phi 6Li --Nmax 10                     # Φ only
python3 generateDens.py density 6Li --angles 40 125           # density files at 60 MeV from the stored Φ
python3 generateDens.py density 6Li --rho3                    # also the moments of ρ₃(q)
python3 generateDens.py phi 4He --Nmax 14                     # Φ of ⁴He
python3 generateDens.py density 4He --energy 133 --angles 60  # density file of ⁴He from the stored Φ
python3 generateDens.py phi 3He                               # Φ₃ of ³He (the Faddeev wave function)
python3 generateDens.py density 3He --energy 60 --angles 180  # ρ₁ of ³He
python3 generateDens.py list                                  # stored Φ with N_max, ħω, energy, potential
python3 generateDens.py show FILE                             # parameters stored with a Φ or a density file
python3 generateDens.py status                                # settings and what has been built
```

`python3 generateDens.py --help` lists all options.

Φ_n is the state of the nucleus and does not depend on the probe, its energy or the angle. `phi` therefore
calculates it once for a nucleus, a model space and an interaction, and `density` makes all densities from the
stored file. Without `--Nmax`, `density` takes the stored Φ with the largest N_max. If nothing is stored it
proposes the largest N_max that fits into the free memory and asks before it starts.

### ⁶Li at ħω = 16 MeV

```
python3 generateDens.py phi 6Li --Nmax 12 --omega 16 --srg-omega 32        # Φ at 16 MeV, SRG made at 32 MeV and converted
python3 generateDens.py density 6Li --omega 16 --srg-omega 32 --angles 40 125
```

The three-nucleon SRG runs in an oscillator space whose cuts were chosen at 24 MeV. Below that energy the space is
too small: ⁴He comes out −27.32 MeV with the SRG done directly at 18 MeV, and −28.27 MeV with the SRG done at 32 MeV
and converted. `--srg-omega 32` makes the SRG set once at 32 MeV with larger cuts (`--srg-cuts large`, the default
with `--srg-omega`), stored for its whole space: 55 min with 16 threads, 8.9 GB of memory, 6.1 GB on disk in
`directphi/output/om32-large-full`. It then converts the set to `--omega` (`directphi/run_freqconv.sh`, 21 s,
`directphi/output/om16-from32-large`), and the solver and the density files use the converted set. The Φ and
density files carry `-srg3=from32-large` in their names; `list` shows the SRG of each stored Φ. Without
`--srg-omega`, a run at ħω other than 24 MeV prints a warning. The method and its checks are in
`directphi/README.md`, section "Three-nucleon SRG at another oscillator energy". Of 14–24 MeV, ⁶Li converges
fastest in E and A at 16 MeV (Results).

Another NN potential can be given with `--potential FILE`. The file has the format of `SPEC.md` Sec. 3, on the
mesh `radial_mesh(200, 48, 5, 10, 36)` for ⁴He and ⁶Li and on `nn/data/mesh_44_20_1_7_35.dat` for ³He and ³H. The files
derived from it are kept in a folder named after its sha256. The three-nucleon force remains the N²LO force with
Λ = 450 MeV.

Output, here for ⁶Li; the other nuclei have `3H-output/`, `3He-output/` and `4He-output/` (the folders can be
changed with `PHI_DIR` and `DENSITY_DIR`):

```
6Li-output/phi-N_max=8-omegaH=24-lambdaSRG=1.880-LambdaCut=450.h5                  Φ
6Li-output/densities/rho-n=2-N_max=8-omegaH=24-lambdaSRG=1.880-LambdaCut=450.bin   moments of ρ₂(q), valid for all q
6Li-output/densities/twobody-6Li.060MeV-125deg. … -back3N.h5                       density file, downloaded layout
6Li-output/work/<parameters>/                                                      namelists, logs, intermediate files
```

The Φ file is HDF5. It contains the amplitudes as the programs wrote them, the parameters of the calculation
(nucleus, model space, interaction with the sha256 of the potential file, SRG), the results (energy, kinetic
energy, residual, memory, time), the inputs and logs, and the date, computer, compiler and revision of the
repository. Each density file carries the parameters of its Φ and its kinematics, as the HDF5 attribute
`generateDens` or as a file `FILE.json` next to it.

The ⁴He and ⁶Li amplitudes are coefficients in the antisymmetric three-nucleon states stored in
`directphi/output/cfp`. These states are eigenvectors of a degenerate eigenvalue and can come out differently on
another computer. The Φ file therefore records the sha256 of every table, and `density` refuses a Φ whose tables
are not those on disk. To use such a Φ file on another computer, copy the `cfp` folder with it.

The script does not yet write the one-nucleon density of ⁴He and ⁶Li in the downloaded layout. For ³He and ³H it writes
the densities in the format of `construct/`; `construct/write_densfiles.py` converts them and needs the downloaded
files as templates.

## Directory layout

```
doc/          note on the method (directphi.tex, directphi.bib, directphi.pdf)
nn/           SMS N⁴LO⁺ NN potential on a momentum mesh
faddeev/      A = 3: Φ₃ from the Faddeev equation in momentum space
tnf/          N²LO three-nucleon force in partial waves
run/inputs/   input files of the Faddeev code
construct/    A = 3: Φ₂, Φ₁, ρ₁ and ρ₂ from Φ₃
dens/         modules used by construct/
phi/          reading and writing of the Φ₃ file of ³H and ³He
srg/          SRG evolution of the NN potential
hobasis/      Jacobi oscillator basis, three-nucleon force in this basis, two-nucleon density files
directphi/    A ≥ 4: Φ₃ in the oscillator basis, Φ₂, Φ₁, densities, three-nucleon SRG, files for the three-nucleon kernels
bisection/    prototype (Python): antisymmetric states from two halves, ⁸Be as (4|4); not used by generateDens.py
tests/        regression tests that need no input files
```

Git tracks sources, inputs, run scripts and the note. Everything the codes write is ignored, and the downloaded
densities are not included. Some folder READMEs describe tests whose programs were removed in December 2026; these
programs are in the git history (`git log --diff-filter=D --name-only`). `hobasis/` was called `he4/` until then.

## Method

One method serves ³H, ³He, ⁴He and ⁶Li. Φ_n is the state of the nucleus written with n active nucleons and A − n
spectators, and ρ_n is its square summed over the spectators. We solve for Φ₃; Φ₂ and Φ₁ follow from it with one
transposed step each (Φ₂ = SᵀΦ₃, Φ₁ = SᵀΦ₂), and every ρ_n(q) from its Φ_n.

Φ₃ is the lowest eigenvector of H = C(A,3) P (h₃ ⊗ 1) P (`doc/directphi.pdf`). h₃ = 3/(A(A−2)) T₃ + V_NN/(A−2) + V_3N
is the Hamiltonian of the three active nucleons with the weights that make its sum over all triples the Hamiltonian
of the nucleus, and P projects onto the amplitudes of states that are antisymmetric in all nucleons. It is a
polynomial in Q = SᵀS, whose eigenvalues are known. The basis and the Hamiltonian of the A nucleons are not
constructed; what is needed are the antisymmetric states of up to four nucleons and of the spectators. For A = 3
there is no spectator: P = 1, H = h₃ is the Hamiltonian, and Φ₃ is the wave function.

How Φ₃ is obtained, and with it whether the forces are evolved with the SRG, depends only on A. `generateDens.py`
takes both from one table of nuclei (`NUCLEI`); within the limits of `directphi/` (T = 0, A ≤ 6) a further nucleus is
a further line of it.

| | ³H, ³He | ⁴He, ⁶Li |
|---|---|---|
| Φ₃ | wave function of the Faddeev equation in momentum space, pair angular momentum j12 ≤ 5 (`faddeev/`) | lowest eigenvector of H in the Jacobi oscillator basis, Lanczos iteration (`directphi/phi3_solve`) |
| forces | bare, with their charge dependence and the point Coulomb force | evolved with the SRG to λ = 1.88 fm⁻¹, averaged over the charge states (exact for T = 0) |
| Φ₂, Φ₁, densities | at each momentum transfer (`construct/`) | once, as moments that hold all momentum transfers (`directphi/phi3_dens`) |
| density file | `construct/write_densfiles.py` | `directphi/run_rho2.sh`, with the SRG transformation undone |

The SRG is used where the basis needs it. The oscillator basis does not converge with the bare forces in the model
spaces that fit into memory, so for A ≥ 4 the NN force is evolved in the two-nucleon space and the NN and
three-nucleon forces together in the three-nucleon space. Induced three-nucleon forces are therefore kept, and
induced forces of four and more nucleons are neglected. In the density file the transformation is undone with
clusters of up to three nucleons ("SRG-and-back", Ref. [7]). In momentum space three nucleons are solved with the
bare forces and nothing has to be undone. The oscillator solver accepts 3 ≤ A ≤ 7, and for A = 3 it diagonalises
h₃ (`tests/` has this case with a force for which the result is known). ³H and ³He stay with the Faddeev equation,
which needs no SRG and keeps the charge dependence of the forces and the admixture of isospin 3/2.

The steps, in the order in which `generateDens.py` runs them:

1. **NN potential.** `nn/` tabulates the SMS N⁴LO⁺ potential for np, pp and nn on a momentum mesh. We did not find
   a complete public implementation. The np part is the Python port that comes with the BUQEYE emulators [9]
   (unmodified copy in `nn/port/`). The pp and nn ¹S₀ contact terms are printed only to three decimals in Ref. [1],
   which is too coarse, so we refitted them. The pp and nn potentials are therefore close to the original but not
   identical. For A ≥ 4 the potential is tabulated on a fine mesh, `hobasis/vnn_avg` averages it over the charge
   states, and `srg/srg_nn` evolves it with the similarity renormalisation group [8].
2. **Three-nucleon force.** `tnf/` has the partial-wave matrix elements of the N²LO three-nucleon force, Eq. (1)
   of Ref. [2], with the low-energy constants of Refs. [3, 4]. For A ≥ 4, `directphi/run_srg_om.sh` calculates
   them in the Jacobi oscillator basis (`hobasis/a3_tnf`) and evolves the three-nucleon Hamiltonian in it
   (`a3_srg_t`), channel by channel.
3. **Φ₃.** A = 3: `faddeev/` solves the Faddeev equation with the set-up of the reference calculation [2, 3, 10]:
   j12 ≤ 5, total isospin 1/2 and 3/2, point Coulomb force cut off at 20 fm. It was benchmarked against
   Malfliet–Tjon and Reid results from the literature, among them Ref. [11]. `phi/phi_io.py` writes the wave
   function as a Φ₃ file. A ≥ 4: `directphi/phi3_solve` builds the tables of antisymmetric states and finds the
   lowest eigenvector.
4. **Φ₂, Φ₁ and the densities.** A = 3: `construct/` turns Φ₃ into Φ₂ = Φ₁ and into the densities ρ₁ and ρ₂ as
   defined in Ref. [5] (routines `constructPhi` and `constructRho`). A ≥ 4: `directphi/phi3_dens` makes Φ₂, Φ₁ and
   the moments of ρ₁(q), ρ₂(q) and ρ₃(q).
5. **Density file.** A = 3: `construct/write_densfiles.py`. A ≥ 4: `directphi/run_rho2.sh` writes the two-nucleon
   density file for one energy and angle with the SRG transformation undone. It also exports the natural states of
   ρ₃ for the three-nucleon kernels.

## Results

### ³H and ³He

Two sets of constants are used. `pub` has the published values (c_E = −0.38595). In `fit`, c_E is changed by
0.3 % to −0.384809, so that E(³He) equals the energy quoted with the reference densities.

| | ³He pub | ³He fit | ³He reference | ³H pub | ³H fit | ³H reference |
|---|---|---|---|---|---|---|
| E (MeV) | −7.738245 | −7.739674 | −7.7396739 | −8.481229 | −8.482730 | −8.4831 |
| ⟨T⟩ (MeV) | 34.7168 | 34.7214 | 34.72 | 35.4554 | 35.4600 | 35.46 |
| ⟨V_NN⟩ strong + Coulomb (MeV) | −42.0065 | −42.0112 | −42.0112 | −43.4809 | −43.4856 | |
| ⟨V_3N⟩ (MeV) | −0.4485 | −0.4499 | −0.452 | −0.4557 | −0.4571 | −0.460 |
| norm in the 62 channels with j12 ≤ 5 | 0.999564 | 0.999564 | 0.999534 | 0.999614 | 0.999615 | 0.999588 |
| point proton radius (fm) | 1.77042 | 1.77025 | 1.76999 | 1.58036 | 1.58024 | |
| P_D (%), in the 62 channels | 7.220 | 7.220 | | 7.244 | 7.244 | |
| P_D (%), overlap form 3⟨ψ\|P_L\|Ψ⟩ | 7.258 | | 7.26 | 7.278 | | 7.28 |
| E with T = 1/2 only (MeV) | −7.750897 | | | −8.481787 | | exp. −8.481798 |
| P(T = 3/2) (%) | 5.5e-3 | 5.5e-3 | | 1.0e-3 | 1.0e-3 | |

The reference norm is f1bp + f1bn of the q = 0 file. The experimental E(³H) is −8.4818 MeV.

One-nucleon densities compared with all 29 bare reference files per nucleus (60 to 170 MeV, q up to 1.40 fm⁻¹,
128 entries per file, K = 0 and 1). The numbers are |ours − file|. The largest entries are 0.34 (K = 0) and 0.11
(K = 1).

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

With the set `fit` the downloaded one-nucleon files are reproduced to 1e-5 (absolute), and with `pub` to 2e-5.
The files print six or seven digits, so the agreement is not complete, and the remaining difference is
systematic. We have not found the reason for two things:

- The norm in the channels with j12 ≤ 5 is 0.999564 here and 0.999534 in the files. The S waves agree to 5e-6, and
  the excess is in the higher partial waves. None of the numerical parameters we varied changes it by more than
  5e-6.
- With the published constants ³He is 1.43 keV and ³H 1.9 keV less bound than the reference. Restricted to total
  isospin 1/2, the same constants give E(³H) = −8.4817872 MeV, within 0.011 keV of the experimental value that
  c_E was fitted to. Different values of F_π and g_A in the three-nucleon force would explain part of this but
  make other numbers worse.

`VALIDATION.md` discusses both points and describes the second implementation of each part that we wrote to
search for errors. It found none.

At single kinematic points `construct/` reproduces the downloaded ³H densities at 60 MeV, 180° to 2.1e-5 (ρ₁) and
6.1e-5 (ρ₂) of the largest value, and those of ³He at 132 MeV, 60° to 2.8e-5 and 1.2e-4.

### ⁴He

J = 0⁺, T = 0, ħω = 24 MeV, λ_SRG = 1.88 fm⁻¹:

| N_max | 8 | 10 | 12 | 14 | 16 | 18 | 20 | experiment |
|---|---|---|---|---|---|---|---|---|
| E (MeV) | −28.0726 | −28.0966 | −28.1033 | −28.1054 | −28.1063 | −28.1067 | −28.1068 | −28.296 |

The energy changes by 0.15 keV from N_max = 18 to 20. With ħω = 32 MeV and the three-nucleon SRG files made for
it the result is −28.2560 MeV at N_max = 20, 0.15 MeV lower. The ⁴He programs that were removed in December 2026 worked with a four-nucleon wave function; the
solution for Φ₃ reproduces their energies to the ten digits printed and their two-nucleon densities to 2e-10
(`directphi/README.md`). Against the downloaded bare files the density files at N_max = 14 differ by 3.7 % of the
largest entry, at the first momentum point of the ³S₁ wave, where the downloaded files jump, and by 1.1e-4 in the
rms (`VALIDATION.md`). Filed: Φ and the two-nucleon densities at 133 MeV, 60° and at 132 MeV, 0° (N_max = 14).

### ⁶Li

J = 1⁺, T = 0, ħω = 24 MeV, λ_SRG = 1.88 fm⁻¹:

| N_max | 6 | 8 | 10 | 12 | experiment |
|---|---|---|---|---|---|
| E (MeV) | −27.1563 | −28.2550 | −28.8506 | −29.1988 | −31.994 |

The energy is not converged at N_max = 12, which takes 5 min and 3.7 GB up to the first density file (Timings).

At ħω = 16 MeV, with the three-nucleon SRG made at 32 MeV with the large cuts and converted (`--srg-omega 32`).
A is the amplitude A(1,1,++) of the two-nucleon Compton amplitude at 60 MeV and 40° in 1e-4 MeV⁻¹. It comes from
the pair-level density files (U₂ only), and the last row from the files of `density` (back3N):

| N_max | 6 | 8 | 10 | 12 | 14 | 16 | |
|---|---|---|---|---|---|---|---|
| E (MeV) | −29.2318 | −30.3448 | −30.8705 | −31.1174 | −31.2399 | −31.3020 | published −31.32(6) |
| A, pair level | −11.051 | −11.394 | −11.529 | −11.574 | −11.582 | −11.573 | downloaded, N_max 12: −11.544 |
| step of A | | −3.1 % | −1.2 % | −0.40 % | −0.07 % | +0.08 % | |
| A, back3N | | −11.274 | −11.398 | −11.432 | −11.430 | | |

The last energy steps are −0.122 and −0.062 MeV. At 24 MeV with the stock SRG files they are about twice as large
(−0.212 and −0.133 MeV; A: +0.7 % per step). The conversion carries the three-nucleon part on the source states with
N ≤ 20 (`run_freqconv.sh`); with the source states up to N = 36, E is 1.4 and 3.7 keV higher at N_max 14 and 16. ⁴He with the same SRG set does not depend on ħω to 1 keV over 16–24 MeV (−28.267 to
−28.268 MeV at N_max 16). N_max 16 takes 6 min and 15.7 GB for Φ₃ (16 threads, `single = 'thc'` of `phi3_solve`). At N_max = 6 and 8 the energy, Φ₃ and
the densities agree to 3e-10 or better with a calculation through the six-nucleon wave function
(`directphi/README.md`). At N_max = 8 that calculation takes 19.5 min and 54 GB, and the solution for Φ₃ takes
2.6 s and 0.24 GB. For N_max = 10 and 12 we have filed the two-nucleon densities at 60 MeV for ten angles, Φ₃, Φ₂
and the three-nucleon density between its natural states (1834 and 3293 states).

## Timings

Wall times with 16 threads on a computer with 32 cores and 62 GB (³He: 6 Dec 2026, ⁶Li: 20 Dec 2026). For ³He the
column Φ_n gives the time to make Φ_n and the size of its file. The next columns give the time for ρ_n once Φ_n
exists, the total time from nothing, and the size of ρ_n.

³He in momentum space (Faddeev, 62 channels with j12 ≤ 5, set `fit`), at 131.857 MeV and 59.98° (q = 0.668 fm⁻¹)
with 110 directions of p⃗₃. Here ρ_n is the density at this one kinematic point.

| n | Φ_n: time, file | Φ_n → ρ_n: time | total | ρ_n |
|---|---|---|---|---|
| 1 | 0.5 s from the wave function; 6.4 GB (one array Φ₁ = Φ₂ at this q) | 2.0 s | 8.0 s | 5.9 kB (downloaded layout: 7 kB) |
| 2 | the same array | 137.5 s | 143.5 s | 4.3 GB (float64); downloaded layout 131 MB (the downloaded file: 138 MB) |
| 3 | 5.5 s (Faddeev solution; Φ₃ is the wave function); 1.8 MB | none: ρ₃ = \|Ψ⟩⟨Ψ\| | 5.5 s | the wave function |

⁶Li: wall time and peak resident memory of the four steps that `generateDens.py` runs, each timed alone on the
machine, with the three-nucleon blocks of `directphi/output/cfp` present. The steps are Φ₃ (`phi3_solve`); Φ₂ and
Φ₁ with the moments of ρ₂(q) and ρ₁(q) (`phi3_dens`); the moments of ρ₃(q) between the natural states of ρ₃
(`phi3_dens`; the third entry is the size of their file); and the two-nucleon density file for 60 MeV and 40° with
the SRG transformation undone for clusters of three nucleons (`directphi/run_rho2.sh`). The moments do not depend
on q, so a further angle or energy needs only the last step. `Ntotmax` = N_max + 2.

ħω = 16 MeV with the three-nucleon SRG made at 32 MeV and converted (`--omega 16 --srg-omega 32`):

| N_max (`Ntotmax`) | E (MeV) | Φ₃ | Φ₂, Φ₁, ρ₂(q), ρ₁(q) | ρ₃(q): time, memory, file | density file, one angle | total | peak memory | disk |
|---|---|---|---|---|---|---|---|---|
| 6 (08) | −29.2318 | 0.7 s, 0.08 GB | 0.6 s, 0.09 GB | 2.5 s, 0.06 GB, 0.07 GB | 23 s, 1.2 GB | 27 s | 1.2 GB | 0.13 GB |
| 8 (10) | −30.3448 | 2.6 s, 0.24 GB | 1.8 s, 0.38 GB | 12 s, 0.13 GB, 0.4 GB | 40 s, 1.2 GB | 56 s | 1.2 GB | 0.5 GB |
| 10 (12) | −30.8705 | 9.1 s, 0.89 GB | 4.7 s, 1.4 GB | 63 s, 0.38 GB, 1.4 GB | 63 s, 1.2 GB | 2.3 min | 1.4 GB | 1.7 GB |
| 12 (14) | −31.1174 | 37 s, 3.0 GB | 12 s, 3.7 GB | 5.3 min, 0.90 GB, 3.3 GB | 86 s, 1.4 GB | 7.6 min | 3.7 GB | 3.9 GB |
| 14 (16) | −31.2399 | 2.3 min, 9.4 GB | 32 s, 9.6 GB | 19.5 min, 1.9 GB, 5.6 GB | 109 s, 1.6 GB | 24 min | 9.6 GB | 7.0 GB |
| 16 (18) | −31.3020 | 6.2 min, 15.7 GB | 79 s, 25.4 GB | not run | | | | |

At N_max = 14 the moments of ρ₃(q) and the density file are from a run of the same day beside small jobs of at
most 4 threads. N_max = 16 ran with `single = 'thc'` of `phi3_solve`.

ħω = 24 MeV with the stock SRG files (the default):

| N_max (`Ntotmax`) | E (MeV) | Φ₃ | Φ₂, Φ₁, ρ₂(q), ρ₁(q) | ρ₃(q): time, memory, file | density file, one angle | total | peak memory | disk |
|---|---|---|---|---|---|---|---|---|
| 6 (08) | −27.1563 | 0.9 s, 0.08 GB | 0.6 s, 0.09 GB | 2.6 s, 0.06 GB, 0.07 GB | 11 s, 0.57 GB | 15 s | 0.6 GB | 0.11 GB |
| 8 (10) | −28.2550 | 2.6 s, 0.24 GB | 1.8 s, 0.38 GB | 12 s, 0.13 GB, 0.4 GB | 13 s, 0.63 GB | 29 s | 0.6 GB | 0.5 GB |
| 10 (12) | −28.8506 | 11 s, 0.89 GB | 5.0 s, 1.4 GB | 55 s, 0.35 GB, 1.2 GB | 16 s, 0.74 GB | 1.4 min | 1.4 GB | 1.4 GB |
| 12 (14) | −29.1988 | 39 s, 3.0 GB | 12 s, 3.7 GB | 3.9 min, 0.80 GB, 2.5 GB | 19 s, 0.86 GB | 5.1 min | 3.7 GB | 2.9 GB |

Φ₃, Φ₂ and Φ₁ cost the same at the two energies. At 16 MeV more natural states pass the cut (1969 against 1716 at
N_max = 12), and the density file takes longer because the states are written in the basis of the bare energy
(32 MeV, N ≤ 44).

The SRG evolution is made once and used for every N_max:

| step | time | peak memory | files |
|---|---|---|---|
| NN potential, SRG to 1.88 fm⁻¹ | 12 min (10 threads) | | |
| three-nucleon SRG at 24 MeV, stock cuts | 19 min (10 threads) | | |
| three-nucleon SRG at 32 MeV, large cuts, stored for the whole space (`--srg-omega 32`) | 55 min | 8.9 GB | 6.1 GB |
| conversion of that set to 16 MeV (`directphi/run_freqconv.sh`) | 21 s | 2.3 GB | 0.9 GB |

Against 6 Dec 2026, at ħω = 24 MeV and N_max = 10 (976 337 amplitudes in Φ₃):

| step | 6 Dec 2026 | 20 Dec 2026 |
|---|---|---|
| Φ₃ | 160 s, 5.5 GB | 11 s, 0.89 GB |
| Φ₂, Φ₁, ρ₂(q), ρ₁(q) | 26 s, 4.6 GB | 5 s, 1.4 GB |
| ρ₃(q) between the natural states | 140 s, 2.9 GB; 29.3 GB on disk for the moments in the oscillator basis | 55 s, 0.35 GB; 1.2 GB on disk |
| density file, one angle | 67 s | 16 s |
| total to the first density file | 6.6 min | 1.4 min |
| Φ₃ at N_max = 12 | 26 min, 26 GB | 39 s, 3.0 GB |

What changed is in `directphi/README.md`, sections of 19 and 20 Dec 2026. The density file of ⁶Li has 9 MB. For ³He
it is the ρ₂ row above, 138 s per point.

Only Φ₃ has to be kept. Its file (8 MB at N_max = 10) is enough to make Φ₂, Φ₁ and all densities again with
`directphi/phi3_dens`, so the moments of ρ₃(q) (1.2 GB between the natural states) need not be stored. For ⁶Li
nothing up to the moments depends on the photon energy or the angle. The kinematics enters in the last step, which
evaluates the moments at q and projects them onto the momentum mesh of the density file. In momentum space (³He,
³H), Φ is the wave function at shifted momenta, so Φ, ρ₁ and ρ₂ are calculated again for each kinematic point
(140 s) and only the wave function (5.5 s) is reused.

The density files store RHO as the downloaded files do, as float32 with the ZFP filter at a fixed accuracy of
1e-8. Before 6 Dec 2026 we wrote float64 with gzip. The ⁶Li file became 10 MB instead of 41 MB (the downloaded
one has 9.6 MB), and the stored values changed by at most 2.3e-7 of 5.4. `hobasis/tools/write_2N_h5.py` and
`construct/write_densfiles.py` still write the old form with the argument `exact`. Files that were filed before
keep their form, because their hashes are part of the names of the results computed from them.

## Running the programs by hand

`generateDens.py` runs the steps below and skips a step whose output exists. Its namelists and the log of every
step are in `{nucName}-output/work/<parameters>/`, so a step can be repeated by hand with the same input. The
programs of `faddeev/`, `hobasis/` and `directphi/` are started from the folders shown, and the paths in their
namelists are relative to these folders. The READMEs of the folders describe the inputs.

A = 3 (³He and ³H), from the top folder (`faddeev/` is compiled with the three-nucleon force of `tnf/`, see `BUILD`
in `generateDens.py`):

```
python3 nn/make_vnn.py --mesh nn/data/mesh_44_20_1_7_35.dat --lambda 450 --out nn/data/vnn_sms_n4lop_lam450.bin --ppset default
cd run; ../faddeev/fad3n_tnf inputs/sms450_3He_fit.nml      # bound state and wave function, run/output/
cd phi; python3 phi_io.py pack WFFILE OUT.h5 3He fit        # the wave function as a Φ₃ file
cd construct; GENDENS_WFDIR=DIR ./construct --energy 60 --angle 180 --Z 2 --N 1 --wfset fit --n 1 --n 2 --out OURS.bin   # Φ, ρ₁, ρ₂
```

A ≥ 4, here ⁶Li (N_max = 10 is `ntot = 12` in the namelists). ⁴He differs in the namelists (`ma = 4, twoJ = 0`,
`ntot` = N_max) and in the environment of the last step (`NUCLEUS=4He NUC_A=4 NUC_Z=2 QDIR=1 ENERGY=133` and
`TEMPLATE`, see the head of `run_rho2.sh`):

```
cd nn; python3 make_mesh.py 200 48 5 10 36 MESH; python3 make_vnn.py --mesh MESH --lambda 450 --out BARE
cd hobasis; ./vnn_avg BARE AVG 0.3333333333333333 0.3333333333333333 0.3333333333333333    # charge average
cd hobasis; ../srg/srg_nn AVG 1.88 EVOLVED UFILE 200 48 5 10 36      # NN SRG (10 min)
cd directphi; ./run_srg_om.sh 24 24                                  # three-nucleon force and SRG at ħω = 24 MeV (20 min)
cd directphi; ./phi3_solve solve.nml                                 # Φ₃ (4 min, 6 GB at N_max = 10)
cd directphi; ./phi3_dens dens12.nml                                 # Φ₂, Φ₁, ρ₂(q), ρ₁(q)
cd directphi; ./phi3_dens dens3.nml                                  # ρ₃(q) (29 GB at N_max = 10)
cd directphi; ./run_rho2.sh PREFIX 12 125 OUTDIR                     # two-nucleon density file at 60 MeV, 125°
```

`hobasis/` and `directphi/` link the OpenBLAS inside the numpy wheel. Their Makefiles find it through the
interpreter `PYTHON`; set `OBDIR` and `OBLIB` if it is somewhere else. `faddeev/` and `srg/` link `LAPACK_LIB` and
`BLAS_LIB`.

## Tests

```
python3 generateDens.py build
python3 tests/run_tests.py
```

runs in 20 s and needs no input files. It solves the Faddeev equation for the Malfliet–Tjon I-III and V potentials
and for the Reid soft-core potential, computes the matrix of the three-nucleon force in the oscillator basis in
two ways, and solves for Φ₃ of three, four and six nucleons bound by an oscillator force, for which the energy and
the form factors of Φ₃, Φ₂ and Φ₁ are known in closed form. One test reads the sources instead (see below). Each
number is compared with the value this code gave
before (to the digits a change of compiler or thread number may move), with the published value where there is
one [11], with the exact value, or with an identity (⟨H⟩ = E, both routes give one matrix). The exit status is the
number of failed comparisons. The comparisons with the downloaded densities need those files and are in
`VALIDATION.md`.

The Fortran sources are free-form Fortran 2018: modules with `implicit none`, explicit interfaces and `intent` for
every argument, kinds by name, no GOTO, COMMON block, statement label or other construct of fixed-form Fortran.
They compile without warnings under `-std=f2018 -Wall -Wextra -Wimplicit-interface`, which admits no extension of
the language, and every module, procedure and Python function starts with a comment that says what it does. The
test `sources` keeps this so. The exception is outside this repository: the two files that `construct/` compiles
from DensityScattering are fixed-form Fortran with their own flags (`dens/Makefile`). `make -C faddeev debug`
builds the Faddeev code with run-time checks.

## Settings

`generateDens.py setup` writes these to `local.env` in the top folder, one `KEY=value` per line without blanks.
The Makefiles and the run scripts read this file.

| variable | meaning | default |
|---|---|---|
| `FC` | Fortran compiler | `gfortran` |
| `PYTHON` | interpreter used by the run scripts and by the Makefiles of `hobasis/` and `directphi/` | `python3` |
| `LAPACK_LIB`, `BLAS_LIB` | libraries of `faddeev/`, `srg/` | `-llapack`, `-lblas` |
| `OBDIR`, `OBLIB` | folder and file of the OpenBLAS with 64-bit integers | inside the numpy wheel of `PYTHON` |
| `PHI_DIR`, `DENSITY_DIR` | output folders of `generateDens.py` | `./{nucName}-output`, `./{nucName}-output/densities` |
| `THREADS` | threads of a run of `generateDens.py` | number of cores, at most 16 |
| `NN_POTENTIAL_FINE`, `NN_POTENTIAL_FADDEEV` | NN potential files used instead of the tables of `nn/` (as `--potential`) | none |
| `MANTLE` | checkout of DensityScattering | `DensityScattering` next to this repository |
| `DENSITIES_ROOT` | folder that holds the downloaded densities, `densities-<nucleus>/` | the folder that contains this repository |
| `RESULTS_ROOT` | folder that holds the stored results (used by `file_generated.py`) | `~/Dropbox` |
| `DENS_SAVED` | store of `construct` (`--save`) | `~/.dens-saved` |
| `GENDENS_WFDIR` | wave functions read by `construct` | `run/output` |

The tables of antisymmetric states are kept between runs in `directphi/output/cfp` and `directphi/output/tower`
(`hobasis/output/cfp` only when `hobasis/a3_tnf` is run by hand without a folder). The Makefiles compile the location of the repository into the programs for this, so rebuild
after moving it.

## Filing generated files

We keep what our codes compute (densities, Φ files, results of the reaction codes) apart from the downloaded
densities and the stored results, but in the same directory trees, so that the existing tools find it.
`file_generated.py` copies a file to its place (`--help` gives the syntax and the target paths). It does not
overwrite, and it records every file in `GENERATED.md` at the top of the nucleus directory.

- A density goes to `densities-<nuc>/{1N,2N,3N}densities/<E>MeV/[<θ>deg/]generated-<variant>/`. Its name is that
  of a downloaded file with `generated-<variant>-` inserted after `dens-`, and `denshash` is the sha256 of the
  file. `<variant>` says how it was made (`classic`, `evolved`, `back3N`, `nat`, …). `lambdaSRG`, `Ntotmax` and
  `omegaH` are those of our calculation (`0.000`, `00`, `00` without SRG and oscillator basis).
- A Φ file goes to `densities-<nuc>/Phi/[<E>MeV/[<θ>deg/]]` and a file in one of our own formats to
  `<n>Ndensities/generated-store/`. Both keep their names.
- A result goes to `results-<nuc>/<n>bod/<E>MeV/generated-<variant>/`, in the layout of the stored results. The
  reaction code is run on the filed density, so `generated-<variant>` is part of every result name. Results of a
  kernel revision other than the original one end in `.kernel=<revision>.dat`.

## Using the densities in DensityScattering

DensityScattering has kernels for Compton scattering, pion photoproduction and pion scattering, which combine an
operator on one, two or three nucleons with the density of the nucleus. Its README explains how to build it (HDF5
with the h5z-zfp filter, MPI) and its input files.

### One- and two-nucleon kernels

Our files have the datasets, attributes and storage of the downloaded ones, so `Compton.1n`, `Compton.2n`,
`Pion.1n`, `varsub-Pion.2n` and the other one- and two-nucleon kernels read them unchanged.

1. Write the file for one energy and angle. For ⁶Li this is `generateDens.py density 6Li --energy 60 --angles 125`,
   for ⁴He `generateDens.py density 4He --energy 133 --angles 60` (by hand:
   `directphi/run_rho2.sh PREFIX NTOT ANGLE OUTDIR`). For ³He and ³H it is
   `construct/construct … --n 1 --n 2 --out OURS.bin` followed by
   `construct/write_densfiles.py OURS.bin TEMPLATE1N TEMPLATE2N OUTDIR`, where the templates are downloaded files
   of the same kinematics.
2. Put the path of the file into `input.dat` of the kernel and run it, as in the example above.
3. To keep the file and the result with the downloaded ones, file the density first, for example
   `file_generated.py density OUTDIR/twobody-….h5 6Li twobody 60 125 450 1.880 12 24 back3N`. The file then has
   the name of a downloaded file, with `generated-back3N-` after `dens-` and the sha256 as `denshash`, and the
   files of all angles are in one folder. `tools/package/runfolderTwobody.py` of DensityScattering runs all files
   of a folder and builds the output names from the density names.
4. File the result with `file_generated.py result OUT NUC 2 60 generated-back3N --log LOG --input input.dat`.

### Three-nucleon kernels

`3n-core`, `Compton.3n` and `Pion.3n` read two files written by `directphi/rho3_export` (a step of
`run_rho2.sh`), in the format of `directphi/INTERFACE.md`: `PREFIX_nat_states.bin` with the three-nucleon natural
states (SRG transformation undone), and `PREFIX_nat_rho3q.bin` with the moments of ρ₃(q) between them. The `&run`
namelist of the kernel takes them as `states` and `rho3q`, together with the energy and the angle. One pair of
files is valid for all kinematics. At N_max = 10 it has 2.6 GB; file it with `file_generated.py raw … 6Li 3 store`.

The Φ files and the moment files `*_rhoq_n<n>.bin` are not read by DensityScattering. They are what the density
files for new kinematics are made from.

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

The READMEs of the folders give further references for individual benchmarks.

## Citing

`CITATION.cff` has the data of this repository; please cite the papers above for the methods and the densities.

## Licence

MIT, see `LICENSE`. The files in `nn/port/` are an unmodified copy from the BUQEYE `scattering-emulators`
repository and carry their own MIT licence (`nn/port/LICENSE`).
