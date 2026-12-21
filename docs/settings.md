# Settings, output files and tests

## Settings

`generateDens.py setup` writes the variables from `FC` to `THREADS`, `MANTLE` and `DENSITIES_ROOT` to `local.env` in
the top folder, one `KEY=value` per line without blanks, and with them `SETUP_HOST`, the name of the computer: on
another computer the set-up runs again. `NN_POTENTIAL_*` are added to the file by hand. The Makefiles,
`generateDens.py` and `directphi/run_rho2.sh` read it. `RESULTS_ROOT`, `DENS_SAVED` and `GENDENS_WFDIR` are
environment variables, and `file_generated.py` takes `DENSITIES_ROOT` from the environment as well.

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
| `DENSITIES_ROOT` | folder that holds the downloaded densities, `densities-<nucleus>/` | the one the set-up finds or is given, else none |
| `RESULTS_ROOT` | folder that holds the stored results (used by `file_generated.py`) | `~/Dropbox` |
| `DENS_SAVED` | store of `construct` (`--save`) | `~/.dens-saved` |
| `GENDENS_WFDIR` | wave functions read by `construct` | `run/output` |

The tables of antisymmetric states are kept between runs in `directphi/output/cfp` and `directphi/output/tower`
(`hobasis/output/cfp` only when `hobasis/a3_tnf` is run by hand without a folder). The Makefiles compile the location of the repository into the programs for this, so rebuild
after moving it.

## Output files

Output, here for ⁶Li; the other nuclei have `3H-output/`, `3He-output/` and `4He-output/` (the folders can be
changed with `PHI_DIR` and `DENSITY_DIR`):

```
6Li-output/phi-N_max=8-omegaH=16-lambdaSRG=1.880-LambdaCut=450-srg3=from32-large.h5                  Φ
6Li-output/densities/rho-n=2-N_max=8-omegaH=16-lambdaSRG=1.880-LambdaCut=450-srg3=from32-large.bin   moments of ρ₂(q), valid for all q
6Li-output/densities/twobody-6Li.060MeV-125deg. … -back3N.h5                                         density file, downloaded layout
6Li-output/work/<parameters>/                                                                        namelists, logs, intermediate files
```

The Φ file is HDF5. It contains the amplitudes as the programs wrote them, the parameters of the calculation
(nucleus, model space, interaction with the sha256 of the potential file, SRG), the results (energy, kinetic
energy, residual, memory, time), the inputs and logs, and the date, computer, compiler and revision of the
repository. Each density file carries the parameters of its Φ and its kinematics, as the HDF5 attribute
`generateDens` or as a file `FILE.json` next to it.

The ⁴He and ⁶Li amplitudes are coefficients in the antisymmetric three-nucleon states stored in
`directphi/output/cfp`. These states are eigenvectors of a degenerate eigenvalue and can come out differently on
another computer. The Φ file therefore records the sha256 of every table, and `density` refuses a Φ whose tables are
not those on disk. To use such a Φ file on another computer, copy the `cfp` folder and the SRG folder (`show FILE`
names it) with it; `density` compares the SRG files as well.

The script does not yet write the one-nucleon density of ⁴He and ⁶Li in the downloaded layout. For ³He and ³H it writes
the densities in the format of `construct/`; `construct/write_densfiles.py` converts them and needs the downloaded
files as templates.

A Φ or density file that is not converged is written with a warning: the solvers print `WARNING: not converged` or
`WARNING: not a bound state`, the text is kept with the stored Φ (`show FILE`), and `density` repeats it.

A three-nucleon SRG folder belongs to the blocks in `cfp` it was made with. The script keeps their sha256 in
`BLOCKS.json` in the folder, from its first use on, and stops if a block has changed. It also stops if the set was made
with another bare NN potential. New SRG files carry a checksum of it; for older sets the script compares the lowest bare
energy of the small channels once (4 to 10 s) and keeps the result in `BLOCKS.json`.

Options that do not fit the nucleus or each other, and values that would be ignored or rounded, are errors.

Another NN potential can be given with `--potential FILE`. The file has the format of `SPEC.md` Sec. 3, on the
mesh `radial_mesh(200, 48, 5, 10, 36)` for ⁴He and ⁶Li and on `nn/data/mesh_44_20_1_7_35.dat` for ³He and ³H. The files
derived from it are kept in a folder named after its sha256, and the names of Φ and density files carry its label and the
first ten digits of the sha256. The three-nucleon force remains the N²LO force with
Λ = 450 MeV.

## Tests

```
python3 generateDens.py build
python3 tests/run_tests.py
```

runs in about 20 s and needs no input files; use the `PYTHON` of `local.env` if that is not `python3`. It solves the Faddeev
equation for the Malfliet–Tjon I-III and V potentials and for the Reid soft-core potential, computes the matrix of the
three-nucleon force in the oscillator basis in two ways, and solves for Φ₃ of three, four, six, eight and ten nucleons
bound by an oscillator force, for which the energy is known in closed form, and for three and four nucleons also the
form factors of Φ₃, Φ₂ and Φ₁. Further tests check the warnings and the refusal of files that do not fit together
(`checks`, `convergence`, `srg`, `scripts`, `construct`), and when `generateDens.py` repeats a step (`driver`). One test reads the sources instead
(see below). Each number is compared with the value
this code gave before (to the digits a change of compiler or thread number may move), with the published value where
there is one [11], with the exact value, or with an identity (⟨H⟩ = E, both routes give one matrix). The exit status
is the number of failed comparisons. The comparisons with the downloaded densities need those files and are in
`VALIDATION.md`.

The Fortran sources are free-form Fortran 2018: modules with `implicit none`, explicit interfaces and `intent` for
every argument, kinds by name, no GOTO, COMMON block, statement label or other construct of fixed-form Fortran.
They compile without warnings under `-std=f2018 -Wall -Wextra -Wimplicit-interface`, which admits no extension of
the language, and every module, procedure and Python function starts with a comment that says what it does. The
test `sources` keeps this so. The exception is outside this repository: the two files that `construct/` compiles
from DensityScattering are fixed-form Fortran with their own flags (`dens/Makefile`). `make -C faddeev debug`
builds the Faddeev code with run-time checks.
