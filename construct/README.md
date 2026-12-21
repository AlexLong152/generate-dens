# constructPhi and constructRho

**In this folder since 7 Dec 2026:** the module, the driver and `write_densfiles.py`; the kernels are the modules
of `../dens/src`, which `make` compiles (`../dens/compare.py` is the reader of the `--out` files).
`../generateDens.py density 3He` runs the driver. Removed, and in the history of the repository (`git log --diff-filter=D --name-only -- construct dens run densfiles`):
the program `he3dens` and the scripts of `../dens` (`deviation.py`, `run_onebody.py`, …),
`run_inductive.sh`, `run_timing.sh`, the Faddeev inputs with more pair states (`fitj*`) and the folder
`densfiles/` with the downloaded one-nucleon files. The sections below name them where the numbers were made
with them.

Amplitudes Φ and densities ρ_n of ³He and ³H for given kinematics. Fortran module `construct_mod`
(`src/construct.f90`) with a command-line driver (`src/main.f90`, executable `construct`); `make` builds both.

```fortran
use construct_mod
type(phi_t) :: Phi
type(rho_t) :: rho1, rho2
call constructPhi(energy, angle, Z, N, Phi [, save])          ! energy in MeV, angle in degrees
call constructRho(energy, angle, Z, N, Phi, 1, rho1 [, save]) ! one-nucleon density
call constructRho(energy, angle, Z, N, Phi, 2, rho2 [, save]) ! two-nucleon density
```

Everything else is a setting: the components of the type `construct_settings` (`store`, `wfdir`, `wfset`, `mesh_nleb`,
`mesh_nth`, `mesh_nph`, `route`, `succ_nomega`, `jdens`, `lookup`, `verbose`, `pauli_forbidden_pairs`). A program fills
a variable of this type and calls `construct_configure(settings)` once before the first `constructPhi`; the module
keeps the copy `cfg`, which cannot be written from outside. The driver does this with its options.

```
./construct --energy 60 --angle 180 --Z 1 --N 2 [--n 1] [--n 2] [--save | --save-phi | --save-rho] [--fresh]
            [--wfset fit|pub] [--leb NLEB] [--mesh NTH NPH] [--store DIR] [--out FILE] [--quiet]
            [--inductive] [--omega NOMEGA] [--jdens J] [--allpairs]
```

`--allpairs` adds the pair states forbidden by the Pauli principle to the pair states of the densities; they are
needed only for a state that is not antisymmetric (`../srg/README.md`). The names in the store do not tell them:
with `--allpairs` the store is not read, and `--save`, `--save-phi` or `--save-rho` with it is an error.

Two ways to generate Φ (setting `route`): `classic` (default; eq. (uncoupled), one array for ρ_1 and ρ_2) and
`inductive` (`--inductive`; successor step C(Φ_1, Φ_1), section "Inductive generation" below).

- `energy`: photon energy ω (centre-of-mass frame), `angle`: scattering angle θ, as `omega` and `theta` of the density
  files. k along z, k′ at θ in the xz-plane, q = k − k′; ħc = 197.327 MeV fm.
- `Z, N`: (2, 1) = ³He, (1, 2) = ³H. Wave function: `../run/output/sms450_<nucleus>_fit_full.wf`
  (`wfset = 'pub'` for the other set, `../phi/README.md`).
- Sixth argument of `constructRho` (`--n`): number of active nucleons, 1 or 2 (A = 3).
- `save` (`--save`): logical, default `.false.`. Nothing is written to the store unless it is set.
- `--out FILE`: densities in the layout read by `../dens/compare.py` and `write_densfiles.py` (this folder); it
  was the layout of the earlier program `he3dens`.

`python write_densfiles.py OURS.bin TEMPLATE1N TEMPLATE2N OUTDIR` writes them in the layout of the downloaded files, with
a downloaded one- and two-nucleon file as templates (`-` for the second one: one-nucleon file only). It stops if a
template belongs to another nucleus (the nucleus in its name against 2 M_T of ours), another ω (1e-3 relative) or
another angle (1e-3 rad). A new file has the name of its template with `denshash` replaced by the sha256 of the new file;
existing files, also the templates, are not written to.

## Integration over p⃗_3

- Radial: Gauss–Legendre points with the map of the kernel code (`TRNS`: hyperbolic on (0, 4), half of the points
  below 1 fm⁻¹, linear on (4, 10) fm⁻¹), 20 + 6 points: `radial_mesh` of `../faddeev/src/quadrature.f90`. The points
  are iterated to 1e-15; `TRNS` itself stops at 1e-8, which leaves its weights accurate to 6e-7, and is not used.
- Directions: Lebedev–Laikov grid of the kernel code (`LebedevLaikovWts`), 110 points for |q| ≤ 0.70 fm⁻¹ and 194
  above; `mesh_nleb` (`--leb`) sets another size, `mesh_nth, mesh_nph` (`--mesh`) the earlier product grid.
- Clebsch–Gordan coefficients: `CG` of the kernel code (`common-densities/density-modules/clebsch.F`).

`LebedevLaikov.f` and `clebsch.F` are compiled from the DensityScattering tree (`MANTLE` in `../dens/Makefile`). They
were compared with independent implementations (Clebsch–Gordan 9e-16; radial points of `TRNS` 5e-14; orthonormality
of the spherical harmonics on the Lebedev–Laikov grids 1e-13 up to the nominal degree). `LebedevLaikov.f` is compiled
with `-fdefault-real-8 -fdefault-double-8`: most of its tables and π are written without a `D` exponent and are
single precision otherwise (sum of the weights off by 3e-8).

Convergence in the number of directions, ³H at 60 MeV, 180° (q = 0.608 fm⁻¹), largest deviation from the 974-point
grid divided by the largest value of the density:

| grid | points | ρ_1, K = 0 | ρ_1, K = 1 |
|---|---|---|---|
| Lebedev–Laikov | 50 | 1.3e-6 | 4.1e-6 |
| | 86 | 3.5e-7 | 4.4e-7 |
| | 110 | 1.2e-7 | 2.0e-7 |
| | 194 | 3.8e-8 | 7.0e-8 |
| | 302 | 1.2e-8 | 4.2e-8 |
| product 8 × 16 | 128 | 5.0e-7 | 1.5e-6 |
| product 12 × 24 | 288 | 2.5e-8 | 2.0e-7 |

ρ_2 with 110 against 194 points: 2.2e-8 of its largest value.

## Store

The folder given by the setting `store` (`--store`); if none is given, the environment variable `DENS_SAVED`, else
`~/.dens-saved`:

```
phi/Phi_Z=1_N=2_energy=60.000MeV_Theta=180.000deg_wf=sms450-fit_id=0A1B2C3D_mesh=20+6xLL110_<time stamp>.bin
rho/Rho_n=1_Z=1_N=2_energy=60.000MeV_Theta=180.000deg_wf=sms450-fit_id=0A1B2C3D_mesh=20+6xLL110_<time stamp>.bin
```

`Theta=` in the names is the scattering angle; `id=` is a fingerprint of the bytes of the wave-function file (32-bit
FNV-1a hash); `LL110` is the Lebedev–Laikov grid (a product grid appears as `8x16`). Behind the mesh follow `_jdens=J`
if `jdens` is not 5 and `_gen=inductive-LL434` for the inductive route.

Each call first looks for a file with the same name up to the time stamp (the newest is taken) and reads it;
`lookup = .false.` (`--fresh`) skips this. The names have energy and angle with three decimals, the files all digits: a
file for another energy or angle, or an incomplete one, is not used, and the result is computed. The wave-function file
is needed also for a result that is in the store. The name does not record the version of the code. Files that were
stored before the names had `id=` stay on the disk but are no longer found and read.

Sizes (207 α_2 × 56 p12 points, 26 radial p3 points): Φ 58 MB per direction (6.4 GB for 110), ρ_1 6 kB, ρ_2 4.3 GB.
Times (32 threads): Φ 0.4 s, ρ_1 2 s, ρ_2 85 s (110 directions), 195 s (194); reading all three from the store 5 s.

## Data

`phi_t`: `phi(α_2, p12, direction, ms3, M, shift, ip3)` = Φ_2^M(p12 α_2 | p⃗_3 + s q⃗, ms3 mt3) = Φ_1^M(ms3 mt3 |
p⃗_3 + s q⃗; p12 α_2), eq. (uncoupled) of the paper, s = 0, 1/3, 2/3 for shift = 1, 2, 3; ms3, M: index 1 = +1/2;
mt3 = M_T − mt12; p⃗_3 = `p3(ip3)` × `dir(:, direction)`. Meshes `p3, w3, dir, wang` (∫d³p_3 → Σ w3 p3² wang);
`wf%pg, wf%wpg` (p12), pair channels `wf%c2l, c2s, c2j, c2t`, α_2 table `wf%a2c, a2m, a2mt`; kinematics `omega`
(fm⁻¹), `theta_rad`, `q`; `file`, `loaded`.

`rho_t`: n = 1: `r1(ms3′, ms3, mt3, M′, M)` (eq. A3a: outgoing state at p⃗_3 + 2q⃗/3), `r1k(κ, ms3′, ms3, mt3, M′, M)`
(K = 1 part: integrand times the spherical component κ of p⃗_3 − k⃗/3); mt3 index 1 = proton. n = 2:
`r2(row′, row, M′, M)` (eq. A3b: incoming state at p⃗_3 + q⃗/3; real part), row = (α_2 − 1) · 56 + p12 index, zero
between different mt12. Primed = outgoing. Both are normalised to the norm of the wave function at q = 0, as the
downloaded files are.

Φ on a shell of p3 and the contribution of a shell to each density come from `../dens/src/phi_rho.f90`; the earlier
program `he3dens` used the same routines shell by shell without keeping Φ. ρ_2 is the contraction of the same array as ρ_1, with the
indices regrouped; no successor step is computed (for A = 3 with single-nucleon spectator states it is a
relabelling, test procedure of the paper, step 3).

## Inductive generation (`route = 'inductive'`, `--inductive`)

The successor step, eq. (succ) of the paper, carried out explicitly (`../dens/src/successor.f90`):

    Φ_2(x_3, x_2 | x_1) = Σ_β Φ_1[β](x_2 | x_1) Φ_1(x_3 | β).

- Φ_1(x_3 | β): the one-nucleon amplitude of the nucleus, nucleon 3 active and the pair (1,2) as spectator in the
  states β = (p12, α_2) of the wave function. It is the array from which ρ_1 is formed (eq. (uncoupled)).
- Φ_1[β](x_2 | x_1): the one-nucleon amplitude of the pair state β, nucleon 2 with x_2 and nucleon 1 with x_1:
  ⟨l (m − m_s) s m_s | j m⟩ Y_l(direction of k_1 − k_2) ⟨½ m_1 ½ m_2 | s m_s⟩ ⟨½ t_1 ½ t_2 | t m_t⟩ and
  δ(p12 − |k_1 − k_2|/2)/p12². No property of the nucleus enters.
- The result has the pair (2,3) active and nucleon 1 as spectator. The pair is expressed in its partial waves
  (eq. (succ12)): k_1 = P, k_2 = p − P/2, k_3 = −p − P/2, so that Φ_1 is needed at p12 = |3P/4 − p/2| and
  k_3 (interpolation of ψ in both momenta, tensor product of natural cubic splines), and the direction of p is
  integrated on a Lebedev–Laikov grid (`succ_nomega`, `--omega`; 434 points). The array has the layout of the classic
  one, with (2,3) in the place of (1,2) and nucleon 1 in the place of 3, and ρ_1, ρ_2 follow by the same contractions.
- The input is the one-nucleon amplitude, not the one-nucleon density: ρ_1 is summed over β and does not determine
  ρ_2 (Sec. "Absence of a successor rule for the densities" of the paper).

For a totally antisymmetric state the result is the classic array. With a truncated set of pair states β it differs
from it by the missing states (paper, "Forms of the successor", (c)): the wave-function file holds the pair states with
j12 ≤ 5 (norm 0.99956), and the successor step needs those above. Files with more pair states for the same bound
state: inputs `sms450_3He_fitj{6,7,8,10}.nml` of the Faddeev code (removed; solver output `jout`, 6 s each), used with
`--wfset fitj10`;
the densities keep the pair partial waves j12 ≤ `jdens` = 5 of the downloaded files.

`make -C ../dens check-successor [WF=file] [JDENS=5]` (reduced mesh of 13 × 26 spectator momenta):

| check | result |
|---|---|
| `ylm_table` against `ylm`, l ≤ 16 | 2.2e-15 |
| no change of pair (mode 0) against `phi_shell` | 6.4e-14 of 7.8 |
| pair (3,1) (mode 2) against pair (2,3) (mode 1) | 4e-15 of 7.8 |
| antisymmetric two-channel Gaussian state: norm of (inductive − classic)² | 7.7e-11 (other relative sign of the channels: 2.25) |

| pair states of Φ_1 up to j12 | channels | norm of inductive Φ | norm² of (inductive − classic) |
|---|---|---|---|
| 5 | 62 | 0.99912 | 2.22e-4 |
| 6 | 76 | 0.99939 | 7.8e-5 |
| 7 | 86 | 0.99944 | 4.7e-5 |
| 8 | 100 | 0.99948 | 1.9e-5 |
| 10 | 124 | 0.99949 | 5.4e-6 |

(classic: 0.99950 on this mesh; the norms and the differences are squared norms, summed over M and divided by 2).
Inner grid: the norm² of the change of Φ is 7.5e-7 from 110 to 194 points, 4.1e-8
to 302, 1.6e-9 to 434, 1.6e-10 to 590.

³He at 131.857 MeV, 59.98° (full mesh; `run_inductive.sh --save` of this folder), deviations in units of the
largest value of each density (`../dens/deviation.py --bin A.bin B.bin`):

| | gen. inductive, j12 ≤ 5 | gen. inductive, j12 ≤ 10 | gen. classic |
|---|---|---|---|
| time: Φ, ρ_2 | 259 s, 108 s | 609 s, 153 s | 0.4 s, 85 s |
| norm of Φ | 0.9991848 | 0.9995563 | 0.9995631 |
| f1bp, f1bn | 0.534609, 0.277062 | 0.534731, 0.277104 | 0.534730, 0.277105 |
| f2bnp, f2bpp | 0.629048, 0.317681 | 0.629300, 0.317723 | 0.629303, 0.317724 |
| against gen. classic: ρ_1 (K = 0, K = 1) | 2.9e-4, 2.9e-4 | 4.5e-6, 4.3e-6 | |
| against gen. classic: ρ_2 max, rms | 1.68e-4, 3.4e-7 | 1.26e-5, 2.4e-8 | |
| against gen. classic: ρ_2 values above 1e-4, 1e-5 | 824, 19 786 | 0, 162 | |
| against gen. classic: ρ_2, weighted norm ‖A − B‖/‖A‖ | 4.6e-3 | 2.2e-4 | |
| against downloaded: ρ_1 (K = 0, K = 1) | 2.7e-4, 2.9e-4 | 2.8e-5, 2.5e-5 | 2.8e-5, 2.3e-5 |
| against downloaded: ρ_2 max, rms | 2.36e-4, 3.8e-7 | 1.09e-4, 8.6e-8 | 1.22e-4, 9.6e-8 |

The largest ρ_2 difference to gen. classic for j12 ≤ 5 is the ³D1–³S1 element at p12 = 2.82 and 0.0009 fm⁻¹
(−0.0447 against −0.0472).

Independent review (`inductiveN/checks/successor_review/`, own code from the definitions of `../SPEC.md`): the arrays of
modes 1 and 2 are reproduced to 9e-15 of the largest element (³He with j12 ≤ 5 and ≤ 10, ³H; 124 200 to 146 800
elements each) with the same quadrature and interpolation; another quadrature (48 × 96 product grid) changes them by
7.9e-8 at 434 points, another interpolation (not-a-knot, quintic) by 2.4e-5 absolute (2.8e-6 of the largest element).
The antisymmetry of the wave function under exchange of nucleons 2 and 3 is violated by ½ Σ_M ∫|Ψ + P_23 Ψ|² =
6.0e-4, 2.3e-4, 6.1e-5, 1.8e-5 for j12 ≤ 5, 6, 8, 10, and this equals the squared norm of (inductive − classic) plus
the difference of the norms, as it must for a state antisymmetric in (1,2): the difference of the two generations is
a property of the truncated wave function. One defect found and corrected: points of the inner grid that exceed the
last mesh point by rounding were dropped (mode 0 at the last p12 point, 5.6e-9; mode 1 only at P = 0 exactly; no
effect on the stored arrays).

Two-body threshold π⁰ photoproduction with these densities (`inductiveN/test-densGeneration/README.md`), relative
difference of the six large amplitudes to gen. classic: 1.5e-3 to 3.1e-3 (j12 ≤ 5), 2.3e-4 to 3.0e-4 (j12 ≤ 10);
to the downloaded density 1.6e-3 to 3.2e-3, 3.3e-4 to 4.1e-4 (gen. classic: 8.8e-5 to 1.14e-4). The reaction
amplitude follows the weighted norm of the difference of the densities, not its largest element.

## ³H at 60 MeV, 180° (q = 0.6081 fm⁻¹)

```
./construct --energy 60 --angle 180 --Z 1 --N 2 --n 1 --n 2 --out ours.bin
python ../dens/compare.py ours.bin FILE1N FILE2N
```

Files (Λ = 450 MeV, N²LO 3NF, bare; `../densfiles/download/`): one-nucleon `3d90ea0b…`, two-nucleon `ec5c6c18…`
(float32, lossy ZFP compression). |downloaded − ours| divided by the largest value G of the density:

| density | values | G | max | rms | above 1e-5 | above 1e-6 |
|---|---|---|---|---|---|---|
| ρ_1, K = 0 | 32 | 0.28749 | 2.05e-5 | 7.7e-6 | 6 | 12 |
| ρ_1, K = 1 | 96 | 0.08742 | 2.38e-5 | 6.8e-6 | 16 | 28 |
| ρ_2 | 305 935 616 | 13.9295 | 6.06e-5 | 1.05e-7 | 3768 | 12 660 |

Sums: f1bp 0.286836 (file) / 0.286847, f1bn 0.558602 / 0.558608, f2bnp 0.636797 / 0.636807, f2bnn 0.320628 /
0.320640. The largest ρ_2 deviations are in ³S1–³S1, ¹S0–¹S0 and ³S1–¹S0 at p12 < 0.2 fm⁻¹.

## ³He at 132 MeV, 60°

The downloaded files with this name hold ω = 131.857 MeV, θ = 59.98° (q = 0.66801 fm⁻¹); the densities were computed
with `--energy 131.8570188509 --angle 59.9799999802` (values of the file) and are in the store under
`energy=131.857MeV_Theta=59.980deg` (the name keeps three decimals). Files: one-nucleon `3bd9b5d5…`
(`../densfiles/download/`), two-nucleon `e8f1ba5e…` (`densities-3He/2Ndensities/132MeV/60deg/`).

```
python ../dens/deviation.py ours.bin FILE1N FILE2N      # the tables of this page
```

| density | values | G | max | rms | above 1e-5 | above 1e-6 |
|---|---|---|---|---|---|---|
| ρ_1, K = 0 | 32 | 0.26976 | 2.82e-5 | 1.25e-5 | 8 | 14 |
| ρ_1, K = 1 | 96 | 0.09011 | 2.31e-5 | 7.8e-6 | 10 | 70 |
| ρ_2 | 305 935 616 | 14.8422 | 1.22e-4 | 9.6e-8 | 922 | 11 522 |

Sums: f1bp 0.534717 (file) / 0.534730, f1bn 0.277090 / 0.277105, f2bnp 0.629291 / 0.629303, f2bpp 0.317710 /
0.317724. In absolute terms the maxima are 7.616e-6, 2.081e-6 (ρ_1) and 1.808e-3 (ρ_2); `he3dens` on the product
grid gave 7.606e-6, 2.078e-6 and 1.810e-3 (`../dens/results/twobody_3He_fit_60deg.txt`). The ρ_2 maximum
is the same at q = 0 (1.886e-3 of 16.06, `twobody_3He_fit_0deg.txt`), so it does not come from the shifted
arguments. The p12 mesh of the file and ours agree to 2e-16 (points) and 3e-11 (weights).

Checks of the code (2 Dec 2026): `he3dens` before and after the move of the kernels to `phi_rho.f90` and the change
to `CG`: 6e-16, 5e-16 (ρ_1), 1.2e-15 (ρ_2) of G; `construct` against `he3dens` on the same grid: ρ_2 identical,
ρ_1 3e-15; saved and re-read results byte-identical; a Φ file written by `he3dens` in the earlier layout is read
correctly. Use of both densities in a reaction code: `inductiveN/test-densGeneration/README.md`.
