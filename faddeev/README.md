# faddeev: momentum-space Faddeev solver for ³H and ³He

**In this folder since 7 Dec 2026:** the solver (`src/`, `Makefile`). The test programs, the scripts, the check
scripts and the inputs of the benchmark and validation runs were removed and are
in the history of the repository (`git log --diff-filter=D --name-only -- faddeev`). The sections below are the record of the
equations and of the validation made with them.

Bound state of three nucleons (J = 1/2, positive parity) from the Faddeev equation in the partial-wave basis of
`../SPEC.md` Sec. 2, with charge-dependent NN forces (total isospin 1/2 and 3/2), the pp Coulomb force and a hook
for a three-nucleon force. Fortran 90, OpenMP, LAPACK.

## Files

| File | Content |
|---|---|
| `src/kinds.f90` | kinds and the constants π, ħc, nucleon mass of all programs of the repository |
| `src/sysutil.f90`, `src/lapack_interfaces.f90` | process number and renaming of a file through the C library; explicit interfaces of the LAPACK and BLAS routines called |
| `src/quadrature.f90`, `angmom.f90` | Gauss-Legendre, `radial_mesh`, splines; Clebsch-Gordan, Y_lm |
| `src/interp.f90` | local interpolation on the momentum meshes; the modes that exist (`interp_known`) |
| `src/channels.f90` | pair blocks, three-nucleon channels, explicit spin and isospin functions, recoupling |
| `src/potential.f90` | NN potential: built-in models, file of SPEC Sec. 3, Coulomb force, two-body diagnostics |
| `src/perm.f90` | permutation operator, evaluation of a partial-wave function in three dimensions |
| `src/faddeev.f90` | t-matrix, kernel, Arnoldi iteration |
| `src/observ.f90` | L-S probabilities, radii, wave-function file |
| `src/tnf_dummy.f90` | dummy `tnf_mod` (SPEC Sec. 5), the test force c_E V_NN(12) for testing the hook |
| `src/fad3n.f90` | main program |
| removed: `src/test_perm.f90`, `test_coul.f90`, `write_testpot.f90` | tests (permutation operator; matrix elements; potential file from a built-in model) |
| `Makefile` | build |
| removed: `run.sh`, `validate.sh` | one run; all validation runs |
| removed: `run_sms.sh`, `run_sms_nnfiles.sh`, `run_tnf_smoke.sh` | workflow with the SMS potential file; runs with the files of `../nn/data`; smoke test with the three-nucleon force of `../tnf` |
| removed: `checks/*.py` | independent matrix elements, Hellmann-Feynman table, reader of the wave-function file, tables from logs, comparison of potential files, sign of the tensor coupling in a potential file |
| removed: `inputs/` | inputs of the runs quoted below (the production inputs are `../run/inputs/sms450_<nuc>_<set>.nml`) |

## Build and run

    make OBJ_DIR=build_tnf SUFFIX=_tnf TNF_SRC=../tnf/src/tnf_mod.f90 fad3n_tnf    # with the force of ../tnf
    make                                               # fad3n, with the dummy three-nucleon force
    cd ../run; ../faddeev/fad3n_tnf inputs/sms450_3He_fit.nml     # production run, files in ../run/output

`OBJ_DIR` may be left out: it is `build$(SUFFIX)`, so that the two programs do not share the objects of a force, and the
objects are made again when `TNF_SRC` changes.

`../generateDens.py build` and `../generateDens.py phi 3He` do the first and the third. The scripts `run.sh`,
`validate.sh`, `run_sms.sh`, `run_sms_nnfiles.sh` and `run_tnf_smoke.sh` named below are among the removed files.

The number of threads is `OMP_NUM_THREADS` (until 8 Dec 2026 the program used at most 12).

Input is a namelist `&input` (defaults in brackets):

| Variable | Meaning |
|---|---|
| `nucleus` | `'3H'` (M_T = −1/2) or `'3He'` (M_T = +1/2) [`'3H'`] |
| `pot` | `'FILE'`, `'MTV'`, `'MT13'`, `'MTVL'`, `'RSC'`, `'OPEG'` (see below) [`'MT13'`]; `potfile` for `'FILE'` |
| `hb2m_in` | ħ²/m in MeV fm² [(ħc)²/m_N = 41.47108 from ħc = 197.327 MeV fm, m_N = 938.918 MeV] |
| `j12max`, `l12max`, `lammax`, `lsummax` | Faddeev channels: j ≤ j12max (0…6), optionally l ≤ l12max, λ ≤ lammax, l + λ ≤ lsummax [1, no limits] |
| `t32` | `.true.`: total isospin 1/2 and 3/2; `.false.`: T = 1/2-only approximation [`.false.`] |
| `coulomb` | pp Coulomb force in ³He [`.true.`]; `rcoul` cut-off radius [20 fm] |
| `cib_np` | use the np force in all pairs [`.false.`] |
| `np1, np2, pa, pb, pc` | p mesh `radial_mesh(np1, np2, pa, pb, pc)`, the mesh of the potential [44, 20, 1, 7, 35] |
| `nq1, nq2, qa, qb, qc`, `nx` | q mesh [52, 12, 1, 5, 18] and angular points of the permutation operator [24] |
| `interp_mode`, `smooth_interp` | interpolation: 1 (cubic Hermite), 4, 6, 8 (Lagrange points) [6], any other value is an error; interpolate (E − H0)ψ [`.true.`] |
| `e1, e2`, `etol`, `atol`, `kmax`, `itmax` | start energies of the secant search [−8, −7.5 MeV], tolerances [10⁻⁶ MeV, 10⁻⁹], largest number of Arnoldi steps [40] and of secant steps [20] |
| `full_wf`, `write_files`, `prefix` | compute Ψ on the output meshes; write files `prefix_faddeev.wf`, `prefix_full.wf`, `prefix_channels.txt` |
| `npo1 … qoc`, `nxo`, `jout`, `lamout`, `lsumout` | output meshes [44+12 (1, 5, 18); 52+12 (1, 5, 18)] and basis [j ≤ 5, λ ≤ 7, l + λ ≤ 8] |
| `meshfile`, `mesh_only` | write the p mesh as text (one momentum per line) and, with `mesh_only`, stop; `mesh_only` without `meshfile` is an error |
| `check_h`, `nx_alt`, `interp_alt` | expectation values with an independent discretisation of P [40, 8] |
| `check3d`, `check_p` | antisymmetry of Ψ in three dimensions at so many random momentum sets; P Ψ = 2 Ψ |
| `tnf`, `tnf_lambda, tnf_c1, tnf_c3, tnf_c4, tnf_cd, tnf_ce`, `tnf_jmax, tnf_lammax, tnf_lsummax` | three-nucleon force through `tnf_mod` (see below) |
| `vscale`, `cd_like`, `coul_scale`, `mtv_*`, `mt13_*`, `og_*` | test knobs: factors on V_NN, on the ¹S₀ pp/nn potential, on the Coulomb potential; model parameters |

Built-in potentials: `MTV` Malfliet-Tjon V (s waves, analytic), `MTVL` the same potential in all partial waves
(numerical Fourier-Bessel transformation), `MT13` Malfliet-Tjon I-III, `RSC` Reid soft core in ¹S₀ and ³S₁-³D₁,
`OPEG` a regularised one-pion exchange plus Gaussians (test model of this code, defined in `potential.f90`):

    V = V_c^{st}(r) + V_π (τ1·τ2) [ (σ1·σ2) Y(x) R(r) + S12 T(x) R(r)² ],   x = μ r,  Y = e^{−x}/x,  T = (1 + 3/x + 3/x²) Y,
    R = 1 − exp(−r²/b²),   V_π = 3.5 MeV, μ = 0.7 fm⁻¹, b = 1 fm,
    V_c^{st} = 200 exp(−1.487 r²) [all s, t] − 112.5 exp(−0.639 r²) [s = 1, t = 0] − 81.5 exp(−0.465 r²) [s = 0, t = 1]      (MeV, fm).

## Equations as implemented

### Basis and normalisation

Channels α = {(l s) j t; (λ ½) I; J = ½; T} exactly as in SPEC Sec. 2 (Clebsch-Gordan order, Y_lm without i^l, m_t = +½
proton). A function of the three nucleons is

    ψ(x1, x2, x3) = Σ_α ψ_α(p, q) S_a^M(p̂, q̂; m1 m2 m3) I_{tT}(τ1 τ2 τ3),     p = (k1 − k2)/2,  q = k3,
    S_a^M = Σ ⟨l m_l s m_s|j m_j⟩ ⟨½ m1 ½ m2|s m_s⟩ ⟨λ m_λ ½ m3|I m_I⟩ ⟨j m_j I m_I|½ M⟩ Y_{l m_l}(p̂) Y_{λ m_λ}(q̂),
    I_{tT} = ⟨½ τ1 ½ τ2|t m_t⟩ ⟨t m_t ½ τ3|T M_T⟩,

a = (l s j λ I). The code works with these functions as explicit components (16 values of (M; m1 m2 m3), 8 of
(τ1 τ2 τ3)); no 6j or 9j symbols are used anywhere. Ψ = (1 + P)ψ is normalised to 3⟨ψ|Ψ⟩ = 1, which is ⟨Ψ|Ψ⟩ = 1 summed
over all partial waves. Sign: the ³S₁ channel with λ = 0 is positive at the smallest momenta.

### Faddeev equation

    ψ = G0 t P ψ + (1 + G0 t) G0 V^(3) (1 + P) ψ,        G0(p, q) = 1 / (E − (ħ²/m)(p² + ¾ q²)),

    ψ_α(p_i, q_j) = G0(p_i, q_j) Σ_α' Σ_k w_k p_k² t_{αα'}(p_i, p_k; E − ¾(ħ²/m) q_j²) [ (Pψ)_α'(p_k, q_j) + G0 (V^(3)Ψ)_α'(p_k, q_j) ]
                    + G0(p_i, q_j) (V^(3)Ψ)_α(p_i, q_j).

ψ lives on the p mesh of the potential and on the q mesh; the p integration is the quadrature of the mesh, so the
t-matrix is never interpolated. The t-matrix is diagonal in (λ, I) and q.

### Two-body t-matrix and isospin

For every pair block (uncoupled, or l = j ∓ 1 coupled), every q_j, and separately for the np potential and for the
pp (³He) or nn (³H) potential, the Lippmann-Schwinger equation at the energy ε = E − ¾(ħ²/m)q_j² < 0,

    t(p, p') = V(p, p') + Σ_k w_k p_k² V(p, p_k) t(p_k, p') / (ε − (ħ²/m) p_k²),

is solved by LU decomposition (`dgesv`). In pair channels with t = 1

    ⟨(1 ½)T'|t|(1 ½)T⟩ = Σ_{m_t} ⟨1 m_t ½ M_T − m_t|T' M_T⟩ ⟨1 m_t ½ M_T − m_t|T M_T⟩ t^(m_t),     m_t = 0 (np), m_t = 2M_T (pp or nn),

i.e. for ³He: ⟨½|t|½⟩ = ⅓ t_np + ⅔ t_pp, ⟨3/2|t|3/2⟩ = ⅔ t_np + ⅓ t_pp, ⟨½|t|3/2⟩ = (√2/3)(t_pp − t_np) (the
coefficients are taken from the Clebsch-Gordan routine). In t = 0 channels t = t_np and T = ½. With `t32 = .false.`
only T = ½ channels are kept, with ⟨½|t|½⟩. The NN potential energy uses the same isospin matrix for V.

### Coulomb force

For pp pairs (³He), in every t = 1 block of the Faddeev channels, diagonal in l:

    V_C,l(p, p') = (2/π) α ħc ∫_0^R dr r j_l(pr) j_l(p'r),     R = 20 fm,

by Gauss-Legendre quadrature in r (panels of 16 points, panel width min(0.2 fm, 4/p_max)). It is added to the pp
potential before the Lippmann-Schwinger equation is solved. The same routine transforms the local test potentials,
V_{ll'}(p, p') = (2/π) i^{l'−l} ∫ dr r² j_l(pr) V_{ll'}(r) j_l'(p'r) (factor −1 for the tensor coupling l' = l ± 2).

### Permutation operator

P = P12 P23 + P13 P23 acts as (Pψ)(x1, x2, x3) = ψ(x2, x3, x1) + ψ(x3, x1, x2); both terms have the same projection
on pair-antisymmetric channels. With p' = (k2 − k3)/2 = −p/2 − 3q/4 and q' = k1 = p − q/2 (equivalent to p = q' + q/2,
p' = −q − q'/2) the matrix element is used in the form

    (Pψ)_α(p, q) = Σ_α' ∫_{−1}^{1} dx G_{αα'}(p, q, x) ψ_α'(π', χ'),
    π' = |p'| = sqrt(p²/4 + 9q²/16 + ¾ p q x),      χ' = |q'| = sqrt(p² + q²/4 − p q x),
    G_{αα'}(p, q, x) = 8π² δ_{TT'} F_T(t, t') Σ_{M = ±½} Σ_{m1 m2 m3} S_a^M(p̂, q̂; m1 m2 m3) S_a'^M(p̂', q̂'; m2 m3 m1),

evaluated at the fixed geometry q̂ = ẑ, p̂ = (√(1 − x²), 0, x), where all Y_lm are real. The factor is
2 (two cyclic terms) × 8π² (volume of the rotation group replacing ∫dp̂ dq̂) × ½ (average over M, which makes the
fixed geometry equivalent to the angular integration). The isospin factor

    F_T(t, t') = Σ_τ I_{tT}(τ1 τ2 τ3) I_{t'T}(τ2 τ3 τ1):   F_{1/2} = [[−½, −√3/2], [√3/2, −½]] (rows t = 0, 1; columns t' = 0, 1),   F_{3/2}(1, 1) = 1,

is diagonal in T and independent of M_T. In contrast to the usual form with G_{αα'}(q, q', x) and two delta functions
that fix the pair momenta, x here is the angle between p and q of the left-hand state, and both momenta of the
right-hand state follow from (p, q, x). Stored per geometry (p_i, q_j, x_k): the 16 components of S_a' at the directions
p̂', q̂' (and of S_a per x_k); the x integration is Gauss-Legendre with `nx` points. No expansion in Legendre
polynomials and no truncation of intermediate sums is involved.

ψ_α'(π', χ') is interpolated in both momenta by local Lagrange polynomials (6 points per direction by default); beyond
the last mesh point it is zero. Because H0 is invariant under permutations, P ψ = G0 P (E − H0) ψ exactly, and the
smoother function (E − H0)ψ is interpolated (`smooth_interp`).

### Eigenvalue and energy

The kernel K(E) of the equation above is applied to a vector on (p, q, α); its largest real eigenvalue η(E) and
eigenvector are found by Arnoldi iteration (full reorthogonalisation, small Hessenberg problem with `dgeev`). The
energy is the zero of η(E) − 1 by the secant method.

The search ends when E changes by less than `etol` or after `itmax` steps, the Arnoldi iteration when its tolerance is
met or after `kmax` steps. A run that has not converged is not an error: it writes its files and ends with the exit
status 0, but it prints a warning after the energy search, at the end of the output and on standard error:

| line starts with | condition |
|---|---|
| ` WARNING: not converged:` | \|η − 1\| at the last energy not below the larger one of `etol` \|dη/dE\| and 100 `atol`; Arnoldi residual at the last energy not below 100 `atol`, or no real eigenvalue (η is then the largest real part); 3⟨ψ\|Ψ⟩ not positive |
| ` WARNING: not a bound state:` | E ≥ 0, or E not below the lowest two-body bound state that the two-body diagnostics have found |

`../generateDens.py` looks for these two lines in the log.

### Wave function and expectation values

- Ψ = ψ + Pψ in the Faddeev channels on the solver meshes; norm 3⟨ψ|Ψ⟩ = 1; also ⟨Ψ|Ψ⟩ in the truncated bases.
- ⟨T⟩ = 3⟨ψ|H0|Ψ⟩; ⟨V_NN⟩ = 3⟨Ψ|V_12|Ψ⟩ with the potential matrices on the mesh (strong part and Coulomb part
  separately; V_12 acts only in the Faddeev channels, where Ψ is complete in (λ, I)); ⟨V_3N⟩ = 3⟨Ψ|V^(3)|Ψ⟩.
- With the P of the kernel, ⟨H⟩ = E is an identity of the discretised equations (the code prints it; it tests the
  t-matrix against the potential, not P). Independent tests are listed under Validation.
- On the output meshes Ψ = (1 + P)ψ is computed directly in the output channels (P maps the Faddeev channels on
  the solver meshes to the output channels on the output meshes); ψ itself is interpolated in the form (E − H0)ψ.
- Probabilities of L and S: Φ_{l λ s T; L S} = Σ_{j I} ⟨[(lλ)L (s½)S]½|[(ls)j (λ½)I]½⟩ Ψ_α, recoupling coefficient from
  sums of Clebsch-Gordan coefficients. P_S + P_S' = P(L = 0), P_P = P(L = 1), P_D = P(L = 2). The principal S state is
  the projection of the L = 0, S = T = ½ part on the antisymmetric spin-isospin state (χ_{s=0}η_{t=1} − χ_{s=1}η_{t=0})/√2,
  P_S = Σ_{l even} ∫ (Φ_{l,s=0} − Φ_{l,s=1})²/2; P_S' is the rest of L = 0.
- P(T = 3/2): norm of the T = 3/2 channels of Ψ.
- Point radii: with ρ = r3 − (r1 + r2)/2 conjugate to q, r_x² = (4/9)⟨Ψ|Π_3^x ρ²|Ψ⟩/⟨Ψ|Π_3^x|Ψ⟩ (x = proton, neutron),
  ⟨Π^x ρ²⟩ = Σ π^x_{TT'}(t) ∫dp p² ∫dq q² [∂_qΨ_{aT} ∂_qΨ_{aT'} + λ(λ + 1)Ψ_{aT}Ψ_{aT'}/q²],
  π^x_{TT'} = ⟨t m_t ½ m_3|T M_T⟩⟨t m_t ½ m_3|T' M_T⟩ with m_3 = ±½; ∂_q from the Lagrange polynomial through 7 mesh points.
  Probabilities, radii and P(T = 3/2) refer to the output basis (not renormalised).

### Three-nucleon force hook

`fad3n` is linked with a module `tnf_mod` (interface of SPEC Sec. 5). With `tnf = .true.` it calls once

    call tnf_init(tnf_lambda, tnf_c1, tnf_c3, tnf_c4, tnf_cd, tnf_ce, np, p, wp, nq, q, wq, &
                  nch_in, l, s, j, t, lam, twoI, twoT (input channels), nch_out, ... (Faddeev channels), twoMT)

with the solver meshes (bare weights), and in every kernel application

    call tnf_apply(Psi, V3Psi)       ! Psi(np, nq, nch_in) = (1 + P)ψ,  V3Psi(np, nq, nch_out) = V^(3) Ψ

after which ψ_new = G0 t (Pψ + G0 V3Psi) + G0 V3Psi. The output channels are the Faddeev channels. The input channels
are the Faddeev channels (default) or, with `tnf_jmax ≥ j12max` (and `tnf_lammax`, `tnf_lsummax`), a larger set in
which (1 + P)ψ is computed. ⟨V_3N⟩ = 3⟨Ψ|V^(3)|Ψ⟩ with Ψ in the Faddeev channels on the left.
The log says which force is linked (`three-nucleon force linked: N2LO (tnf_mod.f90)` or `test force c_E V_NN(12)
(tnf_dummy.f90)`) and, with `tnf = .true.`, its Λ, c_i, c_D, c_E; the test force also gives a line ` WARNING: `.
Default build: `src/tnf_dummy.f90` (V^(3) = `tnf_ce` × V_NN of the pair (12)). Real force (separate executable
`fad3n_tnf`; the module may use `kinds`, `quadrature`, `angmom` of this folder):

    make OBJ_DIR=build_tnf SUFFIX=_tnf TNF_SRC=/path/to/tnf_mod.f90 fad3n_tnf
    ./fad3n_tnf input.nml       # with tnf = .true., tnf_lambda = 450.0, tnf_c1 = -1.23, tnf_c3 = -4.65, tnf_c4 = 3.28,
                                #      tnf_cd = 0.8918, tnf_ce = -0.38595

### Files written

`prefix_faddeev.wf`: ψ on the solver meshes in the Faddeev channels; `prefix_full.wf`: Ψ on the output meshes in the
output channels (zeros in T = 3/2 channels if `t32 = .false.`); both in the format of SPEC Sec. 4 (E, ⟨T⟩, ⟨V_NN⟩ including
Coulomb, ⟨V_3N⟩ in the header). `prefix_channels.txt`: channel tables. A file is written as `NAME.part<process number>` and
gets its name when it is complete. `checks/read_wf.py` reads the files.

## Validation

All numbers of this section are from the runs of `./validate.sh` (inputs `inputs/validation/NAME.nml`, logs
`logs/NAME.log`, energies of all runs in `logs/validate_summary.log`) unless another input is named; energies in MeV. "Reference meshes": p 44 + 20 (1, 7, 35),
q 52 + 12 (1, 5, 18), nx = 24, 6-point interpolation.

### 1. Permutation operator alone (`test_perm`, logs `logs/test_perm_mode*.log`)

Component ψ_α = c_α p^l q^λ exp(−0.8 (p² + ¾q²)) with random c_α in all 27 channels with j ≤ 3, l + λ ≤ 4, T = ½ and
3/2 (a polynomial times a permutation-invariant Gaussian, so that (1 + P)ψ is complete in the output basis of 51
channels). Ψ = (1 + P)ψ from the partial-wave operator on the output meshes is evaluated in three dimensions for
200 random sets of single-nucleon momenta (|k_i| up to 2 fm⁻¹, k1 + k2 + k3 = 0), random M and M_T, all 64
spin-isospin components, and compared with ψ(x1x2x3) + ψ(x2x3x1) + ψ(x3x1x2) evaluated directly from the analytic
component, and with itself after permuting momenta and labels. Largest deviations relative to max|Ψ|:

| interpolation | Ψ − direct sum | Ψ(132) + Ψ(123) | Ψ(321) + Ψ(123) | Ψ(231) − Ψ(123) | ‖PΨ − 2Ψ‖/‖2Ψ‖ | ⟨Ψ\|Ψ⟩/3⟨ψ\|Ψ⟩ − 1 |
|---|---|---|---|---|---|---|
| cubic Hermite | 4.7e-4 | 6.9e-4 | 6.9e-4 | 6.9e-4 | 6.7e-4 | 1.8e-4 |
| Lagrange 4 | 3.5e-4 | 2.7e-4 | 2.6e-4 | 2.6e-4 | 4.6e-4 | 4.1e-4 |
| Lagrange 6 (default) | 2.6e-5 | 2.3e-5 | 2.5e-5 | 2.5e-5 | 4.8e-5 | 1.9e-5 |
| Lagrange 8 | 4.5e-6 | 2.9e-6 | 3.3e-6 | 3.3e-6 | 1.8e-5 | −1.5e-6 |

The deviations are interpolation errors of this broad test function (they fall with the order; nx = 48 instead of 24
changes nothing). Isospin matrix F_{1/2} = [[−0.5, −0.8660254], [0.8660254, −0.5]], F_{3/2}(1,1) = 1, T = ½ ↔ 3/2 elements
< 2e-16. Totally antisymmetric Gaussian state (6-point): ‖Pψ − 2ψ‖/‖2ψ‖ = 4.0e-5, P_S = 1.0000006, r_p = r_n = 0.8944306 fm
(exact 0.8944272), proton and neutron numbers 2.000001, 1.000001.

### 2. Matrix elements (`test_coul`, `checks/check_coulomb.py`, log `logs/check_coulomb.log`)

Coulomb V_C,l(p, p') for l = 0…5 at 21 pairs of mesh points against adaptive quadrature (scipy): largest difference
4e-13 MeV fm³; l = 0 against the closed form with the cosine integral: 3e-11. Numerically transformed Malfliet-Tjon V
potential against (V/πpp') Q_l(z) (mpmath), l = 0…5: relative difference ≤ 5e-14.

### 3. Benchmarks from the literature

| Case | This code | Literature |
|---|---|---|
| MT I-III, ³H, s waves (2 channels), ħ²/m = 41.47 | −8.53489 (reference meshes), −8.53572 (p ≤ 80, q ≤ 40), −8.53578 (p ≤ 150, q ≤ 60) | 8.5358 (Papp, Plessas, arXiv:nucl-th/9604027); 8.5357 (Kievsky et al., J. Phys. G 35, 063101 (2008), arXiv:0805.4688, Table 4: HH, CHH and Faddeev-Yakubovsky) |
| the same with the strengths of Kievsky et al. (see below) | −8.53555 (p ≤ 80, q ≤ 40), −8.53562 (p ≤ 150, q ≤ 60) | 8.5357 (Kievsky et al., Table 4) |
| MT III deuteron | −2.230393 (reference), −2.230688 (p ≤ 150) | 2.2307 (arXiv:1211.1802) |
| MT-V, s waves only | −7.53898 (reference), −7.53970 (p ≤ 80, q ≤ 40), −7.53976 (p ≤ 150, q ≤ 60) | −7.53975 (Elster, Schadow, Nogga, Glöckle, Few-Body Syst. 27, 83 (1999), arXiv:nucl-th/9805018, Table III, l = 0); 7.5398 (Papp, Plessas, Table IV) |
| MT-V, pair l ≤ 2 (`MTVL`, j12max = 3, 18 channels) | −7.71465 (p ≤ 80, q ≤ 40) | −7.71470 (Elster et al., Table III) |
| MT-V, pair l ≤ 4 (`MTVL`, j12max = 5, 34 channels) | −7.73379 (p ≤ 80, q ≤ 40); −7.73307 (reference meshes) | −7.73383 (Elster et al., Table III) |
| MT-V two-body bound state | −0.350001 (p ≤ 150) | −0.3500 (Elster et al.) |
| Reid soft core, 5 channels (¹S₀, ³S₁-³D₁), ħ²/m = 41.47 | −7.02467 (p ≤ 120, q ≤ 40), −7.02467 (p ≤ 200, q ≤ 60) | 7.02 (Friar, lecture LA-UR-85-2670, OSTI 5359614, Table 1; no more digits and no ħ²/m given; the original papers were not accessible) |

Parameters: MT I-III V_A = −626.885 (triplet), −513.968 (singlet), V_R = 1438.72 MeV fm, μ = 1.55, 3.11 fm⁻¹
(arXiv:1211.1802 Eqs. (22)-(23), arXiv:1603.06275 Eq. (24)). Kievsky et al., Table 3, give 1438.72 with a Wigner
strength −570.4255 and a spin-exchange strength −56.4585, i.e. −626.8840 and −513.9670; the second row of the table
uses these (`inputs/mt13_big_kievsky.nml`, `inputs/mt13_huge_kievsky.nml`, run with `./run.sh`). MT-V: V_A = −570.3316, V_R = 1438.4812 MeV fm, same ranges,
ħ²/m = 41.470 (Elster et al., Table I). Reid soft core: ³S₁-³D₁ functions as in arXiv:2310.12315 Eq. (5) and
arXiv:nucl-th/9710001 Eq. (55); ¹S₀: −h e^{−x}/x − 1650.6 e^{−4x}/x + 6484.2 e^{−7x}/x (strengths seen in arXiv:1706.04667,
the form from memory); the code gives its deuteron at −2.22460 MeV with P_D = 6.470 % and a(¹S₀) = −17.15 fm.

Remarks.
- The MT-V parameters −570.316, 1438.4723 were not found in the literature; with them the s-wave energy is −7.53755
  (`mtv_s_task`). −7.7365 MeV is the MT-V energy with all partial waves (Elster et al., Tables II, III: −7.73650,
  −7.73658 for l ≤ 12), not the s-wave value (−7.53975).
- The MT-V runs with l ≤ 2, 4 use the nucleon code with a spin-independent force in all partial waves; the ground
  state is the spatially symmetric one of the three-boson problem. They test the permutation operator for higher
  partial waves (pair l up to 4, j up to 5, λ up to 6) against published numbers; the Reid run tests the tensor
  coupling and its sign in the basis without i^l: with the opposite sign (`tensor_sign = −1`) the same run gives
  −6.6199 MeV (`rsc5_a_signflip`).
- The Malfliet-Tjon potentials need larger momenta than the reference meshes (errors there: 0.9 keV, 0.8 keV).

### 4. Tensor-force model OPEG, ³H

Two-body: deuteron −2.225459 MeV, P_D = 4.356 %, a(¹S₀) = −24.59 fm. Reference meshes, T = ½ (the model is charge
independent):

| j12max | channels | E | ⟨T⟩ | ⟨V⟩ | ⟨Ψ\|Ψ⟩ Faddeev channels | ⟨Ψ\|Ψ⟩ output basis | P_S | P_S' | P_P | P_D (%) | r_p | r_n (fm) | time (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 10 | −7.144864 | 28.823676 | −35.968540 | 0.977009 | 0.998903 | 91.819 | 1.992 | 0.0386 | 6.041 | 1.7592 | 1.9550 | 1.5 |
| 2 | 18 | −7.096544 | 28.595752 | −35.692296 | 0.993660 | 0.998884 | 91.845 | 2.012 | 0.0392 | 5.992 | 1.7662 | 1.9640 | 1.8 |
| 3 | 26 | −7.124789 | 28.715932 | −35.840721 | 0.996846 | 0.998888 | 91.839 | 2.004 | 0.0385 | 6.007 | 1.7632 | 1.9601 | 2.4 |
| 4 | 34 | −7.125267 | 28.718036 | −35.843303 | 0.998833 | 0.998889 | 91.838 | 2.003 | 0.0385 | 6.009 | 1.7632 | 1.9600 | 3.2 |
| 5 | 42 | −7.126383 | 28.721168 | −35.847551 | 0.999298 | 0.998888 | 91.838 | 2.003 | 0.0385 | 6.009 | 1.7631 | 1.9599 | 3.6 |
| 6 | 50 | −7.126380 | 28.721222 | −35.847601 | 0.999704 | 0.998888 | 91.838 | 2.003 | 0.0385 | 6.010 | 1.7631 | 1.9599 | 5.0 |

(logs `opeg_3H_j1` … `opeg_3H_j6`).

**⟨Ψ|H|Ψ⟩ = E.**
(a) With Ψ = ψ + Pψ from the P of the kernel, ⟨T⟩ + ⟨V⟩ − E = 0 to the accuracy of the eigenvalue (printed: < 2e-5 keV);
this is an identity of the discretised equations and no test of P.
(b) Same expectation values with an independent discretisation of P (nx = 40, 8-point interpolation of ψ itself,
`check_h`): ⟨H⟩ − E = −0.012 keV for all j12max (−0.001 keV on the denser mesh), 3⟨ψ|Ψ⟩ = 1.0000005.
(c) Hellmann-Feynman (³He, j12max = 2, T = ½ and 3/2, Coulomb, ¹S₀ pp potential × 0.98; `logs/hellmann_feynman.log`):
central differences of E against the expectation values at the central point,

| factor on | dE/d(factor) | expectation value | difference |
|---|---|---|---|
| strong NN potential (± 0.001) | −34.833250 | ⟨V_NN⟩ = −34.833309 | 0.059 keV |
| ¹S₀ potential of the pp pair (0.98 ± 0.001) | −5.535500 | ⟨V(¹S₀, pp)⟩/0.98 = −5.535496 | −0.004 keV |
| Coulomb potential (± 0.01) | 0.596560 | ⟨V_C⟩ = 0.596563 | −0.003 keV |

Since E is homogeneous of degree one in (H0, V), this fixes ⟨T⟩ = E − ⟨V⟩ as well.
(d) Everything from Ψ alone in a growing output basis (j12max = 2, E = −7.096544, ⟨T⟩ = 28.595752):

| output basis (j, λ, l + λ ≤) | ⟨Ψ\|Ψ⟩ | ⟨Ψ\|H0\|Ψ⟩ | (⟨Ψ\|H0\|Ψ⟩ + ⟨V⟩)/⟨Ψ\|Ψ⟩ | antisymmetry in 3D | ‖PΨ − 2Ψ‖/‖2Ψ‖ |
|---|---|---|---|---|---|
| 5, 7, 8 | 0.998884 | 28.2401 | −7.4605 | 2.5e-3 | 2.4e-2 |
| 7, 9, 12 | 0.999711 | 28.4824 | −7.2119 | 7.1e-4 | 1.2e-2 |
| 9, 11, 16 | 0.999912 | 28.5555 | −7.1374 | 1.8e-4 | 6.7e-3 |
| 11, 13, 20 | 0.999970 | 28.5801 | −7.1124 | 4.2e-5 | 3.9e-3 |

("antisymmetry in 3D": largest |Ψ(permuted) ∓ Ψ| over 50 random momentum sets and all spin-isospin components,
relative to max|Ψ|.) The solution is antisymmetric up to the truncation of the output basis; the missing partial
waves carry 0.11 % of the norm but 0.36 MeV of kinetic energy in the SPEC basis, which is why ⟨T⟩ is taken from
3⟨ψ|H0|Ψ⟩.

**Meshes and interpolation** (E; difference to the reference run in keV):

| change | j12max = 2 | ΔE (keV) | j12max = 5 | ΔE (keV) |
|---|---|---|---|---|
| reference | −7.0965443 | | −7.1263834 | |
| nx = 48 | −7.0965433 | 0.001 | −7.1263828 | 0.001 |
| 8-point interpolation | −7.0965530 | −0.009 | −7.1263915 | −0.008 |
| 4-point interpolation | −7.0963873 | 0.157 | −7.1262348 | 0.149 |
| cubic Hermite | −7.0964833 | 0.061 | −7.1263272 | 0.056 |
| ψ interpolated instead of (E − H0)ψ | −7.0965270 | 0.017 | −7.1263631 | 0.020 |
| p 60 + 28, q 70 + 16 (same intervals) | −7.0965507 | −0.006 | −7.1263893 | −0.006 |
| p ≤ 50, q ≤ 25 (same numbers of points) | −7.0965435 | 0.001 | −7.1263833 | 0.000 |
| p 32 + 12, q 36 + 10, nx = 16 | −7.0964956 | 0.049 | −7.1263226 | 0.061 |
| p (0.7, 5, 35), q (1.5, 6, 18) | −7.0965296 | 0.015 | −7.1263684 | 0.015 |
| p 44 + 12 (1, 5, 18) | −7.0965379 | 0.006 | −7.1263767 | 0.007 |
| p 80 + 40 (1, 10, 60), q 80 + 30 (1, 8, 30), nx = 32 | −7.0965501 | −0.006 | | |

P_D, radii and ⟨T⟩ change by less than 1e-5 relative among the 6- and 8-point runs. For this model the reference
meshes give E to about 0.01 keV.

### 5. Charge dependence, T = 3/2, Coulomb (OPEG, j12max = 2, reference meshes; logs `iso_*`)

¹S₀ potential of the nn pair (³H) multiplied by c; "T = ½ only" is the approximation `t32 = .false.`.

| c | E (T = ½ and 3/2) | P(T = 3/2) (%) | E (T = ½ only) | difference (keV) | ⟨H⟩ − E, T = ½ only (keV) |
|---|---|---|---|---|---|
| 1 | −7.0965443 | 1.6e-31 | −7.0965443 | 0.0000 | 0.000 |
| 0.999 | −7.0907782 | 3.99e-7 | −7.0907789 | −0.0007 | 0.001 |
| 0.99 | −7.0390298 | 3.99e-5 | −7.0390937 | −0.064 | 0.083 |
| 0.98 | −6.9818416 | 1.60e-4 | −6.9820964 | −0.255 | 0.331 |
| 0.96 | −6.8684484 | 6.40e-4 | −6.8694599 | −1.012 | 1.313 |
| 0.92 | −6.6456246 | 2.57e-3 | −6.6496064 | −3.982 | 5.173 |

E changes smoothly, P(T = 3/2) and the error of the T = ½-only approximation grow as (1 − c)². The mirror run (³He, pp
potential × 0.98, no Coulomb) gives the same energy (−6.9818416) with r_p and r_n exchanged. ³He with Coulomb force
(c = 1): E = −6.4907434, ⟨V_C⟩ = 0.599979, P(T = 3/2) = 1.43e-3 %, r_p = 2.0103, r_n = 1.7904 fm; T = ½ only:
E = −6.4972280 (6.5 keV lower), ⟨H⟩ − E = 7.0 keV. In the T = ½-only approximation ⟨H⟩ ≠ E because the averaged
t-matrix does not belong to the averaged potential.

### 6. Three-nucleon-force hook (dummy V^(3) = c_E V_NN(12); OPEG, ³H, j12max = 2, T = ½ and 3/2, c = 0.98; logs `tnf_*`)

| run | E | ⟨T⟩ | ⟨V_NN⟩ | ⟨V_3N⟩ |
|---|---|---|---|---|
| V_NN × 1.1, no 3N force | −10.8186568 | 34.466572 | −45.285229 | 0 |
| V_NN, dummy c_E = 0.1 | −10.8186569 | 34.466572 | −41.168390 | −4.116839 |
| the same, input channels j ≤ 3 (`tnf_jmax = 3`) | −10.8186569 | 34.466572 | −41.168390 | −4.116839 |
| V_NN × 0.95, no 3N force | −5.2928787 | 25.204751 | −30.497630 | 0 |
| V_NN, dummy c_E = −0.05 | −5.2928787 | 25.204751 | −32.102768 | 1.605138 |

The agreement is exact for the discretised equations as well, so this tests the wiring (call sequence, channel
tables, the term (1 + G0 t) G0 V^(3) (1 + P), ⟨V_3N⟩), not the accuracy. Runs with the module of `../tnf`: see
the smoke test below.

### 7. Potential file (logs `file_*`)

`write_testpot` writes the OPEG model in the format of SPEC Sec. 3 on the mesh written by `fad3n` (42 blocks, j ≤ 6;
¹S₀: nn × 0.98, pp × 0.97). `pot = 'FILE'` reproduces the built-in runs to all printed digits (j12max = 3, T = ½ and
3/2): ³H −7.0096091 (m_t = −1 blocks), ³He with Coulomb −6.3503637 (m_t = +1 blocks).

## Running with a potential file

    ./run_sms.sh 450            # everything below, for Λ = 450 MeV (500: second case)

1. Mesh: `fad3n` with `meshfile = 'output/pmesh_NAME.txt', mesh_only = .true.` and the mesh parameters writes the p mesh
   (one momentum in fm⁻¹ per line, 17 digits).
2. Potential: `python3 ../nn/make_vnn.py --mesh output/pmesh_NAME.txt --lambda 450 --out output/vnn_NAME.bin`
   (log `logs/make_vnn_*.log`; 1.4 s for 64 points).
3. Solver: `pot = 'FILE', potfile = 'output/vnn_NAME.bin'` with the same mesh parameters (for the default mesh also
   `potfile = '../nn/data/vnn_sms_n4lop_lam450.bin'`). The mesh of the file must agree
   with the solver mesh to 1e-9 fm⁻¹; blocks are identified by (j, s, l1) and checked against the Pauli principle
   and the expected coupling; np blocks (mt = 0) and the blocks mt = 2M_T (pp for ³He, nn for ³H) are used; blocks
   with j > j12max may be missing. The Coulomb force is added by the solver.

## SMS N4LO+ without three-nucleon force

Potential files written by `../nn/make_vnn.py` (¹S₀ constants of pp and nn: set `default` of `../nn/ppnn_lecs.json`,
refitted there, see `../nn/README.md`). The files on the reference mesh agree with the files provided in `../nn/data`
to 1e-11 of the largest element of a block (`logs/compare_potfiles_450.log`, `_500.log`), and the tool as of
2026-12-02 00:21 reproduces the files used bit by bit (`logs/compare_potfiles_current_tool.log`). Inputs `inputs/sms/`,
logs `logs/sms450_*.log`, `logs/sms500_*.log`, summaries `logs/run_sms450_summary.log`, `logs/run_sms500_summary.log`.
All runs: T = ½ and 3/2, Coulomb force in ³He, ħ²/m = 41.47108 MeV fm², reference meshes.

Two-body diagnostics from the file on the reference mesh: deuteron E = −2.223288 MeV, P_D = 4.589 % (Λ = 450; paper:
4.59 %), −2.223335 MeV, 5.014 % (Λ = 500; paper: 5.01 %); scattering lengths (average mass, no electromagnetic
interaction) a(¹S₀ np) = −23.741 fm, a(¹S₀ nn) = −18.761 fm, a(³S₁) = 5.420 fm for Λ = 450. The off-diagonal elements of
all coupled blocks have the sign of the corresponding elements of the test model OPEG (`logs/compare_tensor_sign.log`).

### Λ = 450 MeV, ³H

| j12max | channels | E | ⟨T⟩ | ⟨V_NN⟩ | ⟨Ψ\|Ψ⟩ Faddeev ch. | ⟨Ψ\|Ψ⟩ output | P_S | P_S' | P_P | P_D (%) | P(T=3/2) (%) | r_p | r_n (fm) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 14 | −7.9875447 | 33.732824 | −41.720369 | 0.979279 | 0.999275 | 92.218 | 1.305 | 0.0413 | 6.363 | 9.93e-4 | 1.6105 | 1.7684 |
| 2 | 28 | −8.1274721 | 34.208574 | −42.336046 | 0.995138 | 0.999295 | 92.108 | 1.298 | 0.0409 | 6.483 | 1.03e-3 | 1.6008 | 1.7572 |
| 3 | 38 | −8.1394254 | 34.261197 | −42.400622 | 0.997734 | 0.999296 | 92.104 | 1.295 | 0.0409 | 6.490 | 1.03e-3 | 1.5997 | 1.7559 |
| 4 | 52 | −8.1417418 | 34.268145 | −42.409887 | 0.999254 | 0.999296 | 92.102 | 1.295 | 0.0410 | 6.492 | 1.03e-3 | 1.5996 | 1.7558 |
| 5 | 62 | −8.1422502 | 34.269423 | −42.411673 | 0.999581 | 0.999296 | 92.102 | 1.295 | 0.0410 | 6.492 | 1.03e-3 | 1.5996 | 1.7557 |
| 6 | 76 | −8.1422992 | 34.269540 | −42.411839 | 0.999837 | 0.999296 | 92.102 | 1.295 | 0.0410 | 6.492 | 1.03e-3 | 1.5996 | 1.7557 |

### Λ = 450 MeV, ³He

| j12max | channels | E | ⟨T⟩ | ⟨V_NN⟩ strong | ⟨V_C⟩ | ⟨Ψ\|Ψ⟩ Faddeev ch. | ⟨Ψ\|Ψ⟩ output | P_S | P_S' | P_P | P_D (%) | P(T=3/2) (%) | r_p | r_n (fm) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 14 | −7.2671325 | 32.985220 | −40.923803 | 0.671451 | 0.977808 | 0.999171 | 91.958 | 1.559 | 0.0409 | 6.360 | 5.50e-3 | 1.8164 | 1.6356 |
| 2 | 28 | −7.3893163 | 33.444979 | −41.523605 | 0.689310 | 0.994749 | 0.999201 | 91.881 | 1.529 | 0.0405 | 6.470 | 5.73e-3 | 1.8029 | 1.6249 |
| 3 | 38 | −7.4004362 | 33.498194 | −41.588802 | 0.690171 | 0.997508 | 0.999203 | 91.880 | 1.524 | 0.0405 | 6.476 | 5.74e-3 | 1.8012 | 1.6237 |
| 4 | 52 | −7.4016243 | 33.505267 | −41.598246 | 0.691355 | 0.999163 | 0.999205 | 91.880 | 1.522 | 0.0406 | 6.478 | 5.73e-3 | 1.8009 | 1.6235 |
| 5 | 62 | −7.4020763 | 33.506759 | −41.600254 | 0.691418 | 0.999523 | 0.999205 | 91.880 | 1.522 | 0.0406 | 6.478 | 5.73e-3 | 1.8008 | 1.6235 |
| 6 | 76 | −7.4019685 | 33.507124 | −41.600681 | 0.691588 | 0.999810 | 0.999205 | 91.880 | 1.521 | 0.0406 | 6.478 | 5.73e-3 | 1.8007 | 1.6234 |

Steps of E from j12max − 1 to j12max (keV), ³H: −139.9, −12.0, −2.3, −0.5, −0.05; ³He: −122.2, −11.1, −1.2, −0.5, +0.1 (the
Coulomb force acts in the pp partial waves of the Faddeev channels only, so each step also adds Coulomb repulsion).
Independent discretisation of P (`check_h`): ⟨H⟩ − E = −0.012 keV (³H), −0.010 keV (³He) for all j12max. Antisymmetry in
three dimensions of the written Ψ (50 momentum sets): 2.0e-3 (³H), 2.3e-3 (³He) of max|Ψ|, the truncation of the
output basis. Time: 5 to 6 s for j12max = 5.

### Meshes and interpolation, j12max = 5, Λ = 450 MeV

| change | E(³H) | ΔE (keV) | E(³He) | ΔE (keV) |
|---|---|---|---|---|
| reference | −8.1422502 | | −7.4020763 | |
| nx = 48 | −8.1422503 | 0.000 | −7.4020765 | 0.000 |
| 8-point interpolation | −8.1422573 | −0.007 | −7.4020819 | −0.006 |
| 4-point interpolation | −8.1420464 | 0.204 | −7.4018381 | 0.238 |
| q 70 + 16 (1, 5, 18) | −8.1422568 | −0.007 | −7.4020818 | −0.006 |
| q 52 + 12 (1, 5, 12) | −8.1422501 | 0.000 | −7.4020762 | 0.000 |
| q 52 + 12 (1.5, 6, 18) | −8.1422392 | 0.011 | −7.4020656 | 0.011 |
| p 60 + 28 (1, 7, 35) | −8.1422483 | 0.002 | −7.4021403 | −0.064 |
| p 90 + 30 (1, 7, 35) | −8.1422480 | 0.002 | −7.4021405 | −0.064 |
| p 44 + 20 (1, 7, 25) | −8.1422502 | 0.000 | −7.4020762 | 0.000 |
| p 44 + 12 (1, 5, 18) | −8.1422489 | 0.001 | −7.4021409 | −0.065 |

(each p mesh with its own potential file). On the reference meshes E(³H) is stable to 0.01 keV. E(³He) is 0.064 keV
above the value of the finer p meshes; the difference is in the Coulomb energy (⟨V_C⟩ = 0.691418 against 0.691354),
i.e. in the quadrature of the cut-off Coulomb potential, which oscillates with period 2π/R = 0.31 fm⁻¹, between 1 and
7 fm⁻¹. For Λ = 500 MeV the same difference is 0.15 keV.

### Isospin and Coulomb variants, j12max = 5, Λ = 450 MeV

| run | E(³H) | E(³He) |
|---|---|---|
| T = ½ and 3/2 | −8.1422502 | −7.4020763 |
| T = ½ only | −8.1428517 (−0.60 keV; ⟨H⟩ − E = 1.5 keV) | −7.4150822 (−13.0 keV; ⟨H⟩ − E = 16.3 keV) |
| no Coulomb force | | −8.0999674 |
| np force in all pairs, no Coulomb force, T = ½ | −8.3412385 | −8.3412385 |

### Files of `../nn/data` and the alternative pp/nn constants (`./run_sms_nnfiles.sh`), j12max = 5

| file | E(³H), 450 | E(³He), 450 | E(³H), 500 | E(³He), 500 |
|---|---|---|---|---|
| `vnn_sms_n4lop_lam*.bin` (default) | −8.1422502 | −7.4020763 | −8.0007699 | −7.2689875 |
| `…_lo.bin` | −8.1423646 | −7.4020493 | −8.0012623 | −7.2693690 |
| `…_hi.bin` | −8.1421304 | −7.4020661 | −8.0002776 | −7.2686098 |

The sets `lo`, `hi` span the rounding intervals of the numbers to which the constants were fitted (`../nn/README.md`
Sec. 6): at most 0.12 keV in E for Λ = 450 MeV and 0.5 keV for Λ = 500 MeV. As stated there, the constants were fitted
with the proton or neutron mass and an energy-dependent Coulomb strength, not with the average mass and α used here.

### Output basis

With the output basis of SPEC Sec. 4 (j ≤ 5, λ ≤ 7, l + λ ≤ 8; 51 channels) ⟨Ψ|Ψ⟩ = 0.999296 (³H), 0.999205 (³He). The
limit l + λ ≤ 8 removes 11 of the 62 channels with j ≤ 5; without it (`lsumout = 99`, runs `sms450_*_j5_lsum99`)
⟨Ψ|Ψ⟩ = 0.999582 (³H), 0.999523 (³He), P_D = 6.516, 6.505 %, P_P = 0.0422, 0.0419 %, radii larger by 1.4e-4 fm.

### Λ = 500 MeV

| j12max | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| E(³H) | −7.7935992 | −7.9705600 | −7.9950744 | −7.9995914 | −8.0007699 | −8.0009235 |
| E(³He) | −7.0868214 | −7.2418003 | −7.2650000 | −7.2678831 | −7.2689875 | −7.2688918 |

j12max = 5: ³H ⟨T⟩ = 36.087351, ⟨V_NN⟩ = −44.088121, P_D = 7.165 %, r_p = 1.6139, r_n = 1.7737 fm; ³He ⟨T⟩ = 35.285234,
⟨V_NN⟩ = −43.230583, ⟨V_C⟩ = 0.676362, P_D = 7.141 %, r_p = 1.8198, r_n = 1.6381 fm. p mesh 90 + 30: E(³H) = −8.0007676,
E(³He) = −7.2691376.

### Files

`output/sms450_3H_j5_*`, `output/sms450_3He_j5_*`, `output/sms500_*` (`_faddeev.wf`: 64 × 64 points, 62 channels;
`_full.wf`: 56 × 64 points, 51 channels; `_channels.txt`); read back with `checks/read_wf.py`
(`logs/read_wf_sms450_3He_j5.log`).

## Smoke test with the three-nucleon force of `../tnf`

Not part of the validation of the solver, and no validation of that module: `./run_tnf_smoke.sh` links the solver
with a copy of `../tnf/src/tnf_mod.f90` (`build_tnf/snapshot/`, file time 2026-12-01 23:50:42) and runs ³He and ³H with
the SMS N4LO+ Λ = 450 MeV file and c1 = −1.23, c3 = −4.65, c4 = 3.28 GeV⁻¹, c_D = 0.8918, c_E = −0.38595 (SPEC), j12max = 5,
T = ½ and 3/2, reference meshes; three-nucleon force between the 62 Faddeev channels. Inputs `inputs/tnf_smoke/`,
logs `logs/tnf_smoke_*.log`.

| | ³He, this run | SPEC Sec. 6 | ³H, this run | SPEC Sec. 6 |
|---|---|---|---|---|
| E | −7.7382451 | −7.7396739 | −8.4812286 | −8.4831 |
| ⟨T⟩ | 34.716808 | 34.72 | 35.455382 | 35.46 |
| ⟨V_NN⟩ (with Coulomb) | −42.006532 | −42.0112 | −43.480915 | −43.49 |
| ⟨V_3N⟩ | −0.448522 | −0.452 | −0.455695 | −0.460 |
| P(L = 0), P_P, P_D (%) | 92.655, 0.0772, 7.195 | 92.66, 0.078, 7.26 | 92.635, 0.0784, 7.222 | 92.64, 0.079, 7.28 |
| r_p, r_n (fm) | 1.77029, 1.60162 | 1.770 (1.76999), 1.602 | 1.58024, 1.72944 | 1.580, 1.729 |
| ⟨Ψ\|Ψ⟩, output basis | 0.999270 | 0.999534 | 0.999350 | |

⟨Ψ|Ψ⟩ of ³He with l + λ ≤ 10: 0.999551; with all 62 channels with j ≤ 5: 0.999564 (P_D = 7.220 %). With the input
channels of the force extended to j ≤ 7 (86 channels, `tnf_jmax = 7`): E(³He) = −7.7383805, ⟨V_3N⟩ = −0.448651.
Time 8 s (54 kernel applications).

## Timings

12 threads on the shared machine (logs as quoted above; the times of repeated runs differ by up to a factor of two
with the load of the machine).

| run | channels | meshes (p × q, nx) | kernel applications | time (s) | memory of P |
|---|---|---|---|---|---|
| OPEG ³H, j12max = 5, T = ½ (`opeg_3H_j5`) | 42 | 64 × 64, 24 | 60 | 3.6 | 0.5 GB |
| OPEG ³H, j12max = 6, T = ½ (`opeg_3H_j6`) | 50 | 64 × 64, 24 | 60 | 5.0 | |
| OPEG ³He, j12max = 6, T = ½ and 3/2, Coulomb, files written (`opeg_3He_j6`) | 76 | 64 × 64, 24 | 66 | 8.1 | 0.6 GB |
| MT-V, pair l ≤ 4 (`mtvl_l4_big`) | 34 | 90 × 80, 32 | 58 | 9.8 | 1.0 GB |
| Reid soft core, 5 channels (`rsc5_b`) | 10 | 140 × 100, 40 | 93 | 35.1 | 0.7 GB |
| SMS 450, ³He, j12max = 5, T = ½ and 3/2, files written (`sms450_3He_j5`) | 62 | 64 × 64, 24 | 56 | 5.5 | 0.5 GB |
| the same with the three-nucleon force of `../tnf` (`tnf_smoke_sms450_3He_j5`) | 62 | 64 × 64, 24 | 54 | 7.9 | |

One energy needs 3 to 16 Arnoldi steps (start vector from the previous energy), the search 6 to 8 energies. Setting up
the permutation operator takes 0.1 to 0.3 s, the wave function on the output meshes 0.1 to 0.2 s; the time of the Reid
run is dominated by the Fourier-Bessel transformation of the potential.

## Limitations and open points

- Bound state only (E below the two-body threshold; anything else is computed without treating the poles of the
  t-matrix and marked by a warning); ψ lives on the p mesh of the potential, so every p mesh needs
  its own potential file. The search finds the eigenvalue nearest to the start energies `e1`, `e2`.
- Accuracy of E on the reference meshes: 0.01 keV for the soft test model OPEG and for ³H with the SMS potential,
  0.06 keV (Λ = 450 MeV) and 0.15 keV (Λ = 500 MeV) for ³He with the SMS potential (Coulomb quadrature), 0.9 keV for
  the Malfliet-Tjon potentials (their repulsive core needs p up to about 80 fm⁻¹; with such meshes the benchmarks
  are met to 0.05 keV).
- The output basis (j ≤ 5, λ ≤ 7, l + λ ≤ 8) is truncated: ⟨Ψ|Ψ⟩ = 0.9989 for OPEG and 0.9992 to 0.9993 for the SMS
  potential instead of 1, Ψ is written without renormalisation, and probabilities and radii are computed in that
  basis. Antisymmetry of the written Ψ holds to the same extent (2e-3 of max|Ψ|; 4e-5 with j ≤ 11 for OPEG). The
  limit l + λ ≤ 8 alone costs 3e-4 of the norm; the norm 0.999534 of the density index (SPEC Sec. 6) is closer to
  the value without this limit (0.999564 in the smoke test) than to the value with it (0.999270).
- ⟨H⟩ − E printed by the program vanishes identically; the independent checks are `check_h`, the Hellmann-Feynman
  derivatives and the benchmarks.
- T = ½-only approximation: averaged t-matrix; ⟨H⟩ ≠ E (by 7 keV for ³He with Coulomb in the test model).
- ⟨V_3N⟩ = 3⟨Ψ|V^(3)|Ψ⟩ uses Ψ in the Faddeev channels on the left, because `tnf_apply` returns V^(3)Ψ in these
  channels only.
- The three-nucleon-force hook is validated with the dummy only. The runs with the module of `../tnf` (smoke test)
  use a copy of a module that was still being worked on; they agree with the reference values of SPEC Sec. 6 to
  1.4 keV (³He) and 1.9 keV (³H) in E, which is no proof of either component.
- The NN-only energies with the SMS potential have no published reference; the potential files depend on the
  refitted ¹S₀ constants of pp and nn of `../nn`.
- The diagnostic "scattering length" of the pp pair printed by the program includes the cut-off Coulomb potential
  and is not the Coulomb-modified scattering length.
- The charge dependence is tested with a scaled ¹S₀ potential and the Coulomb force of the test model; the np-nn-pp
  differences of a realistic force enter through the same code path. The neutron-proton mass difference is not
  included (average mass); no electromagnetic interaction besides the cut-off point Coulomb force between protons.
- Literature checks not made: ⟨T⟩ and ⟨V⟩ of the triton for Malfliet-Tjon I-III (no published values found; MT-V with
  all partial waves: ⟨H0⟩ = 29.77706, ⟨V⟩ = −37.51340 in Elster et al., Table V, here 29.77156, −37.50535 with l ≤ 4);
  the Reid ¹S₀ form is from memory and the benchmark has three digits; radii and probabilities are tested only
  with the analytic Gaussian state and the mirror symmetry.
- LAPACK is the reference implementation (`-llapack -lblas`); the t-matrix (LU of 64 to 128 dimensional matrices for
  every block and q) is a small part of the time.

## Audit (2026-12-02)

Independent audit: `inductiveN/checks/audit_faddeev/`, summary in `../VALIDATION.md` (Independent cross-checks). No error found. Two
statements above are refined: with the three-nucleon force ³He is under-bound by 0.08 keV (not 0.06 keV) by the
Coulomb quadrature on the p mesh 44 + 20, a bias that grows with the cut-off radius; and the accuracies quoted
are those of the meshes only: truncation at j12 ≤ 5 costs −0.18 keV (³He), −0.33 keV (³H), and the Coulomb force
in pp waves with j12 > 5 is worth +0.19 keV. P_D printed by the solver is the probability in the truncated basis
(7.220 %); the overlap form 3⟨ψ|P_L|Ψ⟩ gives 7.258 % (reference 7.26 %).
