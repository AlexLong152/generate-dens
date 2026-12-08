# tnf: chiral N2LO three-nucleon force with semilocal momentum-space regularisation

Fortran 90 module `tnf_mod` that applies the three-nucleon force of Eq. (1) of arXiv:2012.12396 (LENPIC,
Phys. Rev. C 103, 054001) to a three-nucleon wave function in the partial-wave basis of `../SPEC.md` Sec. 2,
a stand-alone driver for wave-function files of SPEC Sec. 4, and the test programs.

**In this folder since 7 Dec 2026:** the module, `src/tnf_mod.f90`, which `../faddeev/Makefile` compiles into
`fad3n_tnf` (`make OBJ_DIR=build_tnf SUFFIX=_tnf TNF_SRC=../tnf/src/tnf_mod.f90 fad3n_tnf` there). The driver, the
transcription `tnf_literal.f90`, the test programs, `Makefile` and `run_tests.sh` were removed and are
in the history of the repository (`git log --diff-filter=D --name-only -- tnf`). The sections below are the record of the
operator, the method and the validation made with them. The commands were:

    make                         # gfortran, OpenMP; executables in bin/
    ./run_tests.sh [long]        # all tests, output with the command lines in logs/
    OMP_NUM_THREADS=12 bin/tnf_driver file.wf [lambda=450] [cD=.. cE=..]

## 1. Interface

    use tnf_mod
    call tnf_init(lambda_MeV, c1, c3, c4, cD, cE, np, p, wp, nq, q, wq, &
                  nch_in,  l_in,  s_in,  j_in,  t_in,  lam_in,  twoI_in,  twoT_in, &
                  nch_out, l_out, s_out, j_out, t_out, lam_out, twoI_out, twoT_out, twoMT [, options])
    call tnf_apply(psi_in, psi_out)      ! psi_in(np,nq,nch_in) = Psi,  psi_out(np,nq,nch_out) = V^(3) Psi

`c1, c3, c4` in GeV⁻¹, `cD, cE` dimensionless, momenta in fm⁻¹, bare weights, Ψ normalised as in SPEC Sec. 2,
`psi_out` in MeV times the unit of Ψ. Input and output channel tables are independent of each other (any subset of
the channels (l s) j t, (λ ½) I, J = ½, T = ½ or 3/2). All precomputation is in `tnf_init`; it has to be called
again when a mesh, a channel table, a constant or a numerical setting changes. Further public routines:

- `tnf_apply_terms(wt, psi_in, psi_out)`: Σ_k wt(k) V_k^(3) Ψ, k = 1…5 for the terms c1, c3, c4, cD, cE;
- `tnf_expect(psi, ev)`: ev(k) = ⟨Ψ|V_k^(3)|Ψ⟩ (identical input and output tables); ⟨V_3N⟩ = 3 Σ_k ev(k);
- for tests: `tnf_me_column` (matrix elements between partial-wave momentum states), `tnf_coord_matrix` (the matrix
  V_αα'(r, R)), `tnf_radial`, `tnf_info`, `tnf_free`.

The total angular momentum is J = `twoJ`/2 of the options (default 1/2, the bound state of `../faddeev`;
`../hobasis/a3_tnf` sets the J of its channel). Until 7 Dec 2026 the general J was a second copy of the module,
`hobasis/src/tnf_modj.f90`.

Driver: `bin/tnf_driver file [key=value ...]` reads a wave-function file of SPEC Sec. 4 and prints 3⟨Ψ|V_k^(3)|Ψ⟩ term
by term (also divided by ⟨Ψ|Ψ⟩ of the channels in the file and with the wave function cut at j ≤ 0 … 5), and the
changes with finer numerical settings. Keys: `lambda` (450), `cD`, `cE` (values of SPEC for 450 and 500), `c1`, `c3`,
`c4`, `interp`, `ideg`, `nx`, `scale`, `rmax`, `smax`, `check` (0: without the variation of the settings).

Constants and numerical settings are the components of the type `tnf_options`, the optional last argument
`options` of `tnf_init` (the module has no variable that is set from outside; until 8 Dec 2026 they were module
variables `tnf_<name>`):

    call tnf_init(..., twoMT, options=tnf_options(twoJ=3, nx=64))

Constants (defaults of SPEC Sec. 1): `gA` = 1.29, `Fpi` = 92.4 MeV, `Mpi` = 138.03 MeV, `LamChi` = 700 MeV,
`hbarc` = 197.327 MeV fm. Numerical settings: Sec. 6.

The module needs `kinds` (dp, pi, ci, hbarc), `quadrature` (gauleg, spline_setup) and `angmom` (cg, ylm) of the
test suite (copies in `src/`).

## 2. The operator

Notation: q_i = k_i' − k_i (final minus initial momentum of nucleon i), F(q) = exp(−(q² + M²)/Λ²),
W(q) = F(q)/(q² + M²), T_ij = τ_i·τ_j, T_ijk = τ_i × τ_j · τ_k, D = c_D/(F_π² Λ_χ), E = c_E/(F_π⁴ Λ_χ),

    M^ab(q) = q^a q^b W(q) + C δ^ab F(q),
    C = −[Λ(Λ² − 2M²) + 2√π M³ exp(M²/Λ²) erfc(M/Λ)]/(3Λ³)        (−0.2955032437 for Λ = 450 MeV).

With the outer nucleons a, c and the middle nucleon b, the printed expression of Eq. (1) (there a, b, c = 1, 2, 3)
is S(a,b,c) = S_ππ + S_D + S_E,

    S_ππ(a,b,c) = g_A²/(8F⁴) { −4 c1 M² T_ac (σ_a·q_a W(q_a)) (σ_c·q_c W(q_c))
                               + 2 c3 T_ac σ_a^i σ_c^j M^ik(q_a) M^jk(q_c)
                               + c4 T_acb ε^klm σ_a^i σ_c^j σ_b^m M^ik(q_a) M^jl(q_c) },
    S_D(a,b,c)  = −g_A D/(8F²) T_ac exp(−(p_ab² + p_ab'²)/Λ²) σ_c^i σ_a^j M^ij(q_c),
    S_E(a,b,c)  = (E/2) T_ab exp(−(p_ab² + p_ab'²)/Λ²) exp(−3(k_c² + k_c'²)/(4Λ²)),

p_ab = (k_a − k_b)/2, k_c → (2k_c − k_a − k_b)/3, and V_123 = Σ over the six permutations (a,b,c) of (1,2,3).
Expanding M^ik M^jk and ε^klm M^ik M^jl gives the four lines of the curly bracket of Eq. (1) (terms with C⁰, two
with C¹, C²). `src/tnf_literal.f90` is a transcription of the printed form, line by line, with 8 × 8 spin and
isospin matrices; it is the reference of the tests.

### Assignment to V^(3)

    V^(3) = S_ππ(1,3,2) + S_ππ(2,3,1) + S_D(1,2,3) + S_D(2,1,3) + S_E(1,2,3) + S_E(2,1,3)
    V^(1) = S_ππ(2,1,3) + S_ππ(3,1,2) + S_D(2,3,1) + S_D(3,2,1) + S_E(2,3,1) + S_E(3,2,1)
    V^(2) = S_ππ(3,2,1) + S_ππ(1,2,3) + S_D(3,1,2) + S_D(1,3,2) + S_E(3,1,2) + S_E(1,3,2)

V^(k) contains the two-pion-exchange terms with the middle nucleon b = k, and the D and E terms with c = k (pion
attached to nucleon k; contact between the other two). Each of the six permutations occurs exactly once in each
of the three lists S_ππ, S_D, S_E, hence V^(1) + V^(2) + V^(3) = V_123. V^(1) and V^(2) follow from V^(3) by the
cyclic relabelling of the nucleons. The exchange 1 ↔ 2 maps S_ππ(1,3,2) ↔ S_ππ(2,3,1), S_D(1,2,3) ↔ S_D(2,1,3),
S_E(1,2,3) ↔ S_E(2,1,3), so V^(3) is symmetric; moreover S_ππ(a,b,c) = S_ππ(c,b,a) and S_E(a,b,c) = S_E(b,a,c),
so the two terms are equal in these cases. Explicitly, with the Jacobi momenta p, q of SPEC,

    V^(3) = g_A²/(4F⁴) { −4 c1 M² T_12 (σ_1·q_1 W(q_1)) (σ_2·q_2 W(q_2))
                         + 2 c3 T_12 σ_1^i σ_2^j M^ik(q_1) M^jk(q_2)
                         + c4 T_123 ε^klm σ_1^i σ_2^j σ_3^m M^ik(q_1) M^jl(q_2) }
            − g_A D/(8F²) exp(−(p² + p'²)/Λ²) [T_13 σ_3^i σ_1^j + T_23 σ_3^i σ_2^j] M^ij(q_3)
            + E T_12 exp(−(p² + p'²)/Λ²) exp(−3(q² + q'²)/(4Λ²)).

Numerical confirmation at random momenta (64 × 64 matrices, `test_me`): Sec. 5.1.

### Normalisation

Eq. (1) is written in the convention of the SMS two-nucleon potential (arXiv:1711.08821), in which a potential
V(q) stands for ⟨k'|V|k⟩ = (2π)⁻³ V(q) between states normalised to δ³(k' − k), i.e. V(r) = ∫d³q/(2π)³ e^{iq·r} V(q)
(with it the one-pion exchange −(g_A²/(4F²)) τ_1·τ_2 σ_1·q σ_2·q/(q² + M²) has the coupling
f²/(4π) = g_A² M²/(16π F²) = 0.074). For three nucleons there is one such factor for each of the two independent
momentum transfers:

    ⟨k_1' k_2' k_3'|V|k_1 k_2 k_3⟩ = (2π)⁻⁶ δ³(Σk' − Σk) Ṽ,        ⟨p' q'|V|p q⟩ = (2π)⁻⁶ Ṽ(p', q'; p, q)

(Ṽ: the printed expression; the Jacobian from single-nucleon to Jacobi momenta of SPEC is 1). In the basis of SPEC,

    ⟨p q α|V|p' q' α'⟩ = (2π)⁻⁶ ∫dp̂ dq̂ dp̂' dq̂' Y_α†(p̂, q̂) Ṽ Y_α'(p̂', q̂'),      Σ_α ∫p²dp q²dq Ψ_α² = 1,

in MeV fm⁶. This normalisation is an assumption about the convention of the paper; it is tested only by the
expectation value with the real wave function (Sec. 5.6).

### Coordinate space (two-pion exchange)

The two-pion exchange depends on q_1 and q_2 only, so it is local in x_i = r_i − r_3,

    V(x_1, x_2) = ∫d³q_1 d³q_2/(2π)⁶ exp(i q_1·x_1 + i q_2·x_2) Ṽ(q_1, q_2),
    x_1 = r/2 − R,   x_2 = −r/2 − R,   r = r_1 − r_2,   R = r_3 − (r_1 + r_2)/2

(r and R are conjugate to p and q). With

    U(x) = ∫d³q/(2π)³ e^{iq·x} W(q) = [e^{−Mx} erfc(M/Λ − Λx/2) − e^{Mx} erfc(M/Λ + Λx/2)]/(8πx),
    G(x) = ∫d³q/(2π)³ e^{iq·x} F(q) = Λ³/(8π^{3/2}) exp(−M²/Λ² − Λ²x²/4),
    d(x) = U'/x,   a(x) = C G − U'/x,   e(x) = −(U'' − U'/x)/x²,
    ∫d³q/(2π)³ e^{iq·x} q^a W = −i x^a d(x),      ∫d³q/(2π)³ e^{iq·x} M^ab(q) = a(x) δ^ab + e(x) x^a x^b ≡ m^ab(x),

    V^(3)_ππ(r, R) = g_1 T_12 d(x_1) d(x_2) (σ_1·x_1)(σ_2·x_2) + g_3 T_12 σ_1^i σ_2^j m^ik(x_1) m^jk(x_2)
                     + g_4 T_123 ε^klm σ_1^i σ_2^j σ_3^m m^ik(x_1) m^jl(x_2),
    g_1 = +ħc g_A²/(4F⁴) · 4 c1 M²,   g_3 = ħc g_A²/(4F⁴) · 2 c3,   g_4 = ħc g_A²/(4F⁴) · c4

(all quantities in fm units, c_i → c_i ħc/1000; the sign of g_1 from (−i)²). a(0) = 0: the constant C removes the
part of the potential that survives at x_1 → 0 or x_2 → 0. For Λ = 450 MeV and the constants of SPEC:
g_1 = −811.1285, g_3 = −3133.528, g_4 = 1105.158 (MeV fm⁶ convention), and for the short-range terms
g_D = −ħc g_A c_D/(8F⁴Λ_χ) = −166.3797, g_E = ħc c_E/(F⁴Λ_χ) = −446.5439 MeV fm⁶.

### Partial waves

    ⟨p q α|V_ππ^(3)|p' q' α'⟩ = (2/π)² i^(l'+λ'−l−λ) ∫r²dr R²dR j_l(pr) j_λ(qR) V_αα'(r, R) j_l'(p'r) j_λ'(q'R),
    V_αα'(r, R) = ∫dr̂ dR̂ Y_α† V(r, R) Y_α' = (8π²/(2J+1)) Σ_M ∫dx [Y_α^{JM†} V Y_α'^{JM}](r̂ = ẑ, R̂ = (√(1−x²), 0, x)),

    ⟨p q α|V_D^(3)|p' q' α'⟩ = δ_l0 δ_l'0 exp(−(p² + p'²)/Λ²) K_αα'(q, q'),
    K_αα'(q, q') = (g_D/π²) (2/(2J+1)) Σ_M ∫dx Y_α†(ẑ) [T_13 σ_3^i σ_1^j + T_23 σ_3^i σ_2^j] M^ij(q ẑ − q') Y_α'(q̂'),

    ⟨p q α|V_E^(3)|p' q' α'⟩ = δ_l0 δ_λ0 δ_l'0 δ_λ'0 δ_ss' δ_jj' δ_II' δ_tt' δ_TT' g_E ⟨τ_1·τ_2⟩_t/(4π⁴)
                               exp(−(p² + p'²)/Λ²) exp(−3(q² + q'²)/(4Λ²)),       ⟨τ_1·τ_2⟩ = 1 (t = 1), −3 (t = 0).

Y_α: spin-angle functions of SPEC (Condon-Shortley, couplings in written order, no factor i^l), including Y_00
of the pair in K. In the frame used, all spin-angle functions and the matrices σ_1^a σ_2^b (no single y),
i σ_1^a σ_2^b σ_3^c (odd number of y) are real; the isospin matrix elements ⟨τ_1·τ_2⟩, ⟨τ_1·τ_3⟩, ⟨τ_2·τ_3⟩,
⟨−i τ_1×τ_2·τ_3⟩ between the classes (t, T) are computed from the 8 × 8 matrices. For equal parity of α and α'
the terms M = +½ and −½ are equal (reflection at the xz plane), so only M = +½ is evaluated.

## 3. Method

1. `tnf_init`: Gauss-Legendre meshes in r (4 panels to 20 fm, 168 points), R (4 panels to 14 fm, 140 points) and
   x (48 points); Fourier-Bessel matrices T_l(r_i, p_j) = √(2/π) w_j p_j² j_l(p_j r_i) and
   B_l(p_j, r_i) = √(2/π) w_i r_i² j_l(p_j r_i) (the same for q, R); spin-angle functions on the x mesh; the cD
   kernel K_αα'(q_i, q_j) on the q mesh (200 Gauss-Legendre points in x); regulator tables.
2. `tnf_apply`, two-pion exchange: Ψ_α(p, q) → i^(l+λ) Ψ_α(r, R) (two matrix products per channel);
   at every (r, R): Σ_α' V_αα'(r, R) Ψ_α'(r, R) by the x integration with the explicit spin matrices applied to the
   8-component spinor Σ_α' Y_α' Ψ_α' of every isospin class (the matrix V_αα' is never stored; the cost is linear
   in the number of channels); back transformation. The radial functions d, a, e are evaluated from the closed
   forms (scaled complementary error function) or, for Λx < 1.2, from the power series of U (27 terms).
3. cD: Ψ is integrated over p with exp(−p²/Λ²) and multiplied with K; cE: two integrals and an outer product.

With the default `interp = 0` the wave function enters only through its values at the mesh points with the
weights of its own mesh. The discrete operator then is the matrix of the exact partial-wave matrix elements
between the mesh momenta (up to the accuracy of the r, R, x integrations), applied with the quadrature of the
wave-function mesh, as in a momentum-space calculation; it is symmetric to rounding.

## 4. Files

| file | content |
|---|---|
| `src/tnf_mod.f90` | the module |
| removed: `src/tnf_driver.f90` | stand-alone driver for wave-function files (SPEC Sec. 4) |
| removed: `src/tnf_literal.f90` | Eq. (1) as printed, 8 × 8 spin and isospin matrices, six permutations; partial-wave coupling terms with general Y_lm (reference of the tests; independent of `tnf_mod`) |
| removed: `src/testwf.f90` | model wave function of the test suite: normalisation, projection on partial waves; a second smooth test state |
| removed: `src/test_radial.f90` | radial functions against numerical Fourier integrals; Bessel functions; Λ → ∞ |
| removed: `src/test_me.f90` | validation 1: matrix elements against the direct evaluation of Eq. (1); operator identities; Λ series |
| removed: `src/test_sym.f90` | validation 2: symmetries |
| removed: `src/test_pw.f90`, `src/test_mc.f90`, `combine_mc.py` | validations 3 and 5: model wave function in partial waves and by Monte Carlo integration; accuracy scan; timing |
| removed: `src/test_limits.f90` | validation 4: large cutoff, closed forms |
| removed: `src/kinds.f90, quadrature.f90, angmom.f90, wavefunction.f90, phi.f90` | copies from the test suite of the earlier project; the module is now compiled with `kinds`, `quadrature`, `angmom` of `../faddeev/src` |
| removed: `Makefile`, `run_tests.sh` | build; all test runs with their command lines |
| `logs/` | output of the runs quoted below (first line of each log: the command) |

## 5. Validation

All numbers are for Λ = 450 MeV, c1 = −1.23, c3 = −4.65, c4 = 3.28 GeV⁻¹, c_D = 0.8918, c_E = −0.38595 unless stated.
"Model wave function": the antisymmetric J = T = ½ state of the test suite (`wavefunction.f90`, seed 20261201;
P_S = 0.898, P_S' = 0.018, P_D = 0.085; Gaussian widths 0.68 to 1.48 fm⁻¹), which has partial waves up to j = 5 only.
It has no short-range correlations, so the expectation values are large and dominated by c_E.

### 5.1 Assignment (`logs/test_me_nth14.log`)

20 random sets of momenta, 64 × 64 spin-isospin matrices from `tnf_literal`, sum of the terms and each term;
largest deviation relative to the largest element:

| identity | deviation |
|---|---|
| V^(1) + V^(2) + V^(3) = sum of the six permutations of Eq. (1) | 3.2e-16 |
| V^(3) symmetric under the exchange of nucleons 1 and 2 | 1.4e-16 |
| V^(1) = cyclic image of V^(3) | 1.5e-16 |
| V^(3) hermitian; full force hermitian | 0; 0 |
| full force symmetric under the exchange of nucleons 1 and 3 | 4.0e-16 |

### 5.2 Normalisation and signs relative to Eq. (1) (`logs/test_me_*.log`)

⟨p q α|V_k^(3)|p' q' α'⟩ of the module (coordinate space for c1, c3, c4) against the five-dimensional angular
integral of the momentum-space expression (`tnf_literal`; 14 Gauss-Legendre points in each polar angle, 28 in each
azimuth), for 13 channels (¹S₀, ³S₁, ³D₁ with λ = 0; ³S₁, ³D₁ with λ = 2; ³P₀, ¹P₁ (I = ½, 3/2), ³P₁, ¹D₂; two with
T = 3/2; one pair-symmetric), all 169 channel pairs. Largest deviation relative to the largest element of the term:

| (p, q, p', q') fm⁻¹ | c1 | c3 | c4 | cD | cE |
|---|---|---|---|---|---|
| (0.30, 0.50, 0.70, 0.20) | 3.3e-7 | 4.8e-7 | 6.8e-7 | 1.5e-13 | 6.1e-13 |
| (1.00, 0.80, 0.60, 1.20) | 3.4e-8 | 6.4e-8 | 6.4e-8 | 9.0e-11 | 7.2e-13 |
| (0.45, 1.50, 1.10, 0.35) | 9.9e-9 | 9.8e-9 | 8.3e-9 | 1.5e-14 | 1.3e-12 |
| (1.80, 0.40, 0.25, 1.60) | 7.9e-9 | 6.6e-9 | 2.7e-9 | 1.6e-13 | 1.2e-12 |
| (2.20, 1.90, 1.40, 2.50) | 3.6e-7 | 6.7e-7 | 2.2e-7 | 6.9e-6 | 1.9e-13 |

The deviations of the first four rows are the cut of the plane-wave matrix elements at r = 20 fm, R = 14 fm (the
integrand falls off like exp(−M r) only): with r ≤ 30 fm, R ≤ 21 fm (`test_me_nth14_rmax30.log`) they are
1.2e-10, 1.8e-10, 8.1e-11 (first row) and below 3.5e-11 (rows 2 to 4). The last row is limited by the direct
evaluation: with 20 × 40 points per direction (`test_me_nth20_rmax30.log`) it is 2.2e-10, 3.9e-10, 9.5e-11 for
c1, c3, c4 and 3.4e-8 for cD (6.9e-6 with 14 × 28 points).
Matrix elements between T = ½ and T = 3/2 and between pair-antisymmetric and pair-symmetric channels: below 1e-13
of the largest element in the direct evaluation, below 1e-18 in the module.
Λ = 900 MeV, coordinate meshes with twice the points, 96 x points (`test_me_lam900.log`): c1, c3, c4 agree to
4.3e-7 (first row), 3.1e-8, 8.8e-9, 3.7e-9, 6.9e-8.

These tests fix the module relative to the transcription of Eq. (1) in `tnf_literal.f90`, term by term; they do
not test the transcription nor the factor (2π)⁻⁶ (Sec. 5.6).

### 5.3 Symmetries (`logs/test_sym.log`)

| check | result (largest deviation, relative) |
|---|---|
| Eq. (1), V^(3) and full force, 20 random momenta and rotations: V(Rk', Rk) = D(R) V(k', k) D(R)† | ≤ 9.5e-15 |
| the same: V(−k', −k) = V(k', k); [V, T^a] = 0 for a = x, y, z | 0; ≤ 2.1e-16 |
| module: ⟨p q α\|V\|p' q' α'⟩ = ⟨p' q' α'\|V\|p q α⟩, 12 channels, 4 sets of momenta, two separate evaluations | c1 3.1e-16, c3 4.8e-16, c4 4.7e-16, cD 6.9e-16, cE 0 |
| module: ⟨Φ\|V_k Ψ⟩ − ⟨V_k Φ\|Ψ⟩ through `tnf_apply_terms`, two different states, 42 channels, meshes of SPEC | ≤ 6.7e-16 MeV (values 0.02 to 1.4 MeV) |
| the same with `interp` = 1 or 2 (interpolated Ψ) | up to 4e-5 MeV: these modes are not symmetric |
| module without any selection rule (`checkmode`), input: model wave function, j ≤ 3; V_k^(3)Ψ in 40 + 38 + 40 output channels that are pair-symmetric and/or of negative parity | ≤ 1e-18 MeV fm³ (allowed channels: 0.07 to 3.6) |
| the same, 12 output channels with T = 3/2 | ≤ 2e-16 MeV fm³ |
| M = +½ only (default) against the sum over both M | ≤ 1.3e-15 |
| V Ψ for M_T = −½ against M_T = +½ (input with T = ½ and T = 3/2 components) | ≤ 2.3e-16 |
| T = 3/2 output for T = ½ input and the reverse | ≤ 1.2e-16 |
| V_{αJM, α'J'M'}(r, R) from a four-dimensional angular integration with general Y_lm, J, J' = ½, 3/2, all M (28 states), two points (r, R), c1, c3, c4: elements with (J, M) ≠ (J', M') | ≤ 9.1e-15 |
| the same: differences between the values of M; difference to the matrix of the module (J = ½) | ≤ 3.6e-14; ≤ 3.5e-14 |
| the same for the cD kernel K(q, q'), two momentum pairs (grid 20 × 40) | ≤ 3.2e-15; ≤ 2.3e-14; ≤ 3.6e-14 |

The force is a scalar under rotations and even under parity and commutes with the total isospin: J, parity, T and
M_T are conserved and the matrix elements depend neither on M nor on M_T (the same numbers for ³He and ³H; `twoMT`
enters only through the explicit isospin states). V^(3) maps pair-antisymmetric states onto pair-antisymmetric
states. Nothing is broken; a wave function with T = 3/2 components (Coulomb, charge dependence) is treated exactly,
the blocks T = ½ and T = 3/2 do not mix.

### 5.4 Model wave function: partial waves against a three-dimensional evaluation; partial-wave cutoffs (`logs/test_pw.log`, `logs/test_mc*.log`)

Partial-wave route: Ψ projected on the 42 channels with j ≤ 5 (T = ½) on the meshes of SPEC (norm 0.9999991545),
`tnf_expect`. Three-dimensional route (`test_mc`), with no partial waves and without `tnf_mod`:

    ⟨Ψ|V|Ψ⟩ = (2π)⁻⁶ ∫d³p d³q d³p' d³q' Ψ†(p, q) Ṽ(p, q; p', q') Ψ(p', q'),

Ψ(p, q) from `psi_eval` of the test suite (64 spin-isospin components), Ṽ from `tnf_literal` (the part V^(3) and,
separately, the sum of all six permutations), Monte Carlo integration over the twelve variables with importance
sampling ((p, q) from a mixture of five densities y^(2k) exp(−y²/(2β²)) in the six-dimensional variable
y = (√2 p, −√(3/2) q); (p', q') with probability ½ from the same mixture, else Gaussian around (p, q) with the
widths of the regulators), generator MRG32k3a, errors from the scatter of the means of 480 batches per sample.
Three samples of 4.8e8 points (seeds 12345, 2026, 777), weighted mean (`test_mc_combined.log`), MeV:

| term | partial waves, 3⟨V_k^(3)⟩ | Monte Carlo, 3⟨V_k^(3)⟩ | (MC − PW)/σ | Monte Carlo, ⟨V_123,k⟩ (six permutations) | (MC − PW)/σ |
|---|---|---|---|---|---|
| c1 | 0.64927837 | 0.65024 ± 0.00054 | +1.78 | 0.64926 ± 0.00030 | −0.06 |
| c3 | 1.06792839 | 1.07223 ± 0.00275 | +1.56 | 1.07028 ± 0.00194 | +1.21 |
| c4 | 0.61631139 | 0.61960 ± 0.00195 | +1.69 | 0.61816 ± 0.00136 | +1.36 |
| cD | −0.11048261 | −0.11065 ± 0.00021 | −0.83 | −0.11055 ± 0.00010 | −0.67 |
| cE | 7.33718696 | 7.33794 ± 0.00071 | +1.05 | 7.33789 ± 0.00071 | +1.00 |
| sum | 9.56022251 | 9.56932 ± 0.00483 | +1.88 | 9.56520 ± 0.00322 | +1.54 |

Both Monte Carlo columns estimate the same number: the model wave function is antisymmetric to rounding
(`test_pw`: |Ψ(Pk, Pm, Pt) + Ψ(k, m, t)| ≤ 2.1e-17 for the three transpositions at 200 random sets of momenta, |Ψ| up to
4.3e-2), so ⟨V_123⟩ = 3⟨V^(3)⟩ exactly. On the same sample the difference of the two estimates is
−0.00097 ± 0.00046 (c1), −0.0018 ± 0.0024 (c3), −0.0013 ± 0.0017 (c4), 0.00010 ± 0.00015 (cD), −0.00003 ± 0.00009 (cE) MeV.
The estimates of c1, c3, c4 (and of the two columns) are correlated, since they use the same points.
Single samples deviate from the partial-wave values by up to 2.2σ (3⟨V^(3)⟩ of c1, c3, c4, first sample) and 2.6σ
(⟨V_123⟩ of c1, c3, c4, third sample). The difference of the two estimates, whose exact value is zero, has χ² = 4.9
(c1), 9.4 (c3, c4), 6.2 (cD), 0.4 (cE) for the three samples (three degrees of freedom): the errors from the batch means
are probably too small by a factor of about 1.5 for the two-pion exchange and the cD term (rare points with large
weights). The Monte Carlo evaluation therefore confirms the partial-wave values to 1e-4 (cE), 1e-3 to 2e-3 (c1, cD)
and 3e-3 to 5e-3 (c3, c4) of the terms and is no test beyond that level.

Dependence on the partial-wave cutoff (`test_pw`; the model state has no components beyond j = 5; the norm carried by
j ≤ 0 … 5 is 0.3464, 0.7732, 0.9335, 0.9909, 0.9979, 1.0000). (a) 3⟨Ψ|V_k^(3)|Ψ_jmax⟩ with the complete bra and the
input cut at j ≤ jmax, (b) 3⟨Ψ_jmax|V_k^(3)|Ψ_jmax⟩, MeV:

| jmax | (a) c1 | c3 | c4 | cD | cE | sum | (b) c1 | c3 | c4 | sum |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 0.25305 | 0.53429 | 0.31860 | −0.05524 | −3.66859 | −2.61789 | 0.25604 | 0.58591 | 0 | −2.82665 |
| 1 | 0.51481 | 0.99694 | 0.67375 | −0.11048 | 7.33719 | 9.41221 | 0.58089 | 1.21018 | 0.71681 | 9.73459 |
| 2 | 0.65826 | 0.99552 | 0.55253 | −0.11048 | 7.33719 | 9.43302 | 0.63557 | 0.96549 | 0.49221 | 9.31998 |
| 3 | 0.64728 | 1.04954 | 0.60265 | −0.11048 | 7.33719 | 9.52617 | 0.64745 | 1.03300 | 0.58702 | 9.49418 |
| 4 | 0.64984 | 1.07029 | 0.61822 | −0.11048 | 7.33719 | 9.56505 | 0.65016 | 1.07314 | 0.62012 | 9.57012 |
| 5 | 0.64928 | 1.06793 | 0.61631 | −0.11048 | 7.33719 | 9.56022 | 0.64928 | 1.06793 | 0.61631 | 9.56022 |

(cD and cE act in l = 0 only: complete from j = 1; for jmax = 0 only the ¹S₀ channels contribute, in (b) the cD term
then vanishes, because it connects ¹S₀ and ³S₁.) (c) V_k^(3)Ψ in the ten output channels with j ≤ 1:
‖V_k^(3)(Ψ_jmax − Ψ)‖/‖V_k^(3)Ψ‖:

| jmax | c1 | c3 | c4 | cD | cE |
|---|---|---|---|---|---|
| 0 | 0.95 | 0.91 | 0.55 | 0.15 | 0.95 |
| 1 | 0.20 | 0.35 | 0.34 | 0 | 0 |
| 2 | 0.19 | 0.22 | 0.12 | 0 | 0 |
| 3 | 2.2e-3 | 4.6e-3 | 4.2e-3 | 0 | 0 |
| 4 | 2.0e-3 | 2.9e-3 | 1.8e-3 | 0 | 0 |

For this compact state, leaving out the input channels with j ≥ 2 changes the two-pion-exchange part of V^(3)Ψ in
the low channels by 20 to 35 %, those with j ≥ 3 by 12 to 22 %, those with j ≥ 4 by 0.2 to 0.5 %, j = 5 alone by 0.2 to
0.3 %. For the wave functions of the solver the contribution of j = 5 to ⟨V_3N⟩ is 2e-4 MeV, that of j = 4 is
3e-3 MeV (Sec. 5.6). Adding the 20 channels with T = 3/2 to the
tables changes V^(3)Ψ in the T = ½ channels by at most 2.7e-15 MeV fm³ and gives zero in the T = 3/2 channels.

### 5.5 Large cutoff and closed forms (`logs/test_limits.log`, `test_radial.log`, `test_me_cutoff_series.log`, `test_me_lam900.log`)

For Λ → ∞: F → 1, C → −1/3, M^ab(q) → q^a q^b/(q² + M²) − δ^ab/3, i.e. Eq. (1) turns into the N2LO force without
regulator, with the δ-function part of the pion-exchange tensor removed. In coordinate space
U → e^{−Mx}/(4πx), a → −d → (1 + Mx) e^{−Mx}/(4πx³), e → −(3 + 3Mx + M²x²) e^{−Mx}/(4πx⁵) (`unreg`).

| quantity | Λ = 450 | 1000 | 2000 | 5000 | 20000 | 100000 MeV |
|---|---|---|---|---|---|---|
| C + 1/3 | 3.78e-2 | 1.00e-2 | 2.82e-3 | 4.84e-4 | 3.14e-5 | 1.27e-6 |
| leading terms (2/3)(M/Λ)² − (2√π/3)(M/Λ)³ | 2.86e-2 | 9.59e-3 | 2.79e-3 | 4.83e-4 | 3.14e-5 | 1.27e-6 |
| V_αα'(r, R), regularised − unregularised, (r, R) = (1.0, 0.8) fm | 1.0 | 0.96 | 0.32 | 4.2e-6 | 4.0e-16 | 4.0e-16 |
| the same, (2.2, 1.5) fm | 1.1 | 0.96 | 8.7e-2 | 9.3e-11 | 2.4e-16 | 2.4e-16 |
| the same, (0.6, 2.0) fm | 0.18 | 1.7e-7 | 1.5e-16 | 1.5e-16 | 1.5e-16 | 1.5e-16 |
| the same, (3.0, 0.5) fm | 0.69 | 8.6e-3 | 7.6e-11 | 3.5e-16 | 3.5e-16 | 3.5e-16 |
| cD matrix element (below), q = q' = 0.5 fm⁻¹: (module − limit)/limit | −0.33 | −8.7e-2 | −2.4e-2 | −4.1e-3 | −2.6e-4 | −1.0e-5 |

(Rows 3 to 6: six channels, largest deviation over the channel pairs and over c1, c3, c4, relative to the largest
element of the unregularised matrix.) In momentum space, Eq. (1) evaluated directly for increasing Λ against the
expression with all regulators 1 and C = −1/3 (169 channel pairs, relative to the largest element):

| (p, q, p', q') = (0.3, 0.5, 0.7, 0.2) fm⁻¹ | Λ = 450 | 900 | 1800 | 3600 | 7200 | 14400 | 28800 | 115200 |
|---|---|---|---|---|---|---|---|---|
| c1 | 0.36 | 0.11 | 2.8e-2 | 7.0e-3 | 1.8e-3 | 4.4e-4 | 1.1e-4 | 6.9e-6 |
| c3 | 0.48 | 0.16 | 4.5e-2 | 1.2e-2 | 3.0e-3 | 7.6e-4 | 1.9e-4 | 1.2e-5 |
| c4 | 0.46 | 0.15 | 4.1e-2 | 1.0e-2 | 2.7e-3 | 6.7e-4 | 1.7e-4 | 1.0e-5 |
| cD | 0.36 | 0.12 | 3.2e-2 | 8.3e-3 | 2.1e-3 | 5.3e-4 | 1.3e-4 | 8.4e-6 |
| cE | 0.14 | 3.8e-2 | 9.5e-3 | 2.4e-3 | 6.0e-4 | 1.5e-4 | 3.7e-5 | 2.3e-6 |

The deviations fall like Λ⁻²; at (2.2, 1.9, 1.4, 2.5) fm⁻¹ from 0.92 to 0.98 (Λ = 450) to 4.2e-5 to 7.2e-5 (Λ = 115200).
The module itself at Λ = 900 MeV (twice the coordinate points) has the same distance to the unregularised force
as the direct evaluation at Λ = 900 (0.106, 0.162, 0.148, 0.115, 0.038 at the first set), see Sec. 5.2 for their
agreement. Radial functions (`test_radial`): closed forms against numerical Fourier integrals to 4.7e-13 (U),
1.1e-13 (d), 4.0e-14 (e) for x ≤ 8 fm, a to 6.9e-13 for 0.1 ≤ x ≤ 8 fm; a(0) = −1.9e-17 fm⁻³ (C G(0) = −7.16e-2 fm⁻³); power
series against closed form at Λx = 1.2: 2.9e-12; ratios to the unregularised functions for Λ ≥ 5000 MeV at
x = 0.5, 1, 2 fm: 1 to 8e-16.

Closed forms:

1. cD term between ¹S₀ (t = 1) and ³S₁ (t = 0), λ = λ' = 0, I = ½ (angular integral of M^ij(q − q') done
   analytically; S = ⟨T_13 σ_1·σ_3 + T_23 σ_2·σ_3⟩ = 6, z± = ((q ± q')² + M²)/Λ², E_1: exponential integral):

       ⟨p q α|V_D^(3)|p' q' α'⟩ = exp(−(p² + p'²)/Λ²) g_D S/(48π⁴ q q') { (1 + 3C) Λ² e^{−M²/Λ²} [e^{−(q−q')²/Λ²} − e^{−(q+q')²/Λ²}]
                                  − M² [E_1(z−) − E_1(z+)] }
                                → −g_D S M²/(48π⁴ q q') ln[((q + q')² + M²)/((q − q')² + M²)]      (Λ → ∞).

   Module against the first form: relative deviation ≤ 5.3e-14 for Λ = 450, 700, 1000, 2000, 5000, 20000, 100000 MeV
   and four sets of momenta (Λ = 450, p = p' = 0, q = q' = 0.5 fm⁻¹: 0.311665801323 MeV fm⁶ both); approach to the
   second form: last row of the first table.
2. cE term: the expression of Sec. 2; module against it: 4.4e-16 (¹S₀ and ³S₁, two sets of momenta).
3. c3 and c4 terms without regulator against the two-pion-exchange force in the form of Fujita and Miyazawa,

       V_c3^(3) + V_c4^(3) = A {X_13, X_23} {τ_1·τ_3, τ_2·τ_3} + Cc [X_13, X_23] [τ_1·τ_3, τ_2·τ_3],
       X_i3 = Y(x_i) σ_i·σ_3 + T(x_i) S_i3,   Y = e^{−Mx}/(Mx),   T = (1 + 3/(Mx) + 3/(Mx)²) Y,
       A = g_A² c3 M⁶/(1152π² F⁴) = −0.064570 MeV,   Cc = −g_A² c4 M⁶/(2304π² F⁴) = −0.022773 MeV

   (x_i = r_i − r_3, S_i3: tensor operator; curly brackets: anticommutators): 20 random (r, R), 64 × 64 matrices,
   largest relative deviation 1.6e-15. Cc/A = −c4/(2 c3) (0.353 for the constants of SPEC; ¼ for c4 = −c3/2).

### 5.6 Wave functions of the Faddeev solver (`logs/driver_sms*.log`; `../faddeev/logs/tnf_smoke_sms450_*.log`)

Wave-function files of `../faddeev/output` (SMS N4LO+ potential, j ≤ 5, T = ½ and 3/2, meshes of SPEC; the
files `*_full.wf` hold Ψ in the output basis of the solver, j ≤ 5, λ ≤ 7, l + λ ≤ 8: 51 channels), `tnf_driver` with the
default settings, MeV:

| wave function | ⟨Ψ\|Ψ⟩ | c1 | c3 | c4 | cD | cE | 3⟨Ψ\|V^(3)\|Ψ⟩ | divided by ⟨Ψ\|Ψ⟩ |
|---|---|---|---|---|---|---|---|---|
| ³He, Λ = 450, calculated with this force (`tnf_smoke_sms450_3He_j5_full.wf`) | 0.999270 | −0.067256 | −0.335964 | −0.359702 | −0.168193 | 0.483098 | −0.448018 | −0.448345 |
| ³H, Λ = 450, calculated with this force (`tnf_smoke_sms450_3H_j5_full.wf`) | 0.999349 | −0.069558 | −0.346726 | −0.371422 | −0.175133 | 0.507638 | −0.455201 | −0.455497 |
| ³He, Λ = 450, NN force only (`sms450_3He_j5_full.wf`) | 0.999205 | −0.045581 | −0.246631 | −0.296325 | −0.156848 | 0.523159 | −0.222226 | −0.222403 |
| ³H, Λ = 450, NN force only (`sms450_3H_j5_full.wf`) | 0.999296 | −0.047133 | −0.254699 | −0.306443 | −0.163849 | 0.551874 | −0.220250 | −0.220405 |
| ³He, Λ = 500, NN force only (`sms500_3He_j5_full.wf`) | 0.998851 | −0.066633 | −0.448538 | −0.485960 | 0.266407 | 0.441619 | −0.293105 | −0.293442 |
| ³H, Λ = 500, NN force only (`sms500_3H_j5_full.wf`) | 0.998966 | −0.069206 | −0.465457 | −0.504518 | 0.279082 | 0.467126 | −0.292973 | −0.293276 |

(Λ = 450: c_D = 0.8918, c_E = −0.38595; Λ = 500: c_D = −1.2788, c_E = −0.38214, `tnf_driver file lambda=500`.)

The first two wave functions come from the solver linked with a copy of `src/tnf_mod.f90` that is identical to
the present file (`../faddeev/build_tnf/snapshot/`), c_D = 0.8918, c_E = −0.38595. Its results
(`../faddeev/logs/tnf_smoke_sms450_3He_j5.log`, `..._3H_j5.log`; ⟨V_3N⟩ there with Ψ in the 62 Faddeev channels on the
left) against the reference values of SPEC Sec. 6:

| MeV | ³He | reference | ³H | reference |
|---|---|---|---|---|
| E | −7.7382451 | −7.7396739 | −8.4812286 | −8.4831 |
| ⟨V_3N⟩ | −0.448522 | −0.452 | −0.455695 | −0.460 |
| E without three-nucleon force (header of the files) | −7.402076 | | −8.142250 | |

- ⟨V_3N⟩ is smaller in magnitude than the reference by 0.8 % (³He) and 0.9 % (³H), the energies are less bound by
  1.4 and 1.9 keV. The origin is not established. For comparison, ⟨T⟩ and ⟨V_NN⟩ of the same ³He run differ from
  the reference by 3 and 5 keV (34.7168 against 34.72, −42.0065 against −42.0112; `../faddeev/README.md`). With the
  input channels of the force extended to j ≤ 7 the solver gives E(³He) = −7.7383805, ⟨V_3N⟩ = −0.448651.
- The values of the driver for the files (−0.448345, −0.455497 after division by the norm) are below the values
  of the solver by 1.8e-4 and 2.0e-4 MeV in magnitude: the files hold Ψ in the cut output basis (norm 0.99927 and
  0.99935), the solver uses Ψ in its 62 Faddeev channels.
- This comparison is the only test of the convention ⟨p'q'|V|pq⟩ = (2π)⁻⁶ Ṽ and of the absolute signs. The terms
  are between 0.07 and 0.51 MeV in magnitude and cancel to a large part, so a factor 2, another power of 2π or a
  wrong sign of any term is excluded; deviations of single terms at the level of a few per cent of a term are not.
- Arithmetic with the numbers above: the shift of the energy by the force is −0.3362 (³He), −0.3390 MeV (³H), the
  first-order values with the NN-only wave functions are −0.2224, −0.2204 MeV, and 2ΔE − E_1 = −0.4499, −0.4576 MeV
  is the second-order estimate of ⟨V_3N⟩ (direct: −0.4485, −0.4557). This relation holds for any hermitian V^(3); it
  checks that solver and module are used consistently, not the force.

Dependence on the channels of the file, wave function cut on both sides at j ≤ jmax (not recalculated), 3⟨Ψ|V^(3)|Ψ⟩ in MeV:

| jmax | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| channels | 4 | 14 | 28 | 38 | 50 | 51 |
| ³He with the force | −0.15606 | −0.39858 | −0.42906 | −0.44510 | −0.44781 | −0.44802 |
| ³H with the force | −0.16314 | −0.40307 | −0.43590 | −0.45219 | −0.45499 | −0.45520 |
| ³H, NN force only | −0.17743 | −0.18731 | −0.20456 | −0.21759 | −0.22010 | −0.22025 |

Numerical settings for these wave functions: Sec. 6.

## 6. Numerical settings and their convergence

Components of `tnf_options`:

| component | default | meaning |
|---|---|---|
| `interp` | 0 | how Ψ enters the Fourier-Bessel transformation: 0: with the weights of its own mesh; 1: cubic splines in p and q, integrated exactly from 0 to the last mesh point; 2: local polynomials of degree `ideg` (7) |
| `nx` | 48 | Gauss-Legendre points in x = r̂·R̂ |
| `redge`, `nrpts` | 0, 3, 6, 12, 20 fm; 48, 40, 48, 32 | Gauss-Legendre panels in r (168 points) |
| `sedge`, `nspts` | 0, 2, 4, 8, 14 fm; 36, 32, 44, 28 | panels in R (140 points) |
| `nxD` | 200 | points of the angular integral of the cD kernel |
| `checkmode` | .false. | tests: both M, no selection rules |
| `unreg` | .false. | tests: radial functions without regulator |
| `verbose` | .false. | print the settings in `tnf_init` |

There is no cutoff in the momenta other than the mesh of the wave function, and no interpolation of Ψ in the
default mode; the cD and cE terms are evaluated on the mesh of Ψ without further approximation.

Convergence (`logs/test_pw.log`, part "Accuracy settings"). Reference: Ψ given on momentum meshes with 120 + 40
points for p and q (same intervals), 96 x points, 400 r points up to 30 fm, 328 R points up to 20 fm, 400 points in
the cD kernel. Columns: deviation of 3⟨Ψ|V_k^(3)|Ψ⟩ from the reference in MeV; last column: largest deviation of
V_k^(3)Ψ (k = c1, c3, c4) at a mesh point of SPEC relative to the largest |V_k^(3)Ψ|.

(a) Model wave function (compact, components up to a Gaussian width of 1.48 fm⁻¹); reference values 0.64928264,
1.06795308, 0.61632768, −0.11048282, 7.33719060 MeV:

| setting, momentum meshes of SPEC | c1 | c3 | c4 | cD | cE | V Ψ |
|---|---|---|---|---|---|---|
| default | −4.3e-6 | −2.5e-5 | −1.6e-5 | 2.1e-7 | −3.6e-6 | 2.0e-5 |
| x points 24, 32, 64; r, R points × 0.75, × 1.5; upper ends 14/10, 16/11, 26/18 fm; cD kernel 100, 400 points; all finer (x 96, points × 2, 30/20 fm); more digits in `driver_model_3He.log` | change ≤ 1e-9 | ≤ 1e-8 | ≤ 1e-8 | ≤ 1e-10 | ≤ 1e-9 | unchanged |
| r, R points × 0.5 | −4.3e-6 | −2.5e-5 | −1.6e-5 | | | 2.0e-5 (c4: 1.1e-5 instead of 5.8e-6) |
| `interp` = 1 (splines) | 1.2e-4 | −5.7e-5 | −4.7e-5 | | | 1.3e-4 |
| `interp` = 2, degree 3 | 1.2e-3 | −1.9e-3 | −1.4e-3 | | | 1.0e-3 |
| `interp` = 2, degree 7 | −2.4e-4 | −3.5e-4 | −2.3e-4 | | | 3.3e-4 |
| `interp` = 2, degree 11 | 2.1e-5 | 8.2e-4 | 5.7e-4 | | | 3.8e-4 |

(b) State with the range of a realistic wave function, Ψ_α ∝ p^l q^λ exp(−K²/(2.3 fm⁻¹)²)/(K² + (0.43 fm⁻¹)²)^(2+(l+λ)/2),
K² = p² + ¾q², 42 channels; reference values 0.04018439, 0.03990043, 0.05154777, 0.05548452, −0.10144331 MeV:

| setting, momentum meshes of SPEC | c1 | c3 | c4 | cD | cE | V Ψ |
|---|---|---|---|---|---|---|
| default | 3.8e-11 | 3.4e-10 | −2.3e-10 | −3.9e-11 | −5.6e-11 | 4.5e-7 |
| x points 24, 32, 64; r, R points × 0.75, × 1.5; upper ends 26/18 fm; cD kernel 100, 400 points; all finer | change ≤ 1e-12 | ≤ 1e-12 | ≤ 1e-12 | ≤ 1e-14 | ≤ 1e-14 | unchanged |
| r, R points × 0.5 | 3.8e-11 | 3.4e-10 | −2.3e-10 | | | 7.4e-5 |
| upper ends 14/10 fm | 6.0e-13 | 4.3e-10 | −2.8e-10 | | | 8.7e-6 |
| upper ends 16/11 fm | 3.6e-11 | 3.4e-10 | −2.3e-10 | | | 1.1e-6 |
| `interp` = 1 (splines) | −5.8e-7 | −2.8e-6 | 1.1e-6 | | | 3.3e-5 |
| `interp` = 2, degree 3 | −6.6e-6 | −3.1e-5 | 1.2e-5 | | | 3.6e-4 |
| `interp` = 2, degree 7 | 1.2e-7 | −1.1e-6 | 8.4e-7 | | | 7.4e-6 |
| `interp` = 2, degree 11 | 1.3e-8 | −1.6e-7 | 1.2e-7 | | | 2.6e-6 |

The remaining deviation of the default is the quadrature error of the SPEC momentum meshes for the state itself
(the norm of the model state on these meshes is 0.9999991545, on the fine meshes 1.0000000000); it does not depend
on any setting of the module. Interpolating Ψ on the SPEC meshes (modes 1 and 2) is less accurate than using
their quadrature, and these modes do not give a symmetric matrix (Sec. 5.3); they are kept for tests only.

(c) Wave functions of the solver (`logs/driver_sms450_3He_with3NF.log`, `..._3H_with3NF.log`): change of
3⟨Ψ|V^(3)|Ψ⟩ = −0.448018 (−0.455201) MeV with x points 32 or 64: ≤ 2e-15 MeV; r, R points × 0.75: −2.5e-12
(−2.7e-12), × 1.5: 2.3e-14 (4.1e-14); upper ends of r and R × 0.75: −1.8e-11 (−1.4e-11), × 1.3: 3.5e-12 (3.7e-12);
cD kernel with 400 points: 0; `interp` = 1: −9.8e-6 (−1.0e-5), `interp` = 2: −2.7e-6 (−2.9e-6) MeV.

(d) Plane-wave matrix elements (Sec. 5.2): up to 7e-7 of the largest element at the lowest momenta with the
default upper ends 20 and 14 fm, 1.8e-10 with 30 and 21 fm. This cut does not show up in (a) to (c): the wave
functions transformed to coordinate space are negligible at these distances (rows "upper ends").

Timing with 12 threads, meshes of SPEC (56 × 64 points): `tnf_init` 0.04 s, one `tnf_apply` 0.047 s for 42
channels (j ≤ 5, T = ½) and 0.070 s for 62 channels (T = ½ and 3/2) (`logs/test_pw.log`); 0.04 s and 0.065 s for the
51 channels of the wave-function files (`logs/driver_sms500_*.log`).

## 7. Limitations, not verified

- J = ½ only; channels of SPEC Sec. 2 with T = ½ and 3/2 (both parities and pair symmetries are possible in
  `checkmode`, used in tests only). Only the N2LO terms of Eq. (1).
- The normalisation convention of Eq. (1) and the absolute signs are confirmed only by the comparison with the
  reference values of ⟨V_3N⟩ and E for ³He and ³H (Sec. 5.6), to 0.8 to 0.9 % of ⟨V_3N⟩ and 1.4 to 1.9 keV in E. The origin
  of these differences is not established (wave function and NN potential of the solver, partial-wave cut, or
  the force).
- Sec. 5.2 compares the module with a second implementation of Eq. (1) written by the same author from the same
  reading of the paper (`tnf_literal.f90`, compared with the LaTeX source of the paper). Independent of that reading
  are only the symmetry tests, the Fujita-Miyazawa form of the c3 and c4 terms in the limit Λ → ∞ and Sec. 5.6; the c1
  term, the constant C (formula of the paper, checked through a(0) = 0) and the regulator of the cD and cE terms
  have no further independent check.
- Λ = 500 MeV: only the first-order values of Sec. 5.6 with the NN-only wave functions; no bound-state
  calculation with the force, no reference value.
- Default mode: Ψ is taken to vanish beyond the last mesh point, and the momentum meshes must integrate Ψ times
  smooth functions (spherical Bessel functions up to r = 20 fm); this was tested for the meshes of SPEC only.
- For cutoffs much larger than 500 MeV the coordinate meshes have to be refined (tested: Λ = 900 MeV with twice the
  points and 96 x points); the limit Λ → ∞ of the module itself was not run beyond 900 MeV, the limit was taken for
  the operator (Sec. 5.5).
- Monte Carlo test (Sec. 5.4): statistical accuracy 1e-4 (cE) to about 5e-3 (c3, c4) only; its error estimates are
  probably too small by a factor of about 1.5.
- `interp` = 1, 2: less accurate and not symmetric (Sec. 6).

## 8. Logs

Every log starts with its command line (run in `logs/`; `run_tests.sh long` contains the same commands) and the date.

| log | command | content |
|---|---|---|
| `test_radial.log` | `test_radial` | radial functions, Bessel functions |
| `test_me_nth14.log` | `test_me 14` | operator identities; matrix elements against Eq. (1) |
| `test_me_nth14_rmax30.log`, `test_me_nth20_rmax30.log` | `test_me 14 450 1 48 0 30 21`, `test_me 20 450 1 48 0 30 21` | the same with r ≤ 30 fm, R ≤ 21 fm; finer direct evaluation |
| `test_me_lam900.log` | `test_me 14 900 2 96 1` | Λ = 900 MeV; module against the unregularised force |
| `test_me_cutoff_series.log` | `test_me 10 450 1 48 2` | Eq. (1) for Λ = 450 … 115200 MeV against the unregularised force |
| `test_sym.log` | `test_sym` | symmetries |
| `test_limits.log` | `test_limits` | large cutoff, closed forms, Fujita-Miyazawa form |
| `test_pw.log` | `test_pw` | model wave function in partial waves, j cutoffs, accuracy settings, timing (12 threads) |
| `test_mc.log`, `test_mc_seed2026.log`, `test_mc_seed777.log` | `test_mc 480 1000000 12345` (2026, 777) | Monte Carlo integration, three samples |
| `test_mc_combined.log` | `combine_mc.py logs/test_mc.log logs/test_mc_seed2026.log logs/test_mc_seed777.log` | weighted mean of the three samples |
| `driver_model_3He.log` | `tnf_driver model_3He.bin` | driver on the model wave function written by `test_pw` |
| `driver_sms450_3He_with3NF.log`, `driver_sms450_3H_with3NF.log` | `tnf_driver ../../faddeev/output/tnf_smoke_sms450_3He_j5_full.wf` (3H) | wave functions calculated with the force |
| `driver_sms450_3He_NNonly.log`, `driver_sms450_3H_NNonly.log` | `tnf_driver ../../faddeev/output/sms450_3He_j5_full.wf` (3H) | wave functions without three-nucleon force |
| `driver_sms500_3He_NNonly.log`, `driver_sms500_3H_NNonly.log` | `tnf_driver ../../faddeev/output/sms500_3He_j5_full.wf lambda=500` (3H) | Λ = 500 MeV, wave functions without three-nucleon force |

Thread numbers: the logs were written with 4, 8 or 12 threads (first line of each log), while other runs were
going on; the timings quoted in Sec. 6 are from the run with 12 threads.

## Audit (2026-12-02)

Independent audit: `inductiveN/checks/audit_tnf/`, summary in `../VALIDATION.md` (Independent cross-checks). It supersedes three statements
above: (i) the normalisation (2π)⁻⁶ and the signs are derived and tested term by term against direct integration
without partial waves (1e-10 or better), they no longer rest on the reference values; (ii) the c1 term, the
constant C and the c_D, c_E regulators have a check independent of `tnf_literal.f90`; (iii) reference values at
Λ = 500 MeV exist (density index and Table I of arXiv:2206.13303). The numbers quoted above for 51 channels are
for l + λ ≤ 8; in the 62 channels of the production files: c1 −0.067307, c3 −0.336372, c4 −0.359750,
c_D −0.168193, c_E +0.483098 MeV (³He).
