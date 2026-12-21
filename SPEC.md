# generate-dens: conventions and file formats

Goal: the ³He (and ³H) bound state for the Hamiltonian of the downloaded densities, so that the wave function, the
amplitudes Φ_1, Φ_2 and the densities ρ_1, ρ_2 can be rebuilt and compared with the downloaded files.

Hamiltonian (Λ = 450 MeV; Λ = 500 MeV as a second case):

- NN: chiral SMS N4LO+ (Reinert, Krebs, Epelbaum, EPJA 54, 86 (2018), arXiv:1711.08821), np, pp, nn;
- pp: point Coulomb force, cut off at r = 20 fm before the Fourier transformation;
- 3N: N2LO, Eq. (1) of arXiv:2012.12396, c1 = −1.23, c3 = −4.65, c4 = 3.28 GeV⁻¹,
  Λ = 450: c_D = 0.8918, c_E = −0.38595; Λ = 500: c_D = −1.2788, c_E = −0.38214; Λ_χ = 700 MeV, F_π = 92.4 MeV;
- nonrelativistic kinetic energy with the averaged mass m_N = 938.918 MeV; total isospin T = 1/2 and T = 3/2.

Literature: `docs/references.md`. The np-only Python port of the SMS potential (BUQEYE, MIT licence) is
kept unmodified in `nn/port/`.

## 1. Units and constants

Momenta in fm⁻¹, energies in MeV. ħc = 197.327 MeV fm, m_N = 938.918 MeV, ħ²/m_N = (ħc)²/m_N = 41.4710 MeV fm²,
α = 1/137.035999. A component may use more digits of ħc internally for a potential defined in GeV, but every file
exchanged between components is in the units stated here.

## 2. Basis (the same as in the test suite of inductiveN, `phi.f90`, `angmom.f90`)

Nucleons 1, 2 form the pair, nucleon 3 is the spectator. Jacobi momenta

    p = (k1 − k2)/2,      q = (2 k3 − k1 − k2)/3   (= k3 in the centre-of-mass frame).

Partial waves |p q α⟩ with α = {l s j t; λ I; J = 1/2; T}:

    pair:       |(l s) j m_j⟩ = Σ ⟨l m_l s m_s | j m_j⟩ Y_{l m_l}(p̂) |s m_s⟩,   |s m_s⟩ = Σ ⟨½ m_1 ½ m_2 | s m_s⟩ |m_1⟩|m_2⟩
    spectator:  |(λ ½) I m_I⟩ = Σ ⟨λ m_λ ½ m_3 | I m_I⟩ Y_{λ m_λ}(q̂) |m_3⟩
    total:      ⟨j m_j I m_I | J M⟩,      isospin: ⟨t m_t ½ m_t3 | T M_T⟩ with |t m_t⟩ = Σ ⟨½ m_t1 ½ m_t2 | t m_t⟩

Condon–Shortley phases, Clebsch–Gordan coefficients with the arguments in the order written, no factors i^l.
m_t = +1/2 is the proton. Pair states are antisymmetric: (−1)^(l+s+t) = −1. Parity: (−1)^(l+λ) = +1.
M_T = +1/2 for ³He, −1/2 for ³H. Wave-function components Ψ_α(p, q) are real. Normalisation

    Σ_α ∫ dp p² ∫ dq q² Ψ_α(p, q)² = 1      (all partial waves).

Radial meshes of the reference calculation (mapping `radial_mesh`, `faddeev/src/quadrature.f90`):
p: 44 + 12 points, (1, 5, 18) fm⁻¹; q: 52 + 12 points, (1, 5, 18) fm⁻¹; t-matrix mesh 44 + 20 points, (1, 7, 35) fm⁻¹.
The downloaded two-nucleon densities are given on the p mesh 44 + 12, (1, 5, 18).

## 3. NN potential file (written by `nn/`, read by `faddeev/`)

Strong interaction only (no Coulomb). Convention: for a pair channel the Schrödinger equation reads

    (ħ²/m_N) p² ψ_l(p) + Σ_l' ∫ dp' p'² V_{l l'}(p, p') ψ_l'(p') = E ψ_l(p),      V in MeV fm³,

in the basis of Sec. 2 (Y_lm(p̂), no i^l), so that V_{l l'}(p, p') = ⟨p (l s) j | V | p' (l' s) j⟩.

Binary stream, little endian:

    int32   npts
    float64 p(npts)                       mesh points in fm⁻¹ (the potential is tabulated on this mesh)
    int32   nblocks
    per block:
      int32   j, s, t, mt, ncoup, l1, l2   mt = −1 (nn), 0 (np), +1 (pp); ncoup = 1 or 2; l2 = −1 if ncoup = 1
      float64 V(ncoup*npts, ncoup*npts)    column-major; index (ic − 1)*npts + ip with ic = 1 for l1, 2 for l2;
                                           V(row, col) = ⟨p_row l_row | V | p_col l_col⟩

Blocks for all j ≤ 6; t = 0: mt = 0 only; t = 1: mt = −1, 0, +1.

An SRG-evolved potential (written by `srg/srg_nn`) has the same layout and, after the last block, a trailer:

    char    tag(8)                        'SRG-src1'
    int64   crc                           CRC-32 of the file of the bare potential
    char    tag(8)                        'SRG-lam1'
    float64 lambda                        flow parameter λ in fm⁻¹

A reader stops after nblocks blocks and does not need the trailer; a file without it is not evolved, or older than
the trailer (21 Dec 2026).

## 4. Wave-function file (written by `faddeev/`, read by `dens/`)

Binary stream, little endian:

    int32   twoMT, np, nq, nch
    float64 E, ekin, evnn, ev3n            MeV (expectation values; 0 if not computed)
    float64 p(np), wp(np), q(nq), wq(nq)   bare weights (no p², q²)
    int32   l(nch), s(nch), j(nch), t(nch), lam(nch), twoI(nch), twoT(nch)
    float64 Psi(np, nq, nch)               column-major, Ψ_α(p_ip, q_iq)

Two files per run: the Faddeev component ψ and the full wave function Ψ = (1 + P)ψ, the latter with all 62
channels with j ≤ 5 (l ≤ 6, λ ≤ 7, no limit on l + λ; solver input `lsumout = 99`), T = 1/2 and 3/2, on the meshes
p: 44 + 12 (1, 5, 18), q: 52 + 12 (1, 5, 18). The density index lists `lsummaxdens = 8`, but the downloaded
densities contain all 62 channels: with l + λ ≤ 8 (51 channels) the norm is 0.999270, with all 62 it is 0.999564;
the files have 0.999534 (see `VALIDATION.md`).

## 5. Three-nucleon force (`tnf/`, called by `faddeev/`)

V_123 = V^(1) + V^(2) + V^(3), where V^(3) is the part symmetric under the exchange of nucleons 1 and 2 (for the
two-pion exchange: nucleon 3 in the middle). Faddeev equation

    ψ = G0 t P ψ + (1 + G0 t) G0 V^(3) (1 + P) ψ,       Ψ = (1 + P) ψ,       ⟨V_3N⟩ = 3 ⟨Ψ|V^(3)|Ψ⟩.

Fortran 90 interface (module `tnf_mod`):

    subroutine tnf_init(lambda_MeV, c1, c3, c4, cD, cE, np, p, wp, nq, q, wq, &
                        nch_in, l_in, s_in, j_in, t_in, lam_in, twoI_in, twoT_in, &
                        nch_out, l_out, s_out, j_out, t_out, lam_out, twoI_out, twoT_out, twoMT [, options])
    subroutine tnf_apply(psi_in, psi_out)     ! psi_in(np, nq, nch_in) = Ψ;  psi_out(np, nq, nch_out) = V^(3) Ψ

(c_i in GeV⁻¹, c_D, c_E dimensionless, meshes and channel tables as in Sec. 4. `options`, of the type `tnf_options`
of the module, is optional: constants and numerical settings other than the defaults, `tnf/README.md` Sec. 6.)

## 6. Reference values (Λ = 450 MeV)

| Quantity | ³He | ³H | Source |
|---|---|---|---|
| E | −7.7396739 MeV | −8.4831 MeV | density index |
| ⟨H⟩ | −7.74066 (index; E − 0.99 keV, without the mass-difference term) | −8.489 (paper, with the perturbative mass-difference term; index: −8.48395) | index; arXiv:2206.13303 Table I |
| ⟨T⟩ | 34.72 | 35.46 | arXiv:2206.13303 Table I |
| ⟨V_NN⟩ | −42.0112 | −43.49 | index; Table I |
| ⟨V_3N⟩ | −0.452 | −0.460 | Table I |
| P_S, P_P, P_D | 92.66, 0.078, 7.26 % | 92.64, 0.079, 7.28 % | Table I |
| point radii r_p, r_n | 1.770, 1.602 fm | 1.580, 1.729 fm | Table I (index: r_p = 1.76999 for ³He) |
| norm in the density basis | 0.999534 | | index |

Deuteron, SMS N4LO+, Λ = 450 (arXiv:1711.08821, Tables VII, VIII): B_d = 2.2246 MeV (fitted, relativistic
relation of App. C of that paper), P_D = 4.59 %, A_S = 0.8847 fm^(−1/2), η = 0.0255, r_d = 1.966 fm, Q = 0.270 fm².
Λ = 500: P_D = 5.01 %, A_S = 0.8849, η = 0.0257, r_d = 1.967 fm, Q = 0.273 fm².

No NN-only ³H/³He energies are published for N4LO+.

## 7. Working rules

- Fortran 2018 (gfortran 13 with `-std=f2018`, OpenMP, LAPACK), one Makefile per folder; Python (numpy, scipy, sympy, h5py) for tables,
  fits and checks.
- Each part lives in its own folder (`nn/`, `faddeev/`, `tnf/`, `dens/`, ...) and is run from there; modules taken
  from another project are copied, except the two files `construct/` compiles from the checkout of DensityScattering.
- Every number quoted in a README comes from a run whose command and log are kept in the folder (git ignores the
  logs).
