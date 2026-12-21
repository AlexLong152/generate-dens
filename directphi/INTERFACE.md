# Three-nucleon density: files for the evaluation of three-nucleon operators

Two files per nucleus, written by `rho3_export`; reader with checks: `tools/read_rho3.py PREFIX`.

    <Ψ_A| Σ_triples O |Ψ_A> = binom(A,3) · Σ_{a' a MT_a} ρ(a', a; MT_a) · <a' J_a M_a MT_a| O(1,2,3) |a J_a M_a MT_a>

for an operator O that is a scalar under rotations (rank 0), at zero momentum transfer. The matrix element does
not depend on M_a. ρ is for one triple: Σ_a Σ_{MT_a} ρ(a, a; MT_a) = 1. Blocks exist only for J_a' = J_a, equal
parity, MT_a' = MT_a; T_a' ≠ T_a occurs for T ≠ 0 only.

Stream binary, little endian, `int32` and `float64`, matrices in Fortran order (first index runs fastest).

## `PREFIX_states.bin` — three-nucleon states, SRG transformation undone

    int32   31415, version (1 or 2), kind = 1 (oscillator coefficients), nchan
    float64 omega [MeV], hbar^2/m [MeV fm^2], b [fm] (b^2 = hbar^2/(m omega)), lambda [fm^-1] (0: no transformation)
    version 2 only:  float64 omega of the density [MeV], b of the density [fm]
    per channel:
      int32   twoJ, par (0: +, 1: -), twoT, nst, dj, nfull, isrg
      int32   n1(dj), l1(dj), s(dj), j1(dj), t(dj), n2(dj), l2(dj), twoI(dj)
      float64 occ(nst)
      float64 c(dj, nst)

State a of the channel: |a> = Σ_g c(g, a) |g>, g = |(n1 (l1 s) j1 t), (n2 (l2 1/2) I); J>, isospin (t 1/2) T,
(−1)^(l1+s+t) = −1. `j1`, `s`, `t` are the quantum numbers themselves, `twoI` = 2I. The states are antisymmetric and
orthonormal (2.5e-12 in version 1; in version 2 as far as the source space holds them, `rho3_export` prints the
deviation). `nfull`: the jj states have 2 n1 + l1 + 2 n2 + l2 ≤ nfull. `isrg` = 1: the state of the evolved
Hamiltonian has been transformed back with the three-nucleon U (|a, bare> = Σ U(a, ã)|ã>); 0: channel without a
transformation file (J_a ≥ 11/2), written as it is. `occ`: weight of a natural state summed over MT_a (mode `nat`), or
−1 (mode `full`).

`omega` and `b` are those of the jj states. In version 1 they are also those of the density (`PREFIX_rho3q.bin`).
Version 2 is written when the SRG files were converted from another oscillator energy (`a3_freqconv`): the bare
states are then expanded in the jj states of that energy, the channels without a file by the dilation of their jj
states up to `nfull`, and the header gives the omega and b of the density as well; the density at q keeps the
`scale` of its own b.

Basis functions (conventions of `../hobasis/src/ho_lib.f90`, `a3basis.f90`):

    φ_nlm(k) = β^(3/2) R_nl(k β) Y_lm(k̂),   R_nl(x) = sqrt(2 n!/Γ(n+l+3/2)) x^l exp(−x²/2) L_n^(l+1/2)(x²)

in momentum space, positive at small x, no factors i^l; coordinate-space partner i^l (−1)^n β^(−3/2) R_nl(r/β) Y_lm(r̂).
Pair: p = (k1 − k2)/2 with β = b√2. Third nucleon: q = k3 in the c.m. frame of the three, = (2 k3 − k1 − k2)/3,
with β = b√(3/2). Coupling order as written: (l1 s) j1, (l2 1/2) I, (j1 I) J; spins (1/2 1/2) s of nucleons 1, 2.

## `PREFIX_rho3.bin` — density

    int32   27182, version = 1, A, 3, twoJ, par, twoT, twoMT (nucleus), ntot, nchan, nblk
    float64 omega [MeV], E [MeV], binom(A,3)
    per channel (same order as in the states file):  int32 twoJ, par, twoT, nst
    per block:  int32 cb, ck (channels of a', a; 1-based), twoMT_a;  float64 rho(nst_cb, nst_ck)

Mode `nat` (default; possible for T = 0 and for A = 3): the states are the eigenvectors of the density of each
channel, ρ is diagonal, only the diagonal elements are needed. For T = 0 the blocks of all MT_a of a channel are
equal, ρ(a', a; MT_a) = ρ(a', a)/(2 T_a + 1), so an isovector operator gives zero.

## `PREFIX_rho3q.bin` — density at momentum transfer q, operators of any rank

Written by `rho3_export … nat EPS - RHOQ` from `OUT_rhoq_n3.bin` of `phi3_dens` (`qmom = .true.`), between the
states of `PREFIX_states.bin` **of the same export** (the signs of the states are not fixed between exports).
q is the momentum given to the three nucleons; their centre of mass relative to that of the nucleus is shifted,
exp(i q·(R₃ − R)). Reduced densities, conventions of the two-body files of `../hobasis` (`src/rdens.f90`:
pair → three-nucleon state a, spectator pair → spectator cluster with isospin T_s):

    ρ^{M'M}(a' M_a' MT_a, a M_a MT_a; q) = Σ_{K L k} (−1)^(J_a−M_a) <J_a' M_a' J_a −M_a|K κ> 4π (−1)^L
          Σ_μ conj(Y_Lμ(q̂)) <K κ L μ|k ν> (−1)^(J−M') (J k J; −M' ν M)
          Σ_{T_s} <T_s MT−MT_a T_a' MT_a|T MT> <T_s MT−MT_a T_a MT_a|T MT> R^{KLk}_{T_s}(a', a; q)

K: rank in the three-nucleon states, L: multipole of the shift, k: total rank (k ≤ 2J). The q dependence is exact
and finite:

    R^{KLk}_{T_s}(a', a; q) = exp(−Y) s^L Σ_{p=0}^{np−1} Y^p C_p(a', a),   s = q · scale,  Y = s²/4,
    scale = b √((A−3)/(3A))

    int32   27184, version = 1, A, 3, twoJ, par, twoT, twoMT, ntot, nchan, nblk
    float64 omega [MeV], b [fm], scale [fm], E [MeV]
    per channel (as in the states file):  int32 twoJ, par, twoT, nst
    per block:  int32 cb, ck, K, L, k, twoT_s, np;  float64 C(nst_cb, nst_ck, np)

Properties (checked by `tools/check_rho3q.py PREFIX`):
- q = 0: Σ_{T_s} R^{000}_{T_s}(a, a) = (Ĵ/(Ĵ_a √4π)) · occ(a), and all other elements vanish. Form factor of the triple:
  <exp(i q·(R₃ − R))> = √4π Σ_a (Ĵ_a/Ĵ) Σ_{T_s} R^{000}_{T_s}(a, a; q).
- R^{KLk}(a, a') = (−1)^(J_a − J_a' + K + k) R^{KLk}(a', a)ᵀ, so half of the blocks determine the rest.
- ρ(q) = Σ_β Φ₃[β′] <β′|exp(i q·R)|β> Φ₃[β]: at every q it lies in the space of the natural states of q = 0. The
  part outside, which the export prints, is 4e-13 for ⁶Li N_max = 6. So no other three-nucleon states are needed.
- For T = 0 only isoscalar three-nucleon operators contribute to an elastic matrix element.

Evaluation: <Ψ M′| Σ_triples exp(i q·(R₃ − R)) O |Ψ M> = binom(A,3) Σ ρ^{M'M}(a′ M_a′ MT_a, a M_a MT_a)
<a′ M_a′ MT_a| O(q) |a M_a MT_a> over a, a′ and the projections (primed = bra side); equivalently,
contract R^{KLk} with the reduced matrix elements of O(q) of rank K between the states. The cost scales with
the number of states (432 or 932) if O(q) is applied to each state once, not with the number of pairs.

## Density at one kinematic point (`tools/rho3q_at.py`)

`rho3q_at.py PREFIX Q ENERGY ANGLE OUT`: R^{KLk}_{T_s}(a′, a; q) evaluated at q, layout as `_rho3q.bin` with magic
27185, header `float64 omega, b, q, energy, angle, E`, blocks `int32 cb, ck, K, L, k, twoT_s; float64 R(nst_cb, nst_ck)`.
Use with the states file of the same prefix. At 60 MeV, 125° (q = 0.5394158690544838 fm⁻¹, as in the downloaded ⁶Li
two-body file), made with the earlier code: `threebody-6Li.060MeV-125deg.Nmax08omegaH24-{nat,evo}.rho3.bin` with
`threebody-6Li.Nmax08omegaH24-{nat,evo}.states.bin` (also Nmax06); `nat`: SRG transformation undone, `evo`: states of
the evolved Hamiltonian (like the two-body files there and the downloaded ones). Check: <exp(i q·(R₃ − R))> =
0.9611391420 (N_max 8).

## Files (SMS N⁴LO⁺ 450 + N²LO three-nucleon force, SRG λ = 1.88 fm⁻¹ at the three-nucleon level; ħω = 32 MeV where none is given)

`run_rho2.sh` calls `rho3_export`; run through `../generateDens.py density 6Li --angles …` it leaves the pair in
the work folder, `6Li-output/work/<parameters>/li6_nat_{states,rho3q}.bin`. The files of the table were made
before 7 Dec 2026; those under `inductiveN/output` came from the code of the inductive route, which is no longer
in the repository, and are not written by the present programs.

| prefix | nucleus | states |
|---|---|---|
| `inductiveN/output/li6_Nmax6_nat` | ⁶Li, J = 1⁺, T = 0, N ≤ 8 (N_max = 6), E = −25.4814 MeV | 432 natural states in 23 channels, 29 MB |
| `inductiveN/output/li6_om24_Nmax6q_nat` | ⁶Li, ħω = 24 MeV, N ≤ 8 (N_max = 6), E = −27.1563 MeV | 432 states; `_rho3q.bin` 71 MB (4781 blocks, ≤ 9 moments) |
| `inductiveN/output/li6_om24_Nmax6q_evo` | as `…Nmax6q_nat`, SRG transformation not undone (states of the evolved Hamiltonian; for tests against the one-nucleon density) | 432 states, 71 MB |
| `inductiveN/output/li6_om24_Nmax8q_nat` | ⁶Li, ħω = 24 MeV, N ≤ 10 (N_max = 8), E = −28.2550 MeV | 932 states; `_rho3q.bin` 481 MB (8651 blocks, ≤ 11 moments) |
| `inductiveN/output/li6_om24_Nmax8q_evo` | as `…Nmax8q_nat`, SRG transformation not undone | 932 states, 481 MB |
| `output/compare/new_N12_nat` | ⁶Li, ħω = 24 MeV, N ≤ 12 (N_max = 10), E = −28.8506 MeV, from `phi3_solve` | 1834 states; `_rho3q.bin` 2.5 GB (13 267 blocks) |
| `output/compare/new_N14_nat` | ⁶Li, ħω = 24 MeV, N ≤ 14 (N_max = 12), E = −29.1988 MeV, from `phi3_solve` | 3293 states; `_rho3q.bin` 10.5 GB |
| `inductiveN/output/he3_N20_nat` | three nucleons, J = 1/2⁺, T = 1/2, MT = +1/2, N ≤ 20, E = −8.4176 MeV (charge-averaged NN force, no Coulomb force) | 1 state, ρ = 1 |

Checks of the files with `tools/read_rho3.py`: trace 1; kinetic energy from the files with the transformation
switched off (`rho3_export … none none …`) equal to that of the wave function (³He 27.518828, ⁶Li 103.518025 MeV);
with the transformation undone: 35.9232 and 119.3237 MeV.
