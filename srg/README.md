# SRG evolution of the NN potential and the transformation back ("SRG-and-back")

**In this folder since 7 Dec 2026:** `srg_nn` (`src/srg_nn.f90`, `src/srg_flow.f90`), the evolution of the NN
potential that the ⁶Li chain runs (`../generateDens.py`); `src/srg_flow.f90` is also compiled into
`../directphi/a3_srg_t`. The programs `srg_deuteron`, `srg_back` and `wf_compare`, the triton test and the inputs
were removed and are in the history of the repository (`git log --diff-filter=D --name-only -- srg`). The sections below are the record of the method and of
its checks.

Method of Sun, Le, Meißner, Nogga, arXiv:2512.15454 (supplement, Sec. I): solve the nucleus with an SRG-evolved (soft)
interaction and recover the wave function of the bare interaction by applying the inverse transformation at the
two-nucleon level. Here the pair is kept in the momentum basis of `../SPEC.md` instead of the oscillator basis of
the paper; the oscillator functions of eq. (9) of the supplement are not needed.

State (2 Dec 2026): the two-nucleon part is complete and exact (deuteron); applied to the triton with the NN force
only. **Not done:** ⁴He. It needs (i) a four-body solver for the evolved interaction (the paper: Jacobi no-core shell
model, N_HO = 20) and (ii) the evolution at the three-nucleon level (induced three-nucleon force; the paper evolves
NN and 3N forces "on the 3N level"). Neither exists here.

## Programs (`make`; Fortran, LAPACK/BLAS)

| program | purpose |
|---|---|
| `srg_nn POT LAMBDA OUTPOT OUTU [NP1 NP2 PA PB PC] [TOL]` | evolves every block of a potential file (`../SPEC.md` Sec. 3) to λ (fm⁻¹); writes the evolved potential (same format; a trailer after the last block with a checksum of POT and λ) and the transformation U_λ; both files get their names when they are complete |
| removed: `srg_deuteron POT_BARE POT_EVOLVED UFILE [TABLE]` | deuteron: bare, evolved, and evolved wave function transformed back |
| removed: `srg_back WF_IN UFILE WF_OUT [NPO1 NPO2 POA POB POC [POT_BARE POT_EVOLVED]]` | applies U_λ†(12) to a three-nucleon wave function (`../SPEC.md` Sec. 4) whose p mesh is that of UFILE; optional interpolation to another p mesh; energy identity as check |
| removed: `wf_compare A.wf B.wf` | norms, overlap, pair and single-nucleon momentum distributions of two wave functions |
| removed: `run_3H_density_test.sh LAMBDA [JOUT [NOMEGA]]`, `cluster_1N.py` | triton test below (densities by `../construct/construct`, nothing saved) |

## Equations (`src/srg_flow.f90`)

dH_s/ds = [η_s, H_s], η_s = [T, H_s], H_s = T + V_s = U_s H_0 U_s†, dU_s/ds = η_s U_s; units ħ²/m_N = 1 (T = p²,
s = λ⁻⁴; m_N of `../SPEC.md`, the same for np, nn and pp blocks, as in the three-body solver). On the mesh, with the
orthonormal states |i⟩ = |p_i l_i⟩ p_i √w_i,

    dv_ij/ds = −(T_i − T_j)² v_ij + Σ_k (T_i + T_j − 2T_k) v_ik v_kj,      η_ij = (T_i − T_j) v_ij.

The linear term is integrated exactly (integrating-factor Runge–Kutta, fourth order, step doubling, tolerance 1e-12).
A bare pair state is χ_0 = U_λᵀ χ_λ. The Coulomb force is not evolved.

For a three-nucleon state, U_λ†(12) is diagonal in s, j, t and in the quantum numbers of nucleon 3; it couples
l = j ∓ 1 and, for t = 1, the total isospins T = 1/2 and 3/2 (the np transformation differs from the nn/pp one).

## Checks

`../nn/data/vnn_sms_n4lop_lam450.bin` (64 points to 34.9 fm⁻¹, 42 blocks), λ = 1.88, 2.24, 3.00 fm⁻¹; 12 to 18 s.

| check | result |
|---|---|
| U Uᵀ − 1, all blocks | ≤ 1.3e-14 |
| U H_0 Uᵀ − H_λ | ≤ 4.6e-12 fm⁻² (elements up to 1218 fm⁻²) |
| spectrum of every block before and after | ≤ 6.4e-12 fm⁻² (2.7e-10 MeV) |
| deuteron energy, bare and evolved | −2.22328756 MeV both |
| deuteron D-state probability: bare; evolved at 1.88, 2.24, 3.00; transformed back | 4.5886 %; 2.5508, 3.0656, 3.7978 %; 4.5886 % |
| deuteron wave function transformed back − bare | 8.6e-11, 5.2e-10, 7.0e-10 of 12.8 fm^{3/2} (without the transformation: 5.5e-2, 3.4e-2, 1.4e-2) |
| triton: ⟨Ψ′|T_12 + V_12^bare|Ψ′⟩ − ⟨Ψ_λ|T_12 + V_12^λ|Ψ_λ⟩ | −2.6e-12 MeV (1.88), −1.9e-12 MeV (3.00) |
| triton: 3⟨Ψ_λ|V_12^λ|Ψ_λ⟩ against the solver's ⟨V_NN⟩ | −36.434624 both (1.88) |
| norm of the triton wave function before and after U†(12) | equal to 12 digits |

Independent review (`inductiveN/checks/srg_review/`, `run_all.sh`; own Python code, no project modules): no error found.
Own integration of the flow (DOP853 on the matrix commutators, six blocks): potential to 5e-9 MeV fm³, U to 5e-13; a
second integrator, all 42 blocks and three λ: 8e-13 MeV fm³ and 9e-15. Phase shifts of ¹S0, ³P0, ¹P1 unchanged to
5e-7° (1.5e-3° if the evolved potential is interpolated to the on-shell momentum); scattering lengths −23.74087 fm
(np), −18.76104 fm (nn) before and after. Back-transformed triton wave function reproduced to 1.3e-15, the energy
identity to 2e-14 MeV; a transposed U or the np transformation used for the nn pair would show at 1e-2 and 6e-5.

Remarks:
- ³He: the Coulomb force is not evolved, so the term U V_C U† − V_C of the pp pair is missing from the evolved
  Hamiltonian (reviewer's estimate with a model pair: −1 to −7 keV). No evolved ³He run has been made.
- The np transformation differs from the nn one by up to 1.6e-3 (¹S0); the mixing of T = 1/2 and 3/2 is required.
- λ = 2.24 fm⁻¹ here; if the densities labelled `lambdaSRG2.236` correspond to s = 0.04 fm⁴, s differs by 0.7 %.

## Triton, NN force only (no three-nucleon force, no induced one)

Energies (MeV): bare −8.14225; evolved NN potential −8.59442 (λ = 1.88), −8.55993 (2.24), −8.39285 (3.00). The
difference is the induced three-nucleon force, which is left out here. (With the bare three-nucleon force added to
the evolved NN force: −8.3308, −8.3841, −8.4331; bare: −8.4827.)

Wave function Ψ′ = U†(12) Ψ_λ against the bare one (`logs/cmp_3H_nn_bare_vs_srg*_{noback,back}.log`), λ = 1.88:

- pair (1,2) momentum distribution, Ψ′/bare: 0.953 at p = 0.01 fm⁻¹, 1.033 at 0.66, 0.844 at 1.6, 1.06 to 1.09 between
  2.4 and 4.9 (without the transformation the distribution is 5.8 % of the bare one at 2.11 fm⁻¹ and 0.09 % at 2.62);
- the momentum distribution of nucleon 3 is not changed by U†(12): its tail stays that of the evolved state;
- Ψ′ is not antisymmetric; its overlap with the bare state is 0.9931 (0.9899 without the transformation).

**One-nucleon density.** U†(12) commutes with an operator of nucleon 3, so the correlations of the active nucleon
are restored only if it belongs to the transformed pair. At the two-nucleon cluster level

    ρ_1 ≈ ρ_1[Ψ_λ] + (A − 1) (ρ_1^(1)[U†(12) Ψ_λ] − ρ_1^(1)[Ψ_λ]),

with ρ_1^(1) the density with nucleon 1 active (the inductive generation of `../construct`, which has the pair (2,3)
as spectators). U†(12)Ψ_λ is not antisymmetric in the nucleons 2 and 3, so the spectator sum has to include the pair
states forbidden by the Pauli principle (`construct --allpairs`); they hold 0.40 % of the norm at λ = 1.88 fm⁻¹.
³H at 60 MeV, 180° (q = 0.608 fm⁻¹), deviation from the density of the bare state in units of its largest value
(K = 0; K = 1 agrees to two digits), 26 directions, pair partial waves j ≤ 5:

| λ (fm⁻¹) | evolved, no transformation | transformed pair, nucleon 1 active | cluster formula |
|---|---|---|---|
| 1.88 | 5.1e-2 (rms 1.7e-2) | 2.5e-2 | 1.12e-2 (rms 3.7e-3) |
| 2.24 | 4.1e-2 (rms 1.4e-2) | 2.1e-2 | 1.00e-2 (rms 3.4e-3) |
| 3.00 | 2.2e-2 (rms 7.5e-3) | 1.2e-2 | 5.9e-3 (rms 2.1e-3) |

Largest element (bare 0.285116): evolved 0.282961, cluster formula 0.288312 (λ = 1.88). Checks in the same runs: for
the evolved (antisymmetric) state the forbidden pair states change ρ_1 by 2e-6 to 2e-5, and ρ_1 with nucleon 1
active equals that with nucleon 3 active to 4e-5 to 1e-4. Without the forbidden pair states the cluster formula
gives 3.9e-3 to 4.9e-3; that agreement is accidental. The remaining 0.6 to 1.1 % is of three-nucleon cluster order:
the induced three-nucleon force missing in the Hamiltonian and the three-nucleon part of the transformation.

Not done: two-nucleon densities and reaction amplitudes from Ψ′; ³He; the three-nucleon force and the induced one.
