# exchange: the exchange operator X between the two triples of Φ₃ (⁶Li)

4 Dec 2026. A Fortran module that applies

    X = Σ_{i ∈ a, j ∈ s} P_ij = 9 Π_V P₃₄ Π_V

to an array Φ₃(a | s, n_r l_r) of ⁶Li (J = 1⁺, T = 0) without forming X, built from the tables of fractional
parentage of two and three nucleons only, and its tests. The idea it serves is in `../IDEA.md`.

## Files

- `src/xexch.f90`: the operator (`x_init`, `x_apply`) and helpers for the space V (`x_phi_alloc`, `x_phi_find`:
  copies of the private `phi_alloc`, `phi_find` of `../src/sstep.f90`; `x_flat`, `x_unflat`).
- `src/x_test.f90`: test driver (modes below).
- `checks/geometry.py`: the exchange r₃ ↔ r₄ as a map of the mass-scaled Jacobi vectors, computed from particle
  positions, by the route of `IDEA.md` and by the route of the code.
- `Makefile`: compiles the unchanged modules of `../../faddeev/src`, `../../he4/src`, `../src` from their
  place (as `../Makefile`) and the two files here.
- `output/cfp`: the three-nucleon blocks (copy of `../output/cfp` as it was on 4 Dec 2026; blocks missing there for T = 3/2, N = 11,
  12 were computed into this copy). `output/tower`: level-4 tables for the cross-check only. `output/logs`: the
  logs quoted below.

## The space V

The basis of `phiset` in `sstep.f90` for n = 3, A = 6:

    | [s, (l_r J_a) G] J,  [T_s T_a] T >,

a, s antisymmetric states of three nucleons (level 3 of the tower = states of `../../he4/src/a3basis`), (n_r l_r) the
oscillator state of the momentum of a in the c.m. frame, π_r = P_a b √(A/(n(A−n))). All N = N_a + N_s + 2n_r + l_r
≤ NTOT with parity +. dim V = 55 690 at N ≤ 8, as the stored Φ₃.

## Derivation as implemented

### Coordinates

Label the nucleons of a as 1, 2, 3 and those of s as 5, 6, 4. The tables write a level-3 state as
[pair × third nucleon] with the momentum of the third nucleon relative to the pair, so

- a = [γ (pair 1 2) × nucleon 3], u = r₃ − R₁₂;
- s = [s′ (pair 5 6) × nucleon 4], v = r₄ − R₅₆ (s is antisymmetric, the cyclic relabelling has sign +);
- w = R₁₂₃ − R₄₅₆ (conjugate to the momentum P_a of the basis).

The exchanged nucleons are the third nucleon of a and the third nucleon of s, a genuine active–spectator
transposition; on V all nine are equal, so X = 9 Π_V P₃₄ Π_V.

In mass-scaled coordinates (ũ = √(2/3) u, ṽ = √(2/3) v, w̃ = √(3/2) w) the exchange is the reflection
M = 1 − 2 n nᵀ, n = (1, −1, 1)/√3 (the direction of r₃ − r₄):

    M = [[1/3, 2/3, −2/3], [2/3, 1/3, 2/3], [−2/3, 2/3, 1/3]].

`IDEA.md` writes M as u + v fixed and (u − v, w) reflected by [[−1/3, −2√2/3], [−2√2/3, 1/3]]; this is correct
(`checks/geometry.py`: equal to the map from particle positions to 7e-16). The code uses a different factorisation
of the same M, chosen because each factor already exists in tested code:

- t = r₄ − R₁₂₃, z = R₁₂₃₄ − R₅₆. Mass-scaled (t̃ = √(3/4) t, z̃ = √(4/3) z): t̃ = (ṽ − w̃)/√2, z̃ = (ṽ + w̃)/√2,
  a rotation of (ṽ, w̃) by β = 45°. This is the rotation of the successor step of `sstep.f90` for n = 3, A = 6
  (cos β = √(n(A−n−1)/((n+1)(A−n))) = 1/√2).
- In (u, t), the exchange r₃ ↔ r₄ is the reflection [[1/3, 2√2/3], [2√2/3, −1/3]]: rotation with cos θ = 1/3
  followed by the reflection of the second momentum. This is P_{n−1,n} of level n = 4 of `jtower.f90`
  (cos θ_n = 1/(n−1)); z is unchanged.
- M = R_βᵀ · F_θ(u, t) · R_β (`checks/geometry.py`: 6e-16).

So the spatial part is three two-oscillator transformations, as in `IDEA.md`, but between (v, w), (u, t), (t, z)
instead of (u, v), (u − v, w), (s, x).

### Operator

    X = 9 Sᵀ P S

1. **S: V → W** (`frame_task`, `adjoint = .false.`; the coefficients are those of `step_frames` in `sstep.f90`,
   copied line by line; parallel over the frames (s′ channel, N_s′)). Per sector:
   - s expanded with its table: |[s′ (J_s′ T_s′), (n_v l_v ½) j₄] J_s, (T_s′ ½) T_s⟩;
   - [(J_s′ j₄) J_s, G] J → [J_s′, (j₄ G) G′] J: (−1)^((J_s′+j₄+G+J)) Ĵ_s Ĝ′ {J_s′ j₄ J_s; G J G′};
   - [(l_v ½) j₄, (l_w J_a) G] G′ → [(l_v l_w) Λ, (½ J_a) Σ] G′: ĵ₄ Ĝ Λ̂ Σ̂ {l_v ½ j₄; l_w J_a G; Λ Σ G′};
   - the oscillator pair (π_v, π_w) → (π_t, π_z) with exp(−βG) in the block (e, Λ) of `ho_lib`/`rot_make`;
   - [(l_t l_z) Λ, (½ J_a) Σ] G′ → [l_z, (J_a (l_t ½) j_t) J₄] G′ (two 6j, phase of `step_frames`);
   - isospin [(T_s′ ½) T_s, T_a] T → [T_s′, (T_a ½) T₄] T (6j).

   W has the basis |[s′, (l_z, [a, (n_t l_t ½) j_t] J₄) G′] J, [T_s′, (T_a ½) T₄] T⟩: the cluster [a × nucleon 4] is
   left in the "rows" of a level-4 block (J₄, parity, T₄, N₄) of `jtower`, not projected on antisymmetric states of
   four nucleons. S is the successor step 𝒮 without its last factor B₄ᵀ; it is an isometry, SᵀS = 1 on V. dim W ≈
   3 dim V.
2. **P = Π_a P₃₄ Π_a on W** (`block_p`, `apply_p`, `make_pieces`: copies of `jtower.f90`, where they build the
   level-4 antisymmetriser (1 − 3 P₃₄)/4). Per level-4 block, with the s′, z, G′ labels as spectator columns:
   - a expanded with its table into [[γ, (n_u l_u ½) j₃] J_a, (n_t l_t ½) j_t] J₄;
   - [(J_γ j₃) J_a, j_t] J₄ → [J_γ, (j₃ j_t) J₃₄] J₄ (6j), then (l_u ½) j₃, (l_t ½) j_t → (l_u l_t) Λ, (½ ½) S₃₄ (9j);
   - exp(θ₄G) on (π_u, π_t) in the block (e, Λ), rows times (−1)^(l_t′) (reflection of the second momentum);
   - spin exchange (−1)^(S₃₄+1), isospin [(T_γ ½) T_a, ½] T₄ → [T_γ, (½ ½) T₃₄] T₄ with (−1)^(T₃₄+1); together
     (−1)^(S₃₄+T₃₄) as in `IDEA.md`;
   - back with the transposed coefficients and the table of a (projection on antisymmetric a).

   P₃₄ conserves the pair γ, J₄, T₄ and N₄ and the oscillator quanta of (u, t), so it acts within one level-4 block
   and the cut N ≤ NTOT is exact. The coefficients R (one symmetric matrix per block and pair channel/quanta of γ,
   the "pieces") are computed once in `x_init` and kept (`x_keep_pieces = .false.`: recomputed in every application).
3. **Sᵀ** (`frame_task`, `adjoint = .true.`): the transposed coefficients and the table of s (projection on
   antisymmetric s); parallel over the a-blocks (channel, N_a), which write disjoint sectors.

The input is in V, so the expansions in S and P act on antisymmetric triples; the projection on antisymmetric a
at the end of P commutes with the rotation (t, z) → (v, w) of Sᵀ (which involves R₁₂₃ only, not the inner
coordinates of a), and Sᵀ ends with the projection on antisymmetric s. Hence 9 Sᵀ P S = 9 Π_s Π_a P₃₄ Π_a Π_s =
9 Π_V P₃₄ Π_V. The sign conventions are those of the existing step and tower, which the tests below
confirm.

## How to run

    make
    export OMP_NUM_THREADS=12
    ./x_test 2 cross                  # dense X, spectrum, X against 3 - 12 S^T S (phi_step, level-4 tables)
    ./x_test 4 cross
    ./x_test 6 dense                  # dense X only (5 min)
    ./x_test 12 time 2                # one application: time, memory, symmetry, minimal polynomial
    ./x_test 12 time 1 0              # the same with the pieces of P_34 recomputed in every application
    ./x_test 8 phi ../../inductiveN/output/li6_om24_Nmax6q_phi.bin      # stored Phi_3: X Phi = -9 Phi
    python3 checks/geometry.py

## Results

Logs in `output/logs` (`output/run_all.sh` runs everything, 12 threads). Basis: ⁶Li J = 1⁺, T = 0, ħω does not
enter X.

### Correctness

| N ≤ | dim V | max \|X − Xᵀ\| | multiplicities of −9, −3, 1, 3 (other: 0) | max \|e − nearest\| | max \|X − (3 − 12 𝒮ᵀ𝒮)\| |
|---|---|---|---|---|---|
| 2 | 64 | 4.4e-16 | 3, 12, 34, 15 | 4.8e-14 | 1.5e-14 (dim Φ₄ 49) |
| 4 | 1 071 | 5.6e-16 | 48, 243, 510, 270 | 5.5e-14 | 2.3e-14 (dim Φ₄ 801) |
| 6 | 9 356 | 6.7e-16 | 435, 2231, 4317, 2373 | 5.9e-14 | not built |

- The multiplicity of −9 equals the number of antisymmetric ⁶Li states (3, 48, 435 for N ≤ 2, 4, 6:
  `../../inductiveN/logs/li6_om24_Nmax6q.log`). Tr X = 16, 159, 828, an integer as it must be.
- 𝒮 = `phi_step` of `sstep.f90` (unchanged, with level-4 tables computed into `output/tower`), built densely from
  unit vectors. The agreement to 2e-14 confirms Q = 𝒮ᵀ𝒮 = (3 − X)/12 of `IDEA.md`. Not fully independent: P₃₄ here
  uses a copy of the coefficients with which `jtower` builds the level-4 tables; the spectrum and the stored Φ₃ do
  not depend on that.
- Larger N, random vectors v, u (`time` mode): ⟨u|Xv⟩ − ⟨Xu|v⟩ ≤ 2e-16; |(X+9)(X+3)(X−1)(X−3) v| = 3.5–4.5e-12
  against |(X+3)(X−1)(X−3) v| ≈ 155, at N ≤ 6, 8, 10, 12. So the spectrum is {−9, −3, 1, 3} up to N ≤ 12; the
  vector a = (X+3)(X−1)(X−3) v, normalised, satisfies |X a + 9 a| = 2.5e-14.
- Stored Φ₃ of the existing chain: `li6_om24_Nmax6q_phi.bin` (N ≤ 8): ⟨Φ|X|Φ⟩ = −9.000000000000,
  |XΦ + 9Φ| = 3.4e-14; `li6_om24_Nmax8q_phi.bin` (N ≤ 10): −9.000000000000, 3.5e-14. The sectors of the files map
  one to one on V (same level-3 states, same channel numbering).
- `checks/geometry.py`: both factorisations of the exchange equal the map from particle positions to 7e-16.

### Cost of one application (12 threads, this computer)

| N ≤ | dim V | dim W | time, pieces kept (S, P, Sᵀ) | memory (peak RSS); pieces of P₃₄ | time, pieces recomputed; peak RSS | set-up (pieces) |
|---|---|---|---|---|---|---|
| 6 | 9 356 | 28 600 | 0.024 s (0.012, 0.003, 0.009) | 30 MB; 15 MB | – | 0.06 s |
| 8 | 55 690 | 169 000 | 0.057 s (0.030, 0.003, 0.023) | 149 MB; 118 MB | 0.42 s; 64 MB | 0.24 s |
| 10 | 256 127 | 775 000 | 0.49 s (0.25, 0.02, 0.22) | 0.77 GB; 0.68 GB | 1.34 s; 0.20 GB | 2.1 s |
| 12 | 976 337 | 2 950 000 | 2.0 s (1.06, 0.05, 0.92) | 3.3 GB; 3.1 GB | 4.5 s; 0.63 GB | 10 s |

Tables needed: levels 2 and 3 only, N ≤ NTOT. In memory (jj expansion B of level 3, all channels T = 1/2, 3/2):
0.22, 1.07, 4.0, 12.3 MB for N ≤ 6, 8, 10, 12; on disk (LS blocks of `a3basis`): 0.02, 0.11, 0.37, 1.1 MB. The
level-3 tables are not the cost; the cost is in the coefficients.

- dim V grows by 6.0, 4.6, 3.8 per two quanta; the time from N ≤ 10 to 12 by 4.1, close to dim V (the small
  cases are dominated by overhead; an earlier run gave 0.14 s at N ≤ 8). Time and memory are linear in dim V apart
  from the pieces of P₃₄.
- In S and Sᵀ, 94 % of the thread time is the coefficient lists (6j, 9j, oscillator brackets) recomputed in every
  application, as `phi_step` does: at N ≤ 12, 12.0 thread-s against 0.8 thread-s in the matrix products. Keeping
  these coefficients would take 21, 127, 589 MB at N ≤ 8, 10, 12 (counted) and bring S + Sᵀ to about 0.07 s wall at
  N ≤ 12, i.e. about 0.15 s per application (estimate, not implemented).
- The pieces of P₃₄ grow faster than dim V (×8.0, ×5.8, ×4.6 per two quanta). Kept, P costs 0.05 s at N ≤ 12;
  recomputed, 2.7 s and no memory. Their size, not the tables, is the memory bound for N ≤ 14 (extrapolated about 12 GB
  if kept).
- For comparison (`../../inductiveN/README.md`): at N ≤ 10 the inductive route needs tables of 21 GB (31 GB peak) and a
  six-nucleon Hamiltonian of 54 GB.

## Not done

- No eigenvalue solver here: no h₃, no Lanczos with 𝒜 = −(X+3)(X−1)(X−3)/720 (that is the parallel work in the
  parent folder). `x_apply` is ready for it: `x_init` once, then `x_apply(xo, tw, pin, pout)` on `phiset` vectors.
- Coefficients of S, Sᵀ are not cached (see cost); the pieces of P₃₄ are either all kept or all recomputed.
- Dense tests at N ≤ 6 only; the cross-check against 𝒮ᵀ𝒮 at N ≤ 4 only. For N ≤ 8 … 12 only the random-vector
  tests (symmetry, minimal polynomial) and the two stored Φ₃; the multiplicity of −9 is not counted there.
- Only ⁶Li (A = 6, n = 3, J = 1⁺, T = 0). Other J, T, parity need only other arguments of `x_init`; other A or
  splits (n | A − n) need the frame rotation β and the level of P to be general (the copied code is general, the
  driver fixes n = 3, A = 6).
- N ≤ 14 not run.
- Nothing in `IDEA.md` turned out wrong: the reflection matrix, the spin–isospin factor (−1)^(S₃₄+T₃₄), the
  spectrum {−9, −3, 1, 3}, the multiplicity of −9 and X = 3 − 12 𝒮ᵀ𝒮 all hold. The estimate "dim V about 20 times
  the number of states" holds (21.0 at N ≤ 8, 20.7 at N ≤ 10). The code uses a different but equivalent sequence of
  two-oscillator transformations (see Coordinates).
