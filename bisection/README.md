# bisection: antisymmetric states from two halves (prototype)

19 Dec 2026. A test of one idea, in Python, for small model spaces. Nothing here is used by `../generateDens.py`.

## The idea

`../directphi` solves for the amplitude Φ₃ and needs tables of antisymmetric states of up to max(4, A − 3)
nucleons, built one nucleon at a time. The table of the spectators is what limits A.

Here the nucleus is cut in halves, and each half in halves again:

    16 = 8 | 8,    8 = 4 | 4,    4 = 2 | 2,    2 = 1 | 1 .

- The antisymmetric states of 2m nucleons are the states of [antisymmetric m] × [antisymmetric m] × [relative
  motion] that are also antisymmetric across the bar. They are selected by a projector that needs the states of m
  nucleons only.
- The amplitude with half of the nucleons active, Φ_(A/2), is the lowest eigenvector of C(A, A/2) P (h ⊗ 1) P, as
  Φ₃ in `../directphi`, with the cluster Hamiltonian h of A/2 nucleons.
- The amplitudes with A/4, …, 2, 1 active nucleons follow by moving half of the active cluster to the spectators:
  8|8 → 4|12 → 2|14 → 1|15 for 16 nucleons. The spectators stay a product of clusters and are never
  antisymmetrised.

Result in short: the algebra holds in the Jacobi oscillator basis, and ⁸Be from (4|4) works with nothing but
states of pairs and of four nucleons (checks below). The gain is the split into two halves. Repeating the
bisection further down does not make the antisymmetrisation cheaper than one nucleon at a time, and ¹⁶O is out
of reach of any Jacobi route (section "Sizes").

## Algebra

V: the arrays Φ(a | b, n l) antisymmetric in each half of m nucleons. It carries the representations
[2^k 1^(2m−2k)] of S_2m, k = 0 … m, each once ((S_2m, S_m × S_m) is a Gelfand pair); k = 0 is the antisymmetric
one. Every operator "exchange j nucleons of one half with j of the other, then project on V again",
D_j = Π σ_j Π, is therefore a number on each k:

    ω(m, j, k) = (−1)^j Σ_i (−1)^i C(k, i) C(2m + 1 − k, i) C(j, i) / C(m, i)²

(spherical function of the Johnson scheme J(2m, m) times the sign of σ_j; `omega` of `levels.py`). j = 1 is the
operator X / m² of `../directphi/IDEA.md`. In a tree of halves the natural exchange is that of two quarters,
j = m/2:

| halves of | exchange of | eigenvalues for k = 0 … m |
|---|---|---|
| 1 | 1 nucleon | −1, 1 |
| 2 | 1 nucleon | −1, 0, 1/2 |
| 4 | 2 nucleons | 1, 0, −1/6, 0, 1/6 |
| 8 | 4 nucleons | 1, 0, −1/14, 0, 9/490, 0, −1/98, 0, 1/70 |

- k = 0 is separated at every level, so the projector is a polynomial in D alone: P = ∏ (D − r)/(ω₀ − r) over the
  other eigenvalues r. For halves of 4, P = (36/35) D (D² − 1/36).
- All other eigenvalues are small (≤ 1/6, ≤ 1/14): D is almost the projector already.
- The exchange W of the two halves as a whole is (−1)^(m+k). It cannot project by itself, but (1 + (−1)^m W)/2
  removes every odd k for the price of a phase, and the polynomial then needs the even k ≥ 2 only: degree 2 instead
  of 3 for halves of 4, 4 instead of 5 for halves of 8 (`project`, default). The same holds for the operator Q of
  `../directphi`: for ⁶Li, P = (1 − W)/2 · (6Q − 1)/5 would need one Q where `phi3_solve` uses three. Not tried
  there.

Hamiltonian with pair forces, H = Σ_pairs h₂, h₂ = ħω x²/A + V (x: dimensionless relative momentum of the pair;
the first term summed over the pairs is the internal kinetic energy). G_m = Σ over the pairs inside a cluster of
m, in its antisymmetric states:

    G_2 = h₂,     G_2m = C(2m, 2)/C(m, 2) · Bᵀ (G_m ⊗ 1) B     (factors 6, 14/3, 30/7 for 4, 8, 16),

with B the table of the 2m states in the product of the halves. For the nucleus the last step is
H = C(A, 2)/C(A/2, 2) · P (G_(A/2) ⊗ 1) P, which needs no table of the nucleus. The weight 1/A of the kinetic energy
is that of the nucleus at every level. Three-nucleon forces need a cluster that holds a triple, so 2 → 4 cannot
carry them: the four-nucleon level would have to be written in [three nucleons] × [nucleon] as well
(G_4 = 4 Bᵀ (h₃ ⊗ 1) B with the level-4 table of `../directphi`). Not done here.

## Trees

`jtree.py`. A product of two clusters x, y is | (x y): [(J_x J_y) S, l] J, (T_x T_y) T, n ⟩, with (n l) the oscillator
state of the momentum of x in the c.m. frame of x + y, dimensionless π_xy = p b √((m_x + m_y)/(m_x m_y)), in the
functions of `../hobasis/src/ho_lib.f90`. A vector is a set of sectors on a tree of such products. Three operations
change the tree and not the state:

- **reassoc**, ((x y) z) ↔ (x (y z)): π_yz = −cos β π_xy + sin β π_(xy)z, π_x(yz) = sin β π_xy + cos β π_(xy)z,
  cos β = √(m_x m_z / ((m_x + m_y)(m_y + m_z))). One rotation of two oscillators (generator of `ho_lib`, after the
  reflection of π_xy) between recouplings to total spin and total orbital angular momentum (6j symbols).
- **flip**, (x y) → (y x): the phase (−1)^(J_x + J_y − S + l + T_x + T_y − T).
- **expand / contract**: an antisymmetric cluster ↔ the product of its halves, with its table B.

An exchange of nucleons is a relabelling of the leaves followed by these. The exchange of the two middle quarters
of ((q1 q2)(q3 q4)) is ((1 3)(2 4)) → (1 (3 (2 4))) → (1 ((3 2) 4)) → (1 ((2 3) 4)) → (1 (2 (3 4))) → ((1 2)(3 4)):
four rotations and one phase, the same routine at every level and for any cluster sizes. It does not touch the
internal states of the quarters.

The chain down is one expand and one reassoc per step, (a | s) → ((a1 a2) | s) → (a1 | (a2 s)). It is an isometry;
no projector and no table of the spectators is needed.

## What is in this folder

| file | content |
|---|---|
| `jtree.py` | 6j symbols and recoupling, rotation of two oscillators, clusters, trees, the operations above |
| `levels.py` | eigenvalues ω, the exchange D, the projector, antisymmetric states of 2m nucleons (`antisym`), operators passed up the tree (`lift`), the chain down, ⟨T⟩ and form factor of the active cluster, Lanczos iteration in V (`solve_direct`) |
| `nucleus.py` | a nucleus of 4 or 8 nucleons from start to end |
| `run_checks.py` | the checks of the next section |
| `count_states.py` | exact number of antisymmetric states per (N, J, T), from Slater determinants; it was `tools/count_states.py` of `../directphi` until 7 Dec 2026 |
| `src/pairdump.f90`, `Makefile` | the pair force of the other folders (`pairme` of `../hobasis`) as a text file |

`antisym` has two methods. `eig` builds D on all product states of a block (J, T, N) and takes all its eigenvalues;
it needs nothing else. `proj` (default) applies the projector to as many random vectors as the block has states,
plus two; the number of states comes from `count_states.py`, and the rank found must equal it.

    python3 run_checks.py [--full]
    python3 nucleus.py --A 8 --N 4 --force oscillator:1:0.1 --direct
    make
    ./pairdump ../hobasis/output/vnn_sms450_fine_4He_srg1.88.bin 24.0 10 0.3333333333333333 output/pair_sms450_srg1.88_om24_nq10.dat
    python3 nucleus.py --A 8 --N 6 --force output/pair_sms450_srg1.88_om24_nq10.dat --hw 24

N counts all quanta: N_max = N − 4 for eight nucleons.

The first line of a file of `pairdump` holds its ħω and its cut 2n + l ≤ NQ. `nucleus.py` stops if this ħω is not
`--hw` or if NQ is smaller than `--N`, the largest number of quanta of a pair in the model space. Elements that the
selection rules forbid are not in the file and are zero.

## Checks (`run_checks.py`: 36 comparisons, 36 s; `--full`: 40, 150 s; none fails)

| check | result |
|---|---|
| recoupling coefficients against sums of Clebsch–Gordan coefficients; blocks of reassoc orthogonal | 1e-15; 3e-14 |
| four nucleons from (2\|2), all (J, T), N ≤ 4: eigenvalues of D | in {−1, 0, 1/2} to 2e-14 |
| number of four-nucleon states per (N, J, T) against `count_states.py` | equal in every block: 511 states (N ≤ 4), 1296 (N ≤ 5), 3001 (N ≤ 6) |
| kinetic energy between the two pairs = inside a pair, in the four-nucleon states (two different trees) | 9e-14 |
| ⁴He, oscillator force; with a space-exchange force (−c P_x, lowest state 4.5 − 6c) | 4.5 and 3.9 ħω to all digits |
| ⁴He, NN force of `../directphi` with Coulomb weight 1/3, ħω = 24 MeV, N ≤ 0, 2, 4, 6, 8 | −24.59975875, −27.07413041, −29.38932074, −29.73953452, −29.81935636 MeV; `../directphi/README.md`: …870, …035, …068, …447, …630 (6e-8 MeV) |
| ⁴He, Lanczos iteration in V with the projector, no four-nucleon state built, N ≤ 6 | −29.73953452 MeV, 26 iterations, dim V = 321 |
| eight nucleons from (4\|4) with the exchange of two pairs, (J, T) = (0, 0), N = 4: eigenvalues of D | in {1, 0, 1/6, −1/6} to 3e-13, 618 product states |
| number of eight-nucleon states: (0, 0) N = 4, 5, 6; (2, 0) and (1, 1) N = 4, 5 | 5, 18, 90; 58 and 72 in all: equal to `count_states.py` |
| projector as polynomial in D against (1 + W)/2 and the shorter polynomial | 4e-13 |
| exchange of two pairs applied twice; norm | 1e-14; 1 |
| ⁸Be, oscillator force and space exchange c = 0.1: the five 0⁺ T = 0 states with N = 4 | 13.7, 14.1, 14.3, 14.3, 14.5 ħω = 14.5 − c (8, 4, 2, 2, 0), the values of the spatial symmetries [44], [431], [422], [422], [4211], to all digits |
| ⁸Be chain 4\|4 → 2\|6 → 1\|7: norms of Φ₂ and Φ₁ − 1; E = 28 ⟨Φ₂\| h₂ ⊗ 1 \|Φ₂⟩ | 2e-15, 3e-15; the eigenvalue 13.7 ħω (tolerance of the check 1e-10) |
| ⟨T⟩ from Φ₄, Φ₂ and Φ₁ | 7.25 ħω each, to 3e-14 |
| form factor of one nucleon from Φ₁ (one active nucleon, seven spectators as nucleon × pair × four) | (1 − 2s²/21) exp(−s²/4), s = q b √(7/8), to 3e-14: s⁴p⁴ with the c.m. motion removed |
| ⁸Be, Lanczos iteration in V with the projector, no eight-nucleon state built | 13.7 ħω, 5 iterations, dim V = 639 |

The oscillator checks test the Pauli principle (N₀ = 4 for eight nucleons) and the weights of the Hamiltonian; the
space-exchange force tests spin and isospin; the ⁴He energies with the NN force test everything at the level of
four nucleons against another code. For eight nucleons with a realistic force there is no reference in this
repository.

## ⁸Be with the NN force (no three-nucleon force, no reference)

SMS N⁴LO⁺ evolved to 1.88 fm⁻¹, Coulomb weight 1/3, ħω = 24 MeV, J = 0⁺, T = 0, one thread:

| N_max | states of ⁸Be | product states of (4\|4) | four-nucleon states (all J, T) | E (MeV) | ⟨T⟩ (MeV) | time | peak memory |
|---|---|---|---|---|---|---|---|
| 0 | 5 | 618 | 511 | −33.89914016 | 174.000 | 6 s | |
| 2 | 95 | 10 592 | 3001 | −47.41993252 | 165.376 | 49 s | 1.75 GB |

E and ⟨T⟩ from Φ₄, Φ₂ and Φ₁ agree to the digits printed (logs `output/be8_nn_N4.log`, `output/be8_nn_N6.log`). The
numbers are far from converged and are not a prediction; two ⁴He with this force at N ≤ 8 have −59.6 MeV. The
618 and 10 592 product states are those of N = 4 and 6; V has 21 more with N = 0 and 2, which hold no
antisymmetric state.
N_max = 4 (1142 states, 100 887 product states at N = 8) is beyond this Python code: the exchange would run
through about 4 million product states of four pairs.

## Sizes

J = 0⁺, T = 0, all N up to N_max. "V": product states of the two halves, the space of Φ_(A/2). "four quarters":
the space in which the exchange of two quarters acts. The numbers of states and V follow from the counts of
`count_states.py`; the two columns on the right and the m-scheme dimensions are from separate counting scripts
that are not in this folder.

| nucleus, N_max | states | m-scheme (M = 0) | V = (A/2 \| A/2) | four quarters | (A/2−1 \| 1 \| 1 \| A/2−1) |
|---|---|---|---|---|---|
| ⁴He 4 / 8 | 20 / 167 | 952 / 44 838 | 93 / 889 | 167 / 1813 | same |
| ⁸Be 0 | 5 | 51 | 639 | 23 928 | 10 055 |
| ⁸Be 2 | 95 | 5103 | 10 613 | 417 485 | 178 414 |
| ⁸Be 4 | 1142 | 143 792 | 111 500 | 4.4e6 | 1.9e6 |
| ⁸Be 8 | 61 436 | 2.3e7 | 5.1e6 | 2.0e8 | |
| ¹²C 2 | 274 | 17 725 | 2.3e6 | | |
| ¹⁶O 0 | 1 | 1 | 3.6e6 | 1.3e11 | 6.0e8 |
| ¹⁶O 2 | 39 | 1245 | 1.1e8 | 2.8e12 | 1.5e10 |

- dim V / states tends to C(A, A/2): 70 for ⁸Be (128 at N_max 0, 84 at N_max 8), 12 870 for ¹⁶O. At small N_max it
  is far larger for ¹⁶O (3.6 million at N_max 0), because most of V is forbidden by the Pauli principle: each
  half of ¹⁶O must carry up to N_max + 4 quanta above its own lowest configuration, and the four-nucleon
  clusters inside it up to N_max + 8.
- The halves themselves: ¹⁶O at N_max 0 needs all eight-nucleon states with up to 8 quanta (89 445 multiplets),
  at N_max 2 about 1.1 million.

What this means:

- **The split into two halves is the gain.** A = 8 with n = 3 needs a table of five nucleons (estimated 27 GB at
  N_max 6 and about 300 GB at N_max 8); (4|4) needs four-nucleon states only, with up to N_max + 4 quanta. Their
  tables exist in `../directphi`: 4.0 GB for N ≤ 12 and 20 GB for N ≤ 14, which is N_max 8 and 10 of ⁸Be. V is
  below the m-scheme dimension from N_max 4 on.
- **Bisection below the top level costs more than it saves.** Tables in the form [half] × [half] have
  C(2m, m)/(2m) times the rows of the tables [2m − 1] × [nucleon] (1.5 for four nucleons, 8.75 for eight), and the
  exchange of quarters runs through a space 2 to 200 times larger than the exchange of one nucleon. What it saves
  are the lower levels of the tower, which are the cheap ones. Its advantages are a projector of lower degree and
  one routine for all levels, and that it needs no tables at all if one accepts the longer vectors (as here).
- **¹⁶O is not realistic in Jacobi coordinates.** N_max 0 is one Slater determinant in the m-scheme and a vector
  of 3.6 million here, plus the eight-nucleon states; N_max 2 needs terabytes. For ¹²C the m-scheme is already
  the smaller problem (17 725 against 2.3 million at N_max 2).
- The chain down with product spectators is exact and cheap per step, but the arrays grow (Φ₂ of ⁸Be: 38 times
  the sectors of Φ₄ at N_max 2). For densities the spectators should be summed while they are made.

## Next steps, if this is taken further

1. The exchange of the halves in `../directphi/src/phi3_solve.f90` for ⁶Li: P = (1 − W)/2 · (6Q − 1)/5, one Q per
   projection instead of three, on half the vector. W is the phase of `flip` with the sectors transposed.
2. ⁸Be in the Fortran code as (4|4) with the one-nucleon exchange P₄₅ and the existing level-4 tables: the step
   Φ₄ → Φ₅ with level 5 as a product level (`tower_build` with `product = .true.`) and the exchange of the last two
   nucleons of `jtower` on its rows; Q then has the eigenvalues 1, 3/5, 3/10, 1/10, 0, and h₄ = 4 Bᵀ (h₃ ⊗ 1) B
   carries the three-nucleon force. The numbers of this folder (state counts, oscillator and space-exchange
   energies, and the NN-only energies above, without three-nucleon files) are its tests.
3. Three-nucleon force in this folder: the four-nucleon cluster in [three] × [nucleon] next to [pair] × [pair].

## Literature (search of 19 Dec 2026; abstracts, the thesis in part; to be read before any claim)

- Closest: the "algebraic binary cluster model" of the Vilnius group. Two antisymmetric clusters N₁ + N₂ in the
  Jacobi oscillator basis, antisymmetrised with the one transposition P(1, N₁ + 1), whose eigenvalues on
  [2^k 1^(N−2k)] are given in closed form; six nucleons as (3|3). A. Stepšys, thesis, Vilnius 2020,
  doi:10.15388/vu.thesis.127; Mickevičius, Stepšys, Germanas, Kalinauskas, Phys. At. Nucl. 81, 899 (2018).
  Thesis Table 2.2 ((3|3), J = 1, T = 0): 63, 1007, 8285 product states with 2, 4, 6 quanta of excitation, of
  which 3 and 45 antisymmetric for the first two: the 64/3, 1071/48 and 9356 of `../directphi/README.md`. The line
  "Not found: the (3 | 3) form in the Jacobi oscillator basis" of `../directphi/IDEA.md` is therefore wrong and is
  not yet corrected. They diagonalise and store coefficients; not found there: a polynomial projector, the
  eigenvalue problem for the amplitude with h₃, the exchange of quarters.
- E = C(N, 2) ⟨h₂⟩ on components antisymmetric in N − 2 and in 2 nucleons ("reduced Hamiltonian"):
  Kamuntavičius, Few-Body Syst. 1, 91 (1986); Deveikis, Kamuntavičius, arXiv:nucl-th/9808054;
  arXiv:nucl-th/0612039.
- One nucleon at a time up to A = 7: Liebig, Meißner, Nogga, arXiv:1510.06070; Le, Haidenbauer, Meißner, Nogga,
  arXiv:2008.11565. No Jacobi basis of eight nucleons was found.
- Double-coset expansion of the antisymmetriser by the number of exchanged nucleons, for frozen clusters
  (resonating-group norm kernels): Kramer, Seligman, Nucl. Phys. A 136, 545 (1969); Horiuchi, Prog. Theor. Phys.
  Suppl. 62, 90 (1977). Cluster coefficients of fractional parentage: Smirnov, Tchuvil'sky, Phys. Rev. C 15, 84
  (1977).
- Transposition class sums for coefficients of fractional parentage: Novoselsky, Katriel, Phys. Rev. A 49, 833
  (1994); Barnea, Novoselsky, Ann. Phys. 256, 192 (1997).
- Not found: the spherical functions of (S_2m, S_m × S_m) used to project two fermion clusters with an exchange
  of several nucleons. Not a proof that it is new.
- A penalty term γ Σ P_ij in place of the projector, as in the non-symmetrised hyperspherical harmonics, is not
  exact here: h ⊗ 1 does not commute with the exchanges across the bar.
