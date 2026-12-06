# Solving for the amplitude Φ₃ instead of the wave function

4 Dec 2026. An idea and a toy check of its algebra, written before the code. The code and its results are in
`README.md`; the route described here as the existing one is now `../inductiveN`.

## The idea

The oscillator codes (`../inductiveN`) first build antisymmetric states of 4, 5 and 6 nucleons, then the
Hamiltonian in that basis, then the wave function, and only then run the chain Φ₁ → Φ₂ → Φ₃ to get the densities.
For ⁶Li at N_max 8 the tables take 21 GB and the Hamiltonian 54 GB; the chain itself takes 0.1 s.

Two facts that are already in the paper and in the code make the first three steps unnecessary for ⁶Li.

1. The energy is linear in the three-nucleon density. With H = Σ_triples h₃,

       E = 20 ⟨Φ₃| h₃ ⊗ 1 |Φ₃⟩ ,

   where h₃ acts on the three active nucleons and the unit operator on the spectators and on the relative motion
   (20 = number of triples; check 4 of `../inductiveN/README.md`: E from ρ₃ equals the eigenvalue to 4e-15 MeV).

2. An array Φ₃(a | b, n_r l_r), antisymmetric in the active triple a and in the spectator triple b, belongs to a
   six-nucleon state if and only if it is also antisymmetric under the exchange of an active with a spectator
   nucleon. The paper says this below eq. (Snorm): S S† projects on these arrays, and the codes use "one more step
   conserves the norm" as their test of a step.

So the six-nucleon problem can be posed for Φ₃ directly: find the lowest eigenvalue of 20 h₃ ⊗ 1 in the space of
arrays that pass the test. The unknown is the amplitude that the densities need. ρ₃(q), its natural states, and ρ₂
and ρ₁ (by the trace, `rho2_from3`) follow from it with the existing programs.

## The algebra

V is the space of arrays antisymmetric in each triple (the basis in which Φ₃ is stored). On V let

    X = Σ_{i ∈ a, j ∈ b} P_ij = 9 Π_V P₃₄ Π_V

(nine transpositions, all equal on V). X commutes with every permutation inside the triples. Its eigenvalues on V
are fixed by the symmetric group: −9 (fully antisymmetric), −3, +1, +3. Hence

    𝒜 = −(X + 3)(X − 1)(X − 3) / 720

is the projector on the six-nucleon states, and on that space H = 20 𝒜 (h₃ ⊗ 1) 𝒜.

In terms of the existing successor step 𝒮: Φ₃ → Φ₄ (step with projection on antisymmetric four-nucleon states),
Q = 𝒮ᵀ𝒮 = (3 − X)/12, so X = 3 − 12 𝒮ᵀ𝒮 and 𝒜 = Q (1 − 2Q)(1 − 6Q)/5. A first test therefore needs no new
operator: the four-nucleon table, the three-nucleon table and h₃ are enough.

For other A the same holds with the split (3 | A − 3), or with (n | A − n) and h₃ acting inside n ≥ 3 active
nucleons; the eigenvalue of X for the antisymmetric states is −n(A − n). Tables are then needed up to
max(n, A − n) nucleons instead of A.

## What it would change

- No tables for five and six nucleons and no six-nucleon Hamiltonian. Inputs: antisymmetric three-nucleon states
  and h₃ per channel (both exist, the latter up to N ≤ 36), and the exchange P₃₄ between the triples.
- The vectors are small: dim V is about 20 times the number of antisymmetric states (N_max 6: Φ₃ has 55 690
  entries for 2647 states).
- Each Lanczos step costs one application of h₃ (block diagonal) and three of X.
- P₃₄ in the Jacobi basis: with u = r₃ − R₁₂, v = r₄ − R₅₆, w = R₁₂₃ − R₄₅₆ the combination u + v is unchanged,
  and (u − v, w), mass-scaled, is reflected by the matrix [[−1/3, −2√2/3], [−2√2/3, 1/3]]. So the spatial part is
  three two-oscillator (Talmi–Moshinsky) transformations, between recouplings; spin and isospin give
  (−1)^(S₃₄ + T₃₄).
- The result at a given N_max is the same as now. The gain is the reach in N_max, not a different approximation.

## Toy check (`toy_check.py`, log `toy_check_d7.log`)

Six fermions in 7 single-particle states, a random three-body operator h. dim V = 35² = 1225.

| quantity | result |
|---|---|
| eigenvalues of X (multiplicity) | −9 (7), −3 (140), 1 (588), 3 (490) |
| 𝒜² − 𝒜; trace of 𝒜 | 1.5e-17; 7 = C(7, 6) |
| spectrum of 20 𝒜 (h ⊗ 1) 𝒜 against exact diagonalisation of H = Σ_triples h | equal to 1.1e-14 (all 7 levels) |

This tests the group theory and the factor 20. It does not test anything specific to Jacobi coordinates.

## Not done, not known

- No run on ⁶Li. The test to make: with 𝒮 and h₃ of `src`, reproduce E = −19.7139, −24.8904, −27.1563 MeV
  (N_max 2, 4, 6, ħω 24) and the stored Φ₃.
- Cost of one application of X at N_max 10–12 is an estimate only. The route through 𝒮 needs the four-nucleon
  table, which grows with N_max; the direct P₃₄ needs three-nucleon tables only.
- Literature, short search (4 Dec 2026), no paper read in full:
  - Same principle, different basis: the non-symmetrised hyperspherical harmonics of Gattobigio, Kievsky, Viviani
    (arXiv:1009.3426, A = 6: arXiv:1011.6154) and Deflorian et al. (arXiv:1212.5532) use a basis without any
    symmetry and add γ Σ_{i<j} P_ij to H, so that the antisymmetric states become the lowest. Their basis is large
    (39 million states quoted for A = 6). Here the basis is antisymmetric inside each triple, the operator is the
    exchange between the triples only, and its four eigenvalues give an exact projector.
  - The route of the present codes (tables of fractional parentage up to A): Liebig, Meißner, Nogga,
    arXiv:1510.06070.
  - Not found: the (3 | 3) form in the Jacobi oscillator basis. Not a proof that it is new.
