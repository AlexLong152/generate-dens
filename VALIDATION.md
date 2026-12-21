# Validation record

This file collects the detailed comparison with the downloaded densities for ³He and ³H, the numerical checks behind
the numbers quoted in `README.md`, and what is known about the remaining differences. It is a lab notebook more than
a paper: terse, complete, and dated. The corresponding records for the other parts are in the READMEs of the
folders. Paths that start with `inductiveN/checks/`, `inductiveN/testSuite/`, `inductiveN/test-densGeneration/` or
`DensityScattering/` point into two companion projects that are not part of this repository.

Since 7 Dec 2026 the repository holds only the programs of the two density chains (`README.md`, "Directory layout"). Programs, scripts and inputs named below that are not in it (`dens/he3dens`, the Python scripts of
`dens/`, `densfiles/`, `run/inputs/sens_*`, the code `inductiveN/` of the inductive route, the ⁴He programs, the
tests of every folder) are in its history: `git log --diff-filter=D --name-only`.

## Results for ³He and ³H (2 Dec 2026)

One-nucleon densities, all bare Λ = 450 reference files (29 per nucleus: 60, 80, 90 MeV at 180°; 132 and 136 MeV
at 0° and 60°; 167 and 170 MeV at 9° to 109°; q = 0 to 1.40 fm⁻¹), 128 entries each (K = 0 and K = 1). Largest
entries: 0.34 (K = 0), 0.11 (K = 1). Deviation = |ours − file|, largest over the entries of a file:

| nucleus | set | f1bp ours − file | f1bn ours − file | K = 0: max over files (median) | K = 1: max over files (median) |
|---|---|---|---|---|---|
| ³He | fit | +5.3e-6 … +1.8e-5 | +1.2e-5 … +1.6e-5 | 1.1e-5 (8.0e-6) | 2.9e-6 (2.5e-6) |
| ³He | pub | −3.1e-5 … +1.7e-5 | −4.6e-6 … +1.5e-5 | 1.8e-5 (8.5e-6) | 1.5e-5 (4.2e-6) |
| ³H | fit | +7.0e-6 … +1.4e-5 | −3.9e-6 … +1.5e-5 | 8.5e-6 (5.6e-6) | 5.1e-6 (2.3e-6) |
| ³H | pub | −9.0e-6 … +1.4e-5 | −4.0e-5 … +1.4e-5 | 2.2e-5 (1.0e-5) | 1.8e-5 (5.6e-6) |

Sets: `pub` = constants as published (c_E = −0.38595); `fit` = c_E = −0.384809, changed by 0.3 % so that E(³He)
equals the value of the density index. Per file: `dens/results/onebody_<nuc>_<set>.txt`, `dens/results/summary.md`.

Two-nucleon densities of ³He (set `fit`, all 207 α_2 with j12 ≤ 5, 56 p12 points; `dens/results/twobody_3He_fit_*.txt`):

| | f2b np: ours, reference | f2b pp: ours, reference | max \|ours − file\| | where |
|---|---|---|---|---|
| 0°, q = 0 | 0.666468, 0.666458 | 0.333095, 0.333081 | 1.9e-3 of 16.06 | ¹S0–¹S0 (pp) at p12 < 0.1 fm⁻¹; next: ³S1–¹S0 1.4e-4 of 9.9, ³S1–³S1 5e-5 of 12.5 |
| 60°, q = 0.668 fm⁻¹ | 0.629303, 0.629292 | 0.317724, 0.317710 | 1.8e-3 of 14.84 | the same; ¹S0–¹S0 (np) 2.4e-4 of 7.26, ³S1–³S1 5e-5 of 11.5 |

The ¹S0 (pp) deviation is not an effect of the mesh edge: ours is lower by 1.2e-4 relative, constant from the
lowest p12 (0.0009 fm⁻¹) to 0.05 fm⁻¹, by 5e-5 at 0.19 fm⁻¹, equal at 0.33 fm⁻¹ and higher by 4e-5 at 0.66 fm⁻¹
(np ¹S0: 3e-5 lower below 0.2 fm⁻¹; ³S1: 5e-6). It depends on the bound state (set `pub`: +1.7e-4 pp, +2.6e-4 np,
+2.6e-4 ³S1) and by 3e-5 on the interpolation in the permutation operator, not on the meshes of the density
stage (`inductiveN/checks/audit_dens/t7_profile.log`, `t11_swave_profile.log`). Channels other than S waves differ in
norm by 1e-4 to 2.5e-3 relative for l12 + l3 ≤ 8 and by up to 7e-3 for l12 + l3 ≥ 10.

(Reference: diagonal sum of the file at 0°, index value at 60°. ρ_2 uses 8 × 16 angular points; the shift is q/3.)

Bound states:

| | ³He pub | ³He fit | ³He reference | ³H pub | ³H fit | ³H reference |
|---|---|---|---|---|---|---|
| E (MeV) | −7.738245 | −7.739674 | −7.7396739 | −8.481229 | −8.482730 | −8.4831 |
| ⟨T⟩ (MeV) | 34.7168 | 34.7214 | 34.72 | 35.4554 | 35.4600 | 35.46 |
| ⟨V_NN⟩ strong + Coulomb (MeV) | −42.0065 | −42.0112 | −42.0112 | −43.4809 | −43.4856 | |
| ⟨V_3N⟩ (MeV) | −0.4485 | −0.4499 | −0.452 | −0.4557 | −0.4571 | −0.460 |
| norm in the 62 channels with j12 ≤ 5 | 0.999564 | 0.999564 | 0.999534 | 0.999614 | 0.999615 | 0.999588 |
| point proton radius (fm) | 1.77042 | 1.77025 | 1.76999 | 1.58036 | 1.58024 | |
| P_D (%), in the 62 channels | 7.220 | 7.220 | | 7.244 | 7.244 | |
| P_D (%), overlap form 3⟨ψ\|P_L\|Ψ⟩ (cross-check) | 7.258 | | 7.26 | 7.278 | | 7.28 |
| E with T = 1/2 only (MeV) | −7.750897 | | | −8.481787 | | exp. −8.481798 |
| P(T = 3/2) (%) | 5.5e-3 | 5.5e-3 | | 1.0e-3 | 1.0e-3 | |

(Reference norm: f1bp + f1bn of the q = 0 file. Experimental E(³H) = −8.4818 MeV, the fit target of the published c_E.)

What is and is not reproduced:

1. The reference files are reproduced to 1e-5 absolute (3e-5 of the largest entry) with the energy-matched set and
   to 2e-5 with the published constants; they are not reproduced to the 6 or 7 digits printed in the files. The
   deviations are systematic, not scatter: all diagonal entries deviate with the same sign, and single small
   entries deviate by up to 4.5e-4 relative (³He, 60°: neutron entry 0.0151045, +6.7e-6).
2. Constant part of the difference: every diagonal entry is larger here by 6e-6 to 8e-6 at all q, i.e. f1bp and
   f1bn by 1.4e-5 each. It is the norm in the j12 ≤ 5 channels (0.999564 here, 0.999534 in the one-nucleon file,
   0.999539 in the two-nucleon file, 0.999518 in the index). By pair channel (`dens/channel_norms.py`): S waves
   agree to 5e-6 relative; the channels with l12 ≥ 3 carry 0.1 to 0.4 % more norm here, ³P2 and ³P1 3e-4 to 7e-4
   more. Some components carry less: ³P0 −1.6e-4 (np), −1.8e-4 (pp); by three-body channel ³P2 with l3 = 1 −6e-4
   to −7e-4, ³D1 with l3 = 2 −8.6e-4, ³S1 with l3 = 2 −1.0e-4. By l12: +8.2e-6 (l12 = 1), +7.0e-6 (2), +8.9e-6
   (≥ 3); by pair: t12 = 0 +4.1e-6, np (t12 = 1) +6.8e-6, pp +1.38e-5; in p12: 0.3–2 fm⁻¹. It is not an overall
   factor (that would change the S waves by −2.3e-5) and does not come from the density stage. The cause is not identified. Tested without effect (each changes the norm by ≤ 5e-6 and leaves the
   pattern by channel): angular points of the permutation operator (16, 24, 48), interpolation order, input
   channels of the three-nucleon force up to j12 = 7, the two limits of the refitted pp/nn ¹S0 constant (< 1e-7),
   Faddeev component limited to l12 + l3 ≤ 8 with the full wave function in all 62 channels, Faddeev equation
   with j12 ≤ 6 (`run/inputs/sens_*`, `run/inputs/prelim_*`).
3. q-dependent part with the published constants: −3e-5 in f1bp(³He) at q = 1.4 fm⁻¹. It follows from the
   difference in the binding energy (1.43 keV for ³He, 1.9 keV for ³H) and disappears when the energy is matched.
   The origin of the energy difference is not established. The pp and nn ¹S0 constants of the potential are
   public only to three decimals and were refitted (`nn/`), but the two limiting sets change E(³He) only by
   +0.05/−0.02 keV (over the whole region allowed by the pp phases and scattering length: up to ±0.2 keV, both
   nuclei; cross-check of the NN part); ⟨V_3N⟩ is 0.8 % smaller here. Other sensitivities of E(³He): three-nucleon force with input
   channels up to j12 = 7: −0.14 keV; Faddeev equation with j12 ≤ 6: −0.15 keV; Faddeev component limited to
   l12 + l3 ≤ 8: +0.86 keV; cut-off radius of the Coulomb force 10, 15, 30, 40 fm instead of 20 fm: −0.26, −0.08,
   +0.22, +1.18 keV on the production mesh. On a dense p mesh (90 + 30 points; `inductiveN/checks/audit_faddeev/`) E is
   independent of the radius to 0.002 keV from 15 fm on and lies 0.07 keV below the production value at 20 fm:
   the production mesh (the reference's, 44 + 20 points) does not resolve the oscillating cut-off potential, and
   the error grows with the radius. For comparison: the reference's own expectation value ⟨H⟩ = −7.74066 MeV
   differs from its eigenvalue E = −7.73967 MeV by 0.99 keV (³H: 0.83 keV); here ⟨H⟩ − E = −0.005 keV.
   Two explanations of the energy difference came out of the cross-checks; neither is established:
   - *The published constants are reproduced here and the difference is on the reference's side.* With total
     isospin 1/2 only (j12 ≤ 5) the published constants give E(³H) = −8.4817872 MeV; the experimental value, the
     fit target of c_E, is −8.481798 MeV (0.011 keV; c_E is printed to 5 digits, which correspond to 0.006 keV).
     At Λ = 500 MeV the same calculation gives −8.4814812 MeV (0.32 keV; the pp/nn constants are known less well
     there). The reference energies of ³H (index, with T = 3/2) lie 0.48, 1.32, 1.85, 1.93 keV below that target
     for Λ = 400, 450, 500, 550 MeV; ours lie 0.57 and 0.84 keV above it (Λ = 450, 500). The S- and D-wave pair norms of the reference two-nucleon file agree with
     ours to 2e-6 (³S1, ¹S0, ³D1). Caveat: E(³H) here carries ±0.1 keV from the refitted pp/nn constant at
     Λ = 450 (±0.45 keV at the other cutoffs), so agreement to 0.011 keV is partly accidental; agreement within
     0.1 keV is not.
   - *The reference uses other values of F_π and g_A in the three-nucleon force* (the papers on the force do not
     state them; here 92.4 MeV and 1.29 as in the NN potential). F_π = 92.1 MeV, g_A = 1.287 give E(³He) =
     −7.740138 (−0.46 keV), E(³H) = −8.483083 (+0.04 keV), ⟨V_3N⟩ = −0.4525, −0.4597 (reference −0.452, −0.460),
     and a fit of both constants to E and ⟨V_3N⟩ of both nuclei at Λ = 450 and 500 MeV leaves ≤ 0.5 keV in all
     eight numbers (F_π = 92.05 ± 0.05, g_A = 1.2860 ± 0.0008). The difference E(here) − E(index) also follows the
     two-pion-exchange part of the force over four cutoffs: +0.26, +1.43, +2.02, +2.70 keV (³He) and +0.63, +1.89,
     +2.69, +3.39 keV (³H) at Λ = 400, 450, 500, 550 MeV (400 and 550: tables built for the NN cross-check, not used in
     the fit; first-order prediction with 92.05, 1.286: −0.03, +1.55, +2.49, +3.14 and −0.16, +1.48, +2.45, +3.11).
     No variation of the NN potential that keeps the published np phases gives this pattern. But with F_π = 92.1, g_A = 1.287 the T = 1/2
     calculation gives E(³H) = −8.483641 MeV, 1.84 keV from the fit target of c_E, the pair norms deviate from the reference file by 2e-5 (³S1 −1.9e-5,
     ³D1 +1.9e-5, ¹S0 pp −1.9e-5) and the one-nucleon entries by 2.6e-5 to 3.1e-5 (K = 0) instead of 8e-6
     (`run/inputs/sens_*_fpi921_ga1287.nml`, `dens/output/onebody_*_fpi_*`).
   No rescaling of a single constant of the force reproduces E, ⟨V_NN⟩ and ⟨V_3N⟩ together; the energy-matched
   set leaves ⟨V_3N⟩ 2.1 keV (³He) and 2.9 keV (³H) from the printed values, which carry a stated uncertainty of
   1 keV.
4. The reference densities contain all 62 channels with j12 ≤ 5. The index lists `lsummaxdens = 8`; with
   l12 + l3 ≤ 8 (51 channels) the norm would be 0.999270, which the files exclude.
5. The 60 MeV and 85 MeV files in `densities-3He/1Ndensities` are SRG-evolved NCSM densities (λ_SRG = 1.88 fm⁻¹,
   N_tot = 12), exist for ³He only and have a different layout (288 entries); they belong to a different
   wave function and are not compared. The index has 86 MeV entries only for ⁶Li (³He: 85 MeV, one-body, SRG-evolved; ³H: neither). The bare files at 60, 80 and
   90 MeV (180°) were used instead.
6. Independent cross-checks of the four parts: see below.

## Convergence of the density integration

Angular mesh of the p⃗_3 integration for ρ_1: 12 × 24 points
(cos θ × φ) are converged to 3e-7 at q = 1.4 fm⁻¹ (against 16 × 32); 8 × 16 points are converged to 2e-7 only up
to q = 0.67 fm⁻¹ and give errors of 7e-6 at 0.91 and 3e-5 at 1.4 fm⁻¹. The p3 quadrature (20 + 6 points up to
10 fm⁻¹) is converged to 3e-7 (against 40 + 12). All runs interpolate ψ in p3 with the same natural cubic spline;
its error, estimated in the cross-check with a quintic spline, is 5e-7 (q = 0.67) to 1.4e-6 (q = 1.40) in the K = 0
entries, so the accuracy of ρ_1 is about 1e-6. ρ_2 at q = 0.67 fm⁻¹ changes by 8e-6 on elements of 11 to 15
between 20 + 6 / 8 × 16 and 40 + 12 / 16 × 32.

## Independent cross-checks

Each of the four parts was derived and coded a second time, separately from the production code, and the two were
compared. The scripts and logs of these checks are in `inductiveN/checks/audit_{nn,faddeev,tnf,dens}/`.

**Density stage** (`audit_dens/`; own code `mydens.py`, which evaluates GMNP (2.14) and (2.22) as printed, with
its own couplings, and imports nothing from here): no error found.

- ρ_1, all 128 entries: own code − `he3dens` 3.8e-7 (K = 0), 2.3e-7 (K = 1) for ³He at 60°, 3.3e-7, 2.1e-7 for ³H;
  ρ_2, 23 elements at 60° (diagonal and off-diagonal in M, l-changing, parity-changing, j12 = 2): 1.3e-6 relative.
- Mapping to the one-nucleon files: of 16 variants exactly one fits at q ≠ 0 (q = k − k′, k′ on +x, primed
  columns = outgoing, K = 1 vector = p⃗_3 − k⃗/3 of the incoming nucleon). K = 0 alone cannot separate
  (q, primed = outgoing) from (−q, primed = incoming); K = 1 does (3.6e-3 and ≥ 4e-2 for the wrong variants).
- Mapping to the two-nucleon files: transposition, the sign (−1)^(l12+l12′) and q → −q are the same operation, so
  the file alone does not separate orientation from the sign of q. With q = k − k′ the file has the orientation
  documented by its generator (first index = outgoing: `rho(p12p,p12,rhoindx(alphap,alpha))`); for l12 + l12′ odd
  the other orientation is wrong by a sign (0.176 against 1.3e-5). Factors i^l and k′ on −x are excluded.
- At q = 0 no convention is tested (all variants tie); those comparisons test normalisation, couplings and
  isospin only.
- Sensitivity of the 60° one-nucleon comparison (7.7e-6 unchanged): without T = 3/2 5.8e-4; without the channels
  with l12 + l3 > 8 9.1e-5; a phase i^l or the reversed (l3 ½) order 1.1e-2.
- The files' `thetaqval` is the direction of k′ − k, while their values are the densities for q = k − k′.

**Bound-state solver** (`audit_faddeev/`; own Clebsch–Gordan coefficients, spherical harmonics, spin and isospin
vectors, three-dimensional permutation, t-matrix and Coulomb matrix): no error found.

- Ψ = ψ(12,3) + ψ(23,1) + ψ(31,2) built in three dimensions and projected: agrees with the written wave function
  in all 62 channels to 5e-6 (relative L2); antisymmetric to 2e-16.
- The Faddeev equation applied to the written ψ with independent ingredients: η − 1 = 4e-7 to 5e-7 (0.008 keV),
  without and with the three-nucleon force, including the coupling of T = 1/2 and 3/2.
- 3⟨ψ|Ψ⟩, norm in 62 channels, ⟨T⟩, ⟨V_NN⟩, ⟨V_C⟩, ⟨V_3N⟩ reproduced to 1e-5 MeV or better; ⟨H⟩ − E = −0.005 keV.
- Isospin weights of the pp and np forces in ³He from Clebsch–Gordan coefficients; Coulomb matrix elements
  against quadrature (5e-10); MT-V benchmark of the literature (−7.53975, −7.71470, −7.73383 for pair l ≤ 0, 2, 4):
  the solver is 0.05 keV above it in all three.
- Accuracy of the production energies: mesh 0.01 keV (³H); ³He is under-bound by 0.08 keV by the Coulomb
  quadrature on the p mesh (a bias; `faddeev/README.md` says 0.06 keV). Truncation at j12 ≤ 5: −0.18 keV (³He),
  −0.33 keV (³H) from higher partial waves, +0.19 keV from the Coulomb force in pp waves with j12 > 5.
  Best estimates: E(³He) ≈ −7.7385, E(³H) ≈ −8.4816 MeV; 1.2 and 1.5 keV remain to the reference.
- With the reference's NX = 16 the excess of the norm in the channels with l12 ≥ 3 no longer grows with l12; a
  roughly uniform +1.4e-3 remains (equal in np and pp, largest in spin-triplet waves). These norms are generated
  to 99 % by the permutation of the S and D components and change by up to 2e-3 per channel between j12 ≤ 5
  and j12 ≤ 6 in the Faddeev equation.
- Radii in the truncated basis change by up to 5e-4 fm from j12 ≤ 5 to j12 ≤ 7.

**Three-nucleon force** (`audit_tnf/`; own transcription of Eq. (1) of arXiv:2012.12396 from the source of the
paper, own partial-wave basis and integration): no error found.

- Transcription against the one in `tnf/`: 1e-15 for every term and permutation; V⁽¹⁾ + V⁽²⁾ + V⁽³⁾ = full force;
  subtraction constant C(450) = −0.295503.
- Normalisation ⟨p′q′|V|pq⟩ = (2π)⁻⁶ × Eq. (1): derived (δ-normalised states, Jacobian 1), consistent with the NN
  table (peripheral singlet waves against (2π)⁻³ × one-pion exchange: 0.996 to 1.002) and with the
  coordinate-space prefactors of arXiv:1507.05561. It is no longer an assumption.
- Partial-wave matrix elements against five-dimensional angular integration (256 channel pairs): c1, c3, c4
  1e-10, c_D, c_E 4e-15. Expectation values of two antisymmetric states evaluated without partial waves (Gaussian;
  Gaussian with tensor correlations, 23 % and 42 % P waves), term by term: 3e-14 to 1e-12. Factor 3 in
  ⟨V_3N⟩ = 3⟨Ψ|V⁽³⁾|Ψ⟩ from all six permutations: 3.0000000000.
- Constants c1, c3, c4, c_D, c_E equal Table 1 of arXiv:2308.01756 and the index. F_π, g_A, M_π of the force are not
  given in the papers (see Results, item 3).
- ⟨V_3N⟩ by term in the 62 channels (³He; ³H): c1 −0.06731; −0.06961, c3 −0.33637; −0.34713, c4 −0.35975;
  −0.37147, c_D −0.16819; −0.17513, c_E +0.48310; +0.50764 MeV.
- Reference values at Λ = 500 MeV exist (index: E(³He) = −7.743798, E(³H) = −8.483645; Table I of
  arXiv:2206.13303: ⟨V_3N⟩ = −0.658, −0.672); here: −7.741774, −8.480958, −0.6520, −0.6661.

**NN potential** (`audit_nn/`; own partial-wave projection, Lippmann–Schwinger, bound-state and Coulomb codes;
equations and tables from the source of arXiv:1711.08821): no error found in the Λ = 450 table.

- Table against an independent projection: 5e-12 for all 42 blocks (np, pp, nn, j ≤ 6). One-pion exchange with
  charge dependence, two-pion exchange at NLO and N²LO, constants (g_A, F_π, pion masses, m_N, π-N constants, np
  contacts) against the paper.
- np phases: 170 numbers of the paper (17 waves up to ³G3, 10 energies) within rounding (largest difference
  0.0050°). Deuteron (here / paper): B_d 2.224606 / 2.224575, P_D 4.5886 / 4.59 %, A_S 0.88474 / 0.8847,
  η 0.02553 / 0.0255, r_d 1.96629 / 1.966, Q 0.27008 / 0.270. a_np −23.7409 / −23.739 fm.
- pp: all 90 tabulated phases within rounding; a_pp = −7.81506 / −7.815 fm, r_pp 2.7700 / 2.770. nn:
  a_nn = −18.90000 fm with the neutron mass.
- C̃_nn = 0.0114 is not an error: the nn row of Table II of the paper is a copy of the pp row (identical at all
  five cutoffs); a fit to a_nn = −18.90 fm reproduces the printed value only where pp and nn share the third
  decimal. The reference's splitting E(³H) − E(³He) = −0.743446 MeV agrees with ours (−0.742984) to 0.46 keV,
  which fixes its a_nn to −18.90 within about 0.01 fm (dE(³H)/da_nn = 43 keV/fm).
- The 128-point rule of the spectral integration is part of the fitted potential: only with it are all np phases
  and B_d of the paper reproduced (256 points: 12 phases leave the rounding interval, B_d −1.3 keV; E(³He)
  +2.3 keV).
- F to I waves agree with the paper (F, ³G3) or with the independent projection (1e-12); a 1 % change of all
  potentials with l ≥ 3 changes the norms of those channels by 3e-5 to 7e-5 relative, so they are not the cause
  of the 0.1 to 0.4 % norm differences.
- Λ = 500 only: the downloaded data file has the ³F4 contact of Λ = 550 (0.4247 instead of 0.427); effect on
  E(³He) below 0.02 keV.
- Not verified: the N³LO and N⁴LO spectral functions term by term (only through the phases); G, H, I phases
  against a published table (none exists).

## Reference data (downloaded densities, Λ = 450 MeV)

From the density index (`densfiles/db/`, copy of `DensityScattering/example/densities_table.h5`, May 2026):

| Quantity | Value |
|---|---|
| NN potential | chiral SMS N4LO+, Λ = 450 MeV (`MODENN=chsms`, `potnr=82`, `empotnr=1`) |
| 3N force | N2LO, Λ = 450 MeV, c1 = −1.23, c3 = −4.65, c4 = 3.28 GeV⁻¹, c_D = 0.8918, c_E = −0.38595 |
| E(³He) | −7.7396739 MeV (⟨H⟩ = −7.74066 MeV, ⟨V_NN⟩ = −42.0112 MeV) |
| norm of the wave function in the density basis | 0.999534 |
| radii | proton 1.76999 fm (`rp`), `directradius` 1.71529 fm, `directr12` 2.96903 fm |
| wave-function grids | p12: 44 + 12 points (1, 5, 18 fm⁻¹); p3: 52 + 12 points (1, 5, 18 fm⁻¹); t-matrix: 44 + 20 (1, 7, 35 fm⁻¹); NX = 16 |
| partial waves of the densities (index) | j12 ≤ 5, l12 ≤ 6, l3 ≤ 7, l12 + l3 ≤ 8, T = 1/2 and 3/2; the last limit is not applied in the files, see Results, item 4 |
| f1b (n, p) at q = 0.668014 fm⁻¹ | 0.277090, 0.534717 |
| f2b (np, pp) at q = 0.668014 fm⁻¹ | 0.629292, 0.317710 |

Kinematics of the files: ω = 131.857 MeV (0.6682158 fm⁻¹), θ = 59.98° (1.046848 rad), q = 0.6680137 fm⁻¹; and θ = 0, q = 0.

## Verification of the downloaded files (`densfiles/verify_files.py`, log `densfiles/verify_files.log`)

All distinct files under `densities-3He/{1N,2N}densities/132MeV` (9 one-nucleon, 9 two-nucleon):

- quantum numbers: M, M′ = ±1/2 in all four combinations; one-nucleon files: ms, ms′ = ±1/2, mt = ±1/2, K = 0, 1
  with all κ (128 entries); two-nucleon files: 544 channels (l12 s12 j12 t12 mt12 m12, M), j12 ≤ 5, all
  satisfying (−1)^(l+s+t) = −1, |m12| ≤ j12; 114456 stored channel pairs, all diagonal in mt12;
- normalisation sums equal the index values (f1bn, f1bp to 1e-6; f2bnp, f2bpp to 1e-6; nn part < 2e-8);
- reflection symmetry (m, M → −m, −M with the phase (−1)^(j−m+j′−m′+l+l′+1−M−M′), and the analogous one-nucleon
  relation): 1e-9 (one-nucleon), 1e-7 to 4e-7 (two-nucleon, single precision);
- no NaN; sha256 equals the index value for the θ = 0 files (the index has no checksum for the older 60° files).

Two remarks:

1. `2Ndensities/132MeV/0deg/twobody-3He.132MeV-000deg…denshash=ebcf0000….h5` is a 60° file (θ = 59.98°,
   q = 0.668 fm⁻¹ inside the file; identical to the file of the same hash in `60deg/`). Its name is wrong.
2. There are two Λ = 450, 60° two-nucleon files from the same wave function: `e8f1ba5e…` (January 2025, 138 MB) and
   `ebcf0000…` (February 2023, 108 MB). The older one deviates from the index sums by 1e-5 and has an M ↔ −M
   asymmetry of 4e-6 (stronger compression). Reference used here: `e8f1ba5e…` (two-nucleon) and `3bd9b5d5…`
   (one-nucleon) at 60°; `c3c2e727…` and `886b03de…` at 0°.

The density server did not answer at first on 2026-12-01; later that day the current index and twelve bare
Λ = 450 one-nucleon files of ³He and ³H (60, 80, 90 MeV at 180°; 132 MeV at 0° and 60°) were downloaded into
`densfiles/download/` (list: `onebody_files.csv`). All have M, M′, ms, ms′ = ±1/2, mt = ±1/2, K = 0, 1 (128
entries).

## Sources of the Hamiltonian (as of 1 Dec 2026)

Full references: `docs/references.md`.

- NN potential: no complete public implementation was found. The `scattering-emulators` repository of BUQEYE
  (MIT licence, companion of arXiv:2301.05093) contains `emulate/emulate_kvp/sms_chiral_potential.py`, a
  Python port of the authors' Fortran code: LO to N4LO+, Λ = 400 to 550 MeV, **np only**, no electromagnetic terms,
  with the np contact constants at N4LO+ to 8 digits for Λ = 450 and 500. The pp and nn 1S0 constants are public
  only to 3 decimals (Table II of arXiv:1711.08821: Λ = 450: C̃_1S0^pp = 0.012, C_1S0^{pp,nn} = 0.133), which is
  too coarse; they are refitted in `nn/` (to pp 1S0 low-energy data and a_nn = −18.90 fm). The pp/nn potential used
  here is therefore not identical to the authors' one.
- Three-nucleon force: Eq. (1) of arXiv:2012.12396 (regularised pion propagators with the subtraction constant C,
  Λ_χ = 700 MeV); c_i, c_D, c_E from Table 1 of arXiv:2308.01756; they agree with the density index.
- Reference calculation (arXiv:2206.13303, 2012.12396, 1802.08584): momentum-space Faddeev equations, j12 ≤ 5,
  T = 1/2 and 3/2, point pp Coulomb force cut off at 20 fm, averaged nucleon mass 938.918 MeV; the n–p mass
  difference is treated perturbatively and is not contained in E. Benchmarks: `SPEC.md`, Sec. 6.
- The search for a public implementation was not exhaustive (lenpic.org did not respond at the time).

## Reproducibility of the outputs (8 Dec 2026)

On 8 Dec 2026 the Fortran sources were reorganised without a change of the numerics: settings are arguments or
derived types instead of module variables, every `use` has an only-list, errors end with `error stop`. The programs
of the sources before and after were run on the same inputs and their output files compared byte for byte: Φ of
³He and ³H, ρ₁ of ³H (120 MeV, 55°), ρ₁ and ρ₂ of ³He (60 MeV, 180°), ⁶Li at N_max = 4 (Φ, ρ₁, ρ₂ at 125°, ρ₃) and
N_max = 6 (Φ, ρ₁, ρ₂ at 55°), `vnn_avg`, `srg_nn`, `a3_tnf` (three channels, both routes), `a3_srg_t` (three channels,
both integrators), `phi3_solve` with empty tables of states, `fad3n` with 13 inputs (every built-in potential, a
potential file, T = 3/2, Coulomb force, the dummy three-nucleon force, all interpolation modes) and `construct` with
7 sets of options (both routes, Lebedev and product grids, store).

- **One thread:** identical. Of the chains above (without ρ₂ of ³He and `srg_nn`) 220 binary files and 9 wave
  functions are the same byte for byte, the 8 HDF5 files in every dataset (they also hold the time of the run).
- **Several threads:** `fad3n`, `srg_nn`, Φ and ρ₂ of ³H and ³He (4.3 GB) are identical as well. The other outputs of
  one and the same build differ from run to run, and the two builds differ by as much, in the same files:
  - ρ₁ of ³H and ³He in the last bit (1e-16 relative): the sum over the shells is an OpenMP reduction, whose order of
    summation is not fixed.
  - ⁶Li: Φ₃, Φ₂, Φ₁ to 1e-15 (threaded matrix products in the Lanczos iteration), the densities in the oscillator
    basis to 1e-13. The natural states of ρ₃ are fixed up to rotations among degenerate states, so their files
    differ in most bytes. The two-nucleon density file is stored as float32 with ZFP (accuracy 1e-8, as the downloaded
    files): about 100 of its 8.5e6 entries can come out different by up to 2e-10.
  - three-nucleon SRG matrices of `a3_srg_t` to 2e-10 MeV (step-size control of the integrator).
- The antisymmetric three-nucleon states of one N are fixed up to a rotation, and a build with other compiler options
  gives another one (the eigenvalues of the force matrix of `tests/` agree to 6e-15, its elements do not). The force
  matrix of `a3_tnf` and the matrices of `a3_srg_t` therefore have to come from the same folder of states;
  `directphi/run_srg_om.sh` passes it.
- Compiled with `-fcheck=all`, the programs ran the inputs above (without `srg_nn`, ρ₂ of ³He and N_max = 6) and the
  tests without a run-time error.

## Form of the sources (8 Dec 2026)

The Fortran sources had no GOTO, COMMON block, EQUIVALENCE, statement label, implicit typing, `real*8`, DATA
statement or fixed-form file, and every argument had its `intent`. Assumed-size arrays occur only in the interfaces
to BLAS and LAPACK, which define them so, and in the one procedure outside a module, the `dgemm` of
`hobasis/src/fastla.f90` that passes the BLAS name on to the library with 64-bit integers. Three things were brought in line: 59 of the 255
procedures and 62 Python functions had no comment and got one; 73 lines were longer than the 132 columns of the
standard (the Makefiles lifted the limit) and were split; 19 exits after an error message were `stop 1` and are
`error stop 1`, and the six `flush (6)` name the unit (`output_unit`). The Makefiles now compile with `-std=f2018`,
which admits no extension of the language, and the test `sources` of `tests/run_tests.py` reads the sources for
these rules. The files that receive the path of the repository from the preprocessor keep the line limit lifted
(`ROOTDEF`). `construct/` still compiles `clebsch.F` and `LebedevLaikov.f` of DensityScattering, which are
fixed-form Fortran with GOTO and COMMON; they are not part of this repository.

That this changed no number was checked on the program as the compiler understands it (`-fdump-tree-original`,
line numbers taken out), for the 56 compilations of the build:

- sources before against after, same flags: identical but for the 19 calls `_gfortran_stop_numeric (1, 0)`, now
  `_gfortran_error_stop_numeric (1, 0)`;
- sources after, with `-std=f2018` against without: identical but for the word of options that each of the 11 main
  programs passes to the run-time library.

Both builds were then run on the same inputs (`vnn_avg`, `srg_nn`, `a3_srg_t` for one small channel, Φ and the
two-nucleon density file of ⁴He at N_max = 8, Φ and ρ₁ of ³H; one thread, `srg_nn` 16): the 21 binary files are
identical byte for byte, the 4 HDF5 files in every dataset, and the 31 logs and namelists but for times, paths and
the order of the lines that `srg_nn` prints from its threads.

## Radial integrals in the three-nucleon term of the ⁶Li density files (8 Dec 2026)

The routine `radpoly` of `directphi/src/rhoq.f90` lost accuracy for many oscillator quanta: its sums cancel (error
2e-11 for n = n′ = 6, 1e-4 for 12, order one from 16 on in double precision). The moments of ρ_n(q) use n ≤ 7 and
were right to rounding. The three-nucleon term of the back-transformation (`rho2_from3`) uses n ≤ 18: the density
files of ⁶Li at N_max = 4, 6, 8 were wrong by 1.2e-4 to 1.6e-4 of 3.2 to 3.9 (3e-5 to 5e-5), most in the entries
with pair j = 1. The sums are now made in quadruple precision and agree with a quadrature in 50 digits to 6e-13 or
better (n, n′ ≤ 18, l ≤ 36, s ≤ 2); `directphi/README.md` has the details. The ⁶Li density files change by the
amounts above; the Φ files and the densities in the oscillator basis do not (ρ₂(q) on the momentum mesh: 1e-16).
The ⁶Li density files and the Compton results that were filed before this date were made with the old sums.

## One method for ³H, ³He, ⁴He and ⁶Li (8 Dec 2026)

The oscillator programs of `directphi/` were generalised from A = 5, 6, 7 to 3 ≤ A ≤ 7, ⁴He was added to
`generateDens.py`, and the script now takes the way to Φ₃ from one table of nuclei (`docs/method.md`;
`directphi/README.md`, "⁴He and three nucleons").

**The existing outputs did not change.** The sources before and after were built in two folders and run with one
thread on the same inputs and the same tables of states, and the output files compared as in "Reproducibility of
the outputs": Φ of ³He (`fit`) and ³H (`pub`), ρ₁ of ³H (120 MeV, 55°), ⁶Li at N_max = 4 (Φ, moments of ρ₁, ρ₂, ρ₃, density file
at 125°) and N_max = 6 (Φ, moments of ρ₁, ρ₂, density file at 55°), `phi3_solve` with empty tables of states and
in the mode `dense`. All 288 files are identical: binary files byte for byte, HDF5 files in every dataset and
attribute but the time of the run, logs and namelists but times and paths. ρ₁ and ρ₂ of ³He (60 MeV, 180°) take
25 min with one thread and were compared with 16 threads: the file of 4.3 GB differs in 140 bytes, by
at most 5.6e-17 (the reduction over threads in ρ₁ named above); the Φ file and the logs are identical. The runs
were repeated with the final sources at one thread: the ⁶Li chains and `phi3_solve` against the sources before
with the corrected radial integrals of the section above (270 files; identical but for the flag for uncommitted
sources in six metadata files), Φ of ³He and ³H and ρ₁ of ³H against the sources before (21 files, identical).

**⁴He against the removed ⁴He programs** (a four-nucleon wave function in the antisymmetric basis; the densities
by the inductive construction): `directphi/README.md` has the numbers. Energies agree to the ten digits printed,
the evolved two-nucleon density to 1.7e-10 and the three-nucleon term of the back-transformation to 1.6e-10 of the
largest entry. With the radial integrals before their correction (section above) the three-nucleon term
differed by 2.3e-5, which is how the loss of accuracy was found. The comparison needs the same folder of three-nucleon blocks in both codes: with blocks computed
again, which are rotated among degenerate states for N ≥ 17 (`directphi/README.md`), the three-nucleon term comes
out different by 2e-5, because the SRG files refer to the states they were made with.

**⁴He against the downloaded files** (Λ = 450 MeV, bare; N_max = 14, ħω = 24 MeV, E = −28.1054 MeV against
−28.296 MeV experimental): the two-nucleon density with the transformation
undone differs from the downloaded file by 0.104 of 2.79 at 133 MeV, 60° and by 0.114 of 2.97 at 132 MeV, 0°
(3.7 % and 3.8 %; rms 1.1e-4), in both cases in the ³S₁ diagonal at the first momentum point p12 = 0.0017 fm⁻¹. The
files of the removed programs (N ≤ 20, ħω = 32 MeV, E = −28.2560 MeV) have 3.7 % and 3.9 %, and the record of that
calculation (`hobasis/README.md`) assigns 2.3 % to a jump of the downloaded files at their first momentum point
and the rest to the resolution of the oscillator basis. The new and the old files differ by 1.4e-2 and 1.6e-2
(rms 2.5e-5 and 2.8e-5), which is the difference of the two model spaces. As in that record, the entries with
m12′ ≠ m12 of the downloaded ⁴He files are below 3e-7, while ours reach 2e-3 at 60°. The direction of q is the one
of the ³He and ³H files (`QDIR=1` of `directphi/run_rho2.sh`); the ⁶Li files have the opposite one. Filed:
`densities-4He/2Ndensities/133MeV/60deg/generated-back3N/` and `132MeV/generated-back3N/` (names with
`Ntotmax14omegaH24`), and the Φ file in `densities-4He/Phi/`.

## Summary by folder

| Folder | Content |
|---|---|
| `SPEC.md` | conventions, file formats, reference values |
| removed: `densfiles/` | verification of the downloaded files, density index, downloaded one-nucleon files |
| `nn/` | SMS N⁴LO⁺ potential tables for np, pp, nn (`README.md` there): E_d = −2.223288 MeV, a_np(¹S0) = −23.7409 fm; pp/nn ¹S0 constants refitted |
| `faddeev/` | bound-state solver (`README.md` there): benchmarks MT I-III, MT-V, Reid; numerical accuracy 0.01 keV (³H), 0.06 keV (³He) |
| `tnf/` | N²LO three-nucleon force (`README.md` there): partial-wave matrix elements against a direct evaluation of Eq. (1) of arXiv:2012.12396; normalisation (2π)⁻⁶ assumed, supported by ⟨V_3N⟩ only |
| `run/` | production inputs `inputs/sms450_<nuc>_<set>.nml`; wave functions `output/sms450_<nuc>_<set>_{faddeev,full}.wf` when run by hand (the sensitivity and preliminary inputs are removed) |
| `dens/` | modules for Φ, ρ_1 (K = 0, 1), ρ_2 from the wave function, compiled into `construct/`, and `compare.py`. Removed: the program `he3dens`, the checks of the Makefile, the scripts other than `compare.py`, `results/`. State before the removal: (`he3dens`; kernels in `src/phi_rho.f90`, shared with `construct/`; successor step Φ_2 = C(Φ_1, Φ_1) in `src/successor.f90`, `make check-successor`; `make check`: routines taken from the kernel code); comparison with the files (`compare.py`, `deviation.py` [deviations in units of the largest value], `run_onebody.py`, `channel_norms.py`); results in `results/` |
| `srg/` | SRG evolution of the NN potential file and of the transformation U_λ (`srg_nn`). Removed programs: deuteron benchmark, transformation back of a three-nucleon wave function at the two-nucleon level ("SRG-and-back", arXiv:2512.15454); triton test with the NN force only (`README.md` there). Induced three-nucleon force and ⁴He: `hobasis/` |
| `hobasis/` | oscillator-basis modules and the programs `a3_tnf`, `vnn_avg`, `rho2_table` (until 7 Dec 2026 part of `rho2_ind`) of the ⁴He and ⁶Li chain. Removed programs: ⁴He in the Jacobi oscillator basis with NN and 3N forces evolved to λ = 1.88 fm⁻¹ (three-nucleon evolution per channel in the oscillator basis), no induced four-nucleon force; one-nucleon density (form factor and spin-orbit function) transformed back with clusters of up to three nucleons and compared with the 83 downloaded ⁴He files: evolved 3.0e-4, transformed back against bare 2.5e-4 of the largest entry (bare files divided by their norm 0.99915; 8.8e-4 as they are); E = −28.256 MeV against −28.310 MeV (`README.md` there) |
| `directphi/` | ⁴He and ⁶Li solved for Φ₃ (3 ≤ A ≤ 7), the standard route: tables of antisymmetric states of up to four nucleons, Lanczos solver, ρ₃(q), Φ₂, ρ₂(q), natural states with the three-nucleon SRG transformation undone. ħω = 24 MeV: ⁶Li E = −27.1563, −28.2550, −28.8506, −29.1988 MeV for N_max = 6, 8, 10, 12; equal to `inductiveN/` at N_max 6 and 8 (energy to all digits printed, Φ₃ and densities to 3e-10). ⁴He E = −28.1054 MeV at N_max = 14; equal to the removed ⁴He programs (energy to all digits printed, densities to 2e-10) (`README.md`, `INTERFACE.md` there) |
| removed: `inductiveN/` (description: `inductiveApproach/`) | General A through the wave function: antisymmetric Jacobi oscillator bases for any number of nucleons, successor chain Φ₁ → Φ₂ → Φ₃ with antisymmetric spectator clusters, densities of one, two and three nucleons. ⁶Li (J = 1⁺, T = 0), N_max = 6, ħω = 32 MeV: E = −25.4814 MeV, 2647 states, ρ₃ = 432 natural states (29 MB); run 27 s after 8 min of tables. ⁴He energy equal to `hobasis/` to all digits (`README.md` there) |
| `tests/` | `run_tests.py`: bound states of the built-in potentials against published values, force matrix by two routes, Φ₃, Φ₂, Φ₁ of three, four and six nucleons with an oscillator force against the exact energies and form factors; warnings and refusal of files that do not fit (`checks`, `convergence`, `srg`, `scripts`, `construct`), repeated steps of `generateDens.py` (`driver`); the form of the sources (`sources`); no input files needed |
| `phi/` | `phi_io.py`: file of Φ_3 (HDF5) from a wave function, readers of Φ_3 and of the earlier Φ_2 = Φ_1 files (`README.md` there) |
| `construct/` | Fortran `constructPhi(energy, angle, Z, N, Phi [, save])` and `constructRho(energy, angle, Z, N, Phi, n, rho [, save])`, driver `construct` (`--inductive`: Φ_2 by the successor step, "gen. inductive"; default "gen. classic"); store in `~/.dens-saved` only with `save`; Lebedev–Laikov directions, `CG` and radial map of the kernel code; ³H at 60 MeV, 180°: ρ_1 to 2.1e-5, ρ_2 to 6.1e-5 of the largest value; ³He at 132 MeV, 60°: 2.8e-5, 1.2e-4 (`README.md` there) |
