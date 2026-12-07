# inductiveN: the route through the wave function of all A nucleons

**This is the README of the folder `inductiveN/` as it stood on 7 Dec 2026, when the code was removed from the
repository.** The code, its inputs and tools are in the history (`git log --diff-filter=D --name-only -- inductiveN`).
The method is written up in `inductiveN.tex` of this folder. Paths are those of that date: `../directphi` is
`directphi/` of the repository, and of the files named there `tower_test`, `compare.sh` and `run_timing.sh` were
removed as well.

Cost for ⁴He, from the overview of the repository at that date (16 threads, 32 cores, 62 GB):

**⁴He**, N_max 10, ħω = 24 MeV, the route through the wave function (`inductiveN/nucl_rho`; 384 states,
E = −28.0966 MeV):

| n | Φ_n: time, file | Φ_n → ρ_n: time | total | ρ_n |
|---|---|---|---|---|
| 1 | 0.3 s (tables 0.1 s, Hamiltonian and its lowest state 0.2 s; Φ₁ itself < 0.05 s); 14 kB | < 0.05 s | 0.3 s | 0.2 kB |
| 2 | < 0.05 s; 73 kB | 0.1 s | 0.4 s | 0.53 MB |
| 3 | < 0.05 s; 14 kB | 0.1 s | 0.5 s | 451 MB |

The whole program takes 0.7 s and 0.5 GB.

The antisymmetric Jacobi oscillator states of all A nucleons are built, the Hamiltonian is diagonalised in them, and
the amplitudes follow from the wave function by the successor chain Φ₁ → Φ₂ → Φ₃ with antisymmetric spectator
clusters (`nucl_rho`; general A, J, T, n). This was the standard route until 5 Dec 2026. It is replaced by the
direct solution for Φ₃ in `../directphi`, which gives the same energies, amplitudes and densities (3e-10 or better
at N_max 6 and 8) without the tables and the Hamiltonian of six nucleons: 41 s and 1.8 GB at N_max 8, against
19.5 min and 54 GB here. For ⁶Li this route stops at N_max 8; the direct one has reached N_max 12.

It is kept for two things:

- as the reference of the direct route (`../directphi/compare.sh`, `../directphi/README.md`; since 6 Dec 2026 the
  direct route also gives Φ₁ and ρ₁(q), equal to those of this route to 9e-12);
- nuclei and states other than the ground state of ⁶Li (`input/he4_N8.nml`, `input/he3_N20.nml`,
  `input/h3_N8_n2.nml`; `istate`). For A ≤ 4 this route is the natural one: the basis of all A nucleons is small
  (⁴He, N_max 10: 384 states, the whole chain with ρ₁(q), ρ₂(q), ρ₃(q) in 1 s; `run_timing.sh`).

What both routes use is in `../directphi`: the modules `jtower`, `clusterop`, `h3mod`, `sstep`, `rhoq`, the programs
`rho3_export`, `rho2_from3`, `a3_srg_t`, `tower_test`, the tools for the density files, `INTERFACE.md` (files for
the kernel code) and the three-nucleon SRG files at ħω = 24 MeV. `make` here compiles the modules from
`../directphi/src` and builds `nucl_rho` alone. The results below are those of this route; run for ⁶Li
(J = 1⁺, T = 0), N_max = 6, on 3 Dec 2026.

## Result (⁶Li, N ≤ 8 = N_max 6, ħω = 32 MeV, SRG λ = 1.88 fm⁻¹ at the three-nucleon level)

| quantity | value |
|---|---|
| antisymmetric states, levels 2 … 6 (N ≤ 8) | 90, 1527, 10 494, 20 827, 2647 (J = 1⁺, T = 0) — all blocks equal to the exact counts |
| E for N ≤ 2, 4, 6, 8 | +5.7214, −14.1340, −21.8578, −25.4814 MeV (experiment −31.99; not converged, see limits) |
| ⟨T⟩ (evolved state) | 103.5180 MeV |
| Φ₁, Φ₂, Φ₃ | 16 195, 41 591, 55 690 amplitudes (0.45 MB for Φ₃) |
| ρ₃ | 23 three-nucleon channels (J_a = 1/2 … 11/2); weight T_a = 1/2: 0.800000, T_a = 3/2: 0.200000 (exact: 4 of 20 triples) |
| natural states of ρ₃ | 432 (rank of ρ₃); first 10, 50, 100, 200: 0.9455, 0.9945, 0.9986, 0.9998 of the weight |
| ⟨T⟩ with the SRG transformation undone (three-nucleon level) | 119.3237 MeV |

Time on this computer (24 threads): three-nucleon evolution T₃ = 3/2, ten channels: 7 min (once); tables of
fractional parentage A = 4, 5, 6: 8 min (once, 1.4 GB); ⁶Li run: 27 s, of which Hamiltonian 21 s, chain 0.1 s,
check 5 s; export 2 s. Files for the kernel: 29 MB.

## ħω = 24 MeV, N_max = 6 and 8, momentum transfer q ≠ 0 (3 Dec 2026)

| quantity | N_max = 6 (N ≤ 8) | N_max = 8 (N ≤ 10) |
|---|---|---|
| E (N cuts 2, 4, 6, 8, 10) | −9.0728, −19.7139, −24.8904, −27.1563 MeV | … −28.2550 MeV |
| states of ⁶Li; natural states of ρ₃ | 2647; 432 | 12 348; 932 |
| tables A = 4, 5, 6 (once) | 21 s (was 8 min), 1.4 GB | 11 min 20 s, 21 GB, 31 GB peak |
| ⁶Li run (Hamiltonian, chain, ρ₁(q), ρ₂(q), ρ₃(q)) | 14 s, 3.6 GB | 8 min 13 s, 54 GB peak (Hamiltonian) |
| ρ₃(q) moments; between natural states | 0.68 GB; 71 MB | 5.1 GB; 481 MB |

ħω = 24 was chosen from a scan with the NN force alone (N_max 0 … 6, ħω 12 … 32; minimum at 20, last step 2.1 MeV
at 20–24 against 3.1 MeV at 32) and from the bare triton (N ≤ 36: 26 keV above the N ≤ 40 value at ħω = 24, 86 keV at
20). Three-nucleon evolution at ħω = 24 (`../directphi/run_srg_om.sh 24 24`, files `../directphi/output/om24/`): 11.5 min for 9 × 2 channels.

Speed-ups: antisymmetric states as A·X for d + 8 random vectors X (A = antisymmetriser, d = Tr A), orthonormalised by
Cholesky, instead of a full diagonalisation of A; lifting of operators with direct matrix products; three-nucleon
SRG with a Dormand–Prince 5(4) integrator in integrating-factor form (`../directphi/src/srg_dp.f90`; 33 steps, 71 s for the
largest channel against 63 steps, 384 s; H(λ) equal to 5e-8 MeV, U to 9e-11).

## Two-nucleon density for Compton scattering, 60 MeV, 125° (3 Dec 2026)

Files in `output/compton60/`, layout of the downloaded file `…/densities-6Li/2Ndensities/60MeV/…125deg…lambda450-
lambdaSRG1.880setNtotmax14omegaH18…h5` (its q = 0.5394158690544838 fm⁻¹, pair j12 ≤ 2), names `twobody-6Li.060MeV-
125deg.dens-…setNtotmax{10,08}omegaH24-inductive-{qrev,qrev-backpairs,qrev-back3N}.h5` (N_max 8, 6).

- q orientation: the downloaded ⁶Li (NCSM) two-body files take q opposite to the ³He/⁴He files that `rho2_ind`
  follows. `../directphi/tools/rhoq_to_rd.py … QDIR = −1` multiplies each block by (−1)^L: the entries with Δs12 = ±1 go from
  correlation −0.975 to +0.975 with the file, no other entry changes.
- The downloaded files have the SRG transformation undone (run-den: λ_SRG 2.236 and 1.880 files equal row by row,
  0.94–1.01). Evolved density against them: S–D entries 0.51 (N_max 8), 0.49 (6), the pattern of evolved against
  back-transformed ⁴He (0.41). Hence:
  - `backpairs`: ρ₂[U₂] (`../he4/rho2_ind` load + `ufile` = `../he4/output/u_sms450_fine_4He_srg1.88.bin`,
    homega 24, npair 80);
  - `back3N`: 4 ρ₂[U₃] − 3 ρ₂[U₂] as `back3N` of ⁴He. ρ₂[U₃] = pair inside the transformed triples, from
    `rho2_from3` (all ranks of ρ₃(q) between the transformed natural states, shift exp(−i q·y/3) of the third
    nucleon, pair j ≤ 2; 57 s at N_max 8); combined by `../directphi/tools/combine_2n_tables.py`.
- Against the downloaded density (fit ours = c × file per class, N_max 8 / 6):

  | | evolved | backpairs | back3N |
  |---|---|---|---|
  | S–S | 1.057 / 1.069 | 1.046 / 1.057 | 0.977 / 0.989 |
  | S–D | 0.509 / 0.492 | 1.045 / 1.042 | 1.036 / 1.037 |
  | Δs12 = ±1 | 0.95 / 0.91 (after qrev) | 0.96 / 0.92 | 0.87–0.90 / 0.84–0.88 |

- Checks of `rho2_from3`: with the untransformed states equal to the pair density of `nucl_rho` in every block
  (K, L, k) to 5e-14 at q → 0, 0.539, 2 fm⁻¹; multipoles of the third nucleon λ ≤ 6 against ≤ 12: 2e-12.
  HDF5 read back against the tables: 3e-8 (single precision of the reader).
- Three-nucleon density at the same point: `threebody-6Li.060MeV-125deg.Nmax08omegaH24-{nat,evo}.rho3.bin` with
  the states files (`../directphi/tools/rho3q_at.py`, `../directphi/INTERFACE.md`).
- All ten angles of the stored 60 MeV results (1, 40, 55, 75, 90, 110, 125, 145, 159, 180°; 4 Dec 2026):
  `./run_rho2_back3N.sh THETA` runs the chain above for one angle (N_max 8, `back3N`; 2.5 min on 8 threads; at 125°
  equal to the file of 3 Dec to 7e-15). Against the downloaded files the correlation of all entries is 0.997.
- Filed copies (`../file_generated.py`, convention in `../README.md`, section Filing):
  `densities-6Li/2Ndensities/60MeV/generated-back3N/twobody-6Li.060MeV-TTTdeg.dens-generated-back3N-…
  setNtotmax10omegaH24.denshash=<sha256>.v2.0.h5`; three-nucleon files in `3Ndensities/60MeV/generated-{nat,evo}/`,
  the moments for all q in `{1N,2N,3N}densities/generated-store/`, Φ₁…Φ₃ in `Phi/`. Compton results on them:
  `COMPTON-RESULTS-FROM-DENSITIES/results-6Li/{2bod,3bod}/60MeV/generated-*/`.

## Checks

1. Antisymmetriser eigenvalues 0 or 1 to 5.7e-15; number of antisymmetric states per (N, J, T) equal to the exact
   count (Slater determinants minus centre-of-mass excitations, `../directphi/tools/count_states.py`) for all 353 blocks of
   levels 2–6 (`logs/tower_6Li_N8.log`).
2. ⁴He with the same code (`input/he4_N8.nml`): E = −28.13356168 MeV for N ≤ 8, and every N cut, equal to
   `../he4/he4_solve` (different scheme) to all digits printed.
3. Three nucleons, N ≤ 20: −8.41758829 MeV, equal to the log of `a3_srg`.
4. Chain (⁶Li; also ⁴He, ³H): norm of Φ₁, Φ₂, Φ₃ equal to 1 to 4e-15 (a wrong recoupling or rotation loses norm in
   the projection on antisymmetric states); ⟨T⟩ from ρ₂ and from ρ₃ equal to that of the wave function to 2e-13 MeV;
   E from ρ₃ equal to the eigenvalue to 4e-15 MeV.
5. ρ₃ of the chain (active nucleons 4, 5, 6; spectators antisymmetric) against the density of the nucleons 1, 2, 3
   obtained by removing nucleons 6, 5, 4 with the tables alone (`rho_lower`, no recoupling): largest difference
   1.1e-15 (largest element 0.27).
6. Exported files (`../directphi/tools/read_rho3.py`): trace 1; ⟨T⟩ from the files without transformation equal to the wave
   function value (27.518828 and 103.518025 MeV); states orthonormal to 2.5e-12.
8. Files read by the three-nucleon kernel code `threebody` of the notes project (3 Dec 2026; π⁻, units 10⁻³/m_π):
   state norms 0.99999998 (three nucleons), 1.0000000008 (⁶Li); pair (1,2) and pair (3,2) operators equal to 11
   digits (tests phases, oscillator lengths, coupling order of `../directphi/INTERFACE.md`). Three-nucleon test file: double
   scattering a(1a) = −26.976, three-nucleon diagram (Eq. 12 of the pion paper, three choices of the middle nucleon)
   a(3) = −4.418; Faddeev wave functions: ³He −26.752, −4.267; ³H −26.864, +4.367. ⁶Li: Eq. (12) gives 8.8e-20
   (isovector, null test); double scattering from ρ₃ as a pair operator a(1a) = −91.57; 15 s.
7. Three-nucleon evolution T₃ = 3/2: |U Uᵀ − 1| ≤ 2.1e-12, |U H Uᵀ − H_λ| ≤ 2.3e-9 MeV (`logs/a3_srg_T3_*.log`).
9. Tables by projection: block dimensions equal the exact counts (N ≤ 8 and N ≤ 10); level-4 subspaces equal those of
   the diagonalisation to 2.9e-15; |A s − s| ≤ 3.1e-11; ⁶Li energies at every N cut and natural-state weights
   identical to the old tables (8 digits, 4e-16).
10. Densities at q ≠ 0 (`../directphi/src/rhoq.f90`; radial matrix elements = exp(−Y) × polynomial, against quadrature 1.5e-10):
    - q = 0 against ρ_n for n = 1, 2, 3: ≤ 2e-15.
    - ⁴He, N = 0: <exp(i q·(R_n − R))> = exp(−q²b²(A−n)/(4nA)) for n = 1, 2, 3 to 10 digits.
    - ⁴He, N ≤ 8: n = 1 equal to F_λ(q) of `../he4/he4_back` to 10 digits.
    - ⁴He, N ≤ 8: n = 2 equal element by element to the reduced densities R^{KLk} of `../he4/rho2_ind` (q = 0.717
      fm⁻¹, 227 blocks) to 2e-16 (`../directphi/tools/compare_rho2q.py`).
    - ⁶Li N_max = 2: G_k^(A−n)(q) = (−1)^k G_k^(n)(nq/(A−n)) for n = 1, 2 and k = 0, 1, 2
      (`../directphi/tools/check_rhoq_pairs.py`) to 4e-15.
    - Exchange symmetry R(a, a′) = (−1)^(J_a−J_a′+K+k) R(a′, a)ᵀ: 6e-17.
    - Part of ρ₃(q) outside the natural states of q = 0: 4e-13 (N_max 6), 2e-15 (N_max 8).
    - All ranks through an independent contraction (`threebodyvia3Ndensity`): the point-nucleon form
      factor from ρ₃(q) with the internal operator exp(i q·(r₃ − R₃)) (all K, odd included) equals that of ρ₁(q),
      per M: 0.53274846139 / 0.52598027448 (M = ±1 / 0) at q = 1 fm⁻¹ (`…Nmax6q_evo`); q = 0.5, 2: 1.2e-7 (coarse grid).

## Method

The modules are in `../directphi/src`; `nucl_rho` is in `src`.

- `jtower`: level n = antisymmetric states of n nucleons expanded in [state of n−1 nucleons] × [nucleon n]
  (table of fractional parentage B = φ₁[β]). Level 3 = states of `../he4/src/a3basis` (the evolution files refer to
  them); level n ≥ 4: eigenvectors with eigenvalue 1 of (1 − (n−1) P_{n−1,n})/n, cos θ_n = 1/(n−1). Blocks are
  cached (`output/tower`; the three-nucleon blocks in `../directphi/output/cfp`); later files refer to these states.
- `h3mod`, `clusterop`: H_A = Σ_triples h₃, h₃ = (3/(A(A−2))) T₃ + (1/(A−2)) [V_NN + V_C] + V_3N, carried from
  level 3 to level A with the tables. V_3N = H₃(λ) − T₃ − V_NN(λ) per channel (J₃ ≤ 9/2; T₃ = 1/2 from
  `../he4/output/srg3_4He_sF_*`, T₃ = 3/2 from `output/srg3_T3_*`).
- `sstep`: Φ_n in the basis |[s, (l_r J_a) G] J, [T_s T_a] T⟩; step = parentage of the spectator cluster,
  recoupling (6j, 9j), rotation of two Jacobi momenta, cos β = √(n(A−n−1)/((n+1)(A−n))), projection on the
  antisymmetric states of n+1 nucleons. ρ(a′, a; MT_a) = Σ Φ Φ with two isospin Clebsch–Gordan coefficients.
- `rho3_export`: natural states of ρ₃ per channel, back-transformation U₃ᵀ on the active index, expansion in jj
  states. ρ₃ on a momentum mesh is never formed.
- `rhoq` (`qmom = .true.`): ρ_n(q) for every n of the chain, all ranks, as q-independent moments C_p
  (R = exp(−Y) s^L Σ_p Y^p C_p); `rho3_export … RHOQ` writes them between the natural states (`../directphi/INTERFACE.md`).

## How to run

    D=../directphi
    make -C $D && make                     # a3_srg_t tower_test rho3_export rho2_from3 there, nucl_rho here
    ./run_srg_t3.sh 24                     # T3 = 3/2 evolution at hbar omega = 32, ten channels (once)
    ./nucl_rho input/li6_Nmax6.nml         # tables (first time), wave function, chain, density
    $D/rho3_export output/li6_Nmax6_rho.bin ../he4/output/srg3_4He_sF output/srg3_T3 output/li6_Nmax6_nat nat 1e-12
    python3 $D/tools/read_rho3.py output/li6_Nmax6_nat
    $D/run_srg_om.sh 24 24                 # evolution T3 = 1/2 and 3/2 at hbar omega = 24 (once)
    ./nucl_rho input/li6_om24_Nmax6q.nml   # with qmom = .true.: also OUT_rhoq_n1..3.bin
    $D/rho3_export output/li6_om24_Nmax6q_rho.bin $D/output/om24/srg3_T1 $D/output/om24/srg3_T3 output/li6_om24_Nmax6q_nat nat 1e-12 - output/li6_om24_Nmax6q_rhoq_n3.bin
    python3 $D/tools/check_rho3q.py output/li6_om24_Nmax6q_nat
    # two-nucleon density at one kinematic point, transformation undone with three-nucleon clusters (j12 <= 2):
    python3 $D/tools/rhoq_to_rd.py output/li6_om24_Nmax8q_rhoq_n2.bin Q 60 125 3 3 RD2.bin 5 -1      # evolved
    $D/rho2_from3 output/li6_om24_Nmax8q_nat_states.bin output/li6_om24_Nmax8q_nat_rho3q.bin Q 60 125 3 3 RDU3.bin 2 -1
    # ../he4/rho2_ind with load = RD2.bin, dump, table, ufile, homega = 24 -> tables 'stored', 'backpairs';
    # load = RDU3.bin -> table 'stored'; then $D/tools/combine_2n_tables.py 6 2 U3TABLE U2TABLE OUT; ../he4/tools/write_2N_h5.py

Namelist `&run`: `ma` (A), `twoJ`, `par`, `twoT`, `twoMT`, `ntot` (N ≤), `nact` (n), `istate`, `omega`, `wcoul`,
`fpot`, `srg1`, `srg3`, `out`, `cfpdir` (default `../directphi/output/cfp`), `towerdir` (default `output/tower`),
`qmom`, `lmaxq`. Other inputs: `input/he4_N8.nml`, `input/he3_N20.nml`, `input/h3_N8_n2.nml`.

## Limits

- ħω = 32 MeV is too large for ⁶Li (N_max = 6 still falling by 3.6 MeV per step); ħω = 24: −28.26 MeV at
  N_max = 8, still falling by 1.1 MeV per step (experiment −31.99).
- SRG at the three-nucleon level: induced four- and more-nucleon forces are left out, in the Hamiltonian and in
  the back-transformation of ρ₃.
- T₃ = 3/2 channels: evolved with the NN force only (no initial three-nucleon force; `a3_tnf` has T = 1/2 only).
- Channels J₃ ≥ 11/2: no induced three-nucleon force, states not transformed back (weight 1.0e-5 in ρ₃).
- Coulomb force: weight 1/3 in isospin-1 pairs, not evolved; right for T = 0 only.
- Density at q ≠ 0: the operator shifts the centre of mass of the active cluster only (exp(i q·(R_n − R))); the
  kernel supplies the operator inside the cluster. ρ₁(q), ρ₂(q) of ⁶Li are written in the basis of the tower only
  (`OUT_rhoq_n1/2.bin`), without SRG back-transformation and not yet in the layout of the two-body density files.
- n = A − 1 is the largest n of the chain; n = A is the projector on the state.
