# directphi: the ground state solved for the amplitude Φ_n

The standard route of this repository to the amplitudes and densities of ⁴He and ⁶Li. `phi3_solve` finds the
ground state as the amplitude Φ₃(a | s, n_r l_r) with three active nucleons, without building the basis or the
Hamiltonian of the A nucleons; `phi3_dens` then gives ρ₃(q), Φ₂ = SᵀΦ₃, ρ₂(q), Φ₁ = SᵀΦ₂ and ρ₁(q). Only Φ₃ is
solved for; the other amplitudes are one transposed step each. The idea and its algebra are in `IDEA.md`.

The folder was written for ⁶Li (J = 1⁺, T = 0), and most of this file is the record of that work. Since 8 Dec 2026
the programs take 3 ≤ A ≤ 7 (Φ₂ and Φ₁: A ≤ 6), and since 19 Dec 2026 the solver takes any A and any number of
active nucleons (section "Any split n | A − n"); the section "⁴He and three nucleons" has what changed and the
checks.

The route it replaced on 5 Dec 2026 goes through the wave function of all six nucleons and the chain
Φ₁ → Φ₂ → Φ₃. It is called the inductive route below and is the reference for the tests here. Its code
(`inductiveN/`) was removed from the repository on 7 Dec 2026; `../inductiveApproach/` describes it.

At every N cut the energy, and at N ≤ 8 and N ≤ 10 the stored Φ₃ of the inductive route, are reproduced to
rounding. N ≤ 10 (N_max 8) takes 51 s and 1.7 GB from scratch, against 19.5 min and 54 GB on the inductive route.
N ≤ 12 (N_max 10): E = −28.8506 MeV in 4 min and 5.7 GB; N ≤ 14 (N_max 12): E = −29.1988 MeV in 26 min and
25.9 GB. Both come with ρ₂(q), ρ₃(q) and two-nucleon density files at ten angles, which are filed, and with the
Compton cross section computed from them (below).

## What is in this folder

Since 7 Dec 2026 the folder holds what `../generateDens.py` runs. Removed then, and
in the history of the repository (`git log --diff-filter=D --name-only -- directphi inductiveN`): the test program `tower_test`, the
folders `checks/`, `exchange/` and `input/` (example namelists), the scripts `compare.sh`, `run_compton2n.sh`,
`run_guard.sh`, `run_timing.sh`, `run_watch.sh`, and the tools `count_states.py`, `compare_towers.py`,
`compare_srg.py`, `compare_rho2q.py`, `check_rhoq_pairs.py`. The sections below name them where the numbers were
made with them.

| file | content |
|---|---|
| `src/jtower.f90` | tables of antisymmetric states of 2 … A nucleons (coefficients of fractional parentage) |
| `src/clusterop.f90`, `src/h3mod.f90` | operators of a cluster carried through the tables; the Hamiltonian h₃ of three nucleons |
| `src/phiamp.f90` | the amplitudes Φ_n: type, layout of the sectors, norm |
| `src/step3.f90` | the step Φ_n → Φ_{n+1} and its transpose, in parallel, with the coefficients kept |
| `src/clusterdens.f90` | ρ_n at q = 0 |
| `src/phi3_solve.f90` | the solver for Φ_n (n = 3 by default; any split n \| A − n whose clusters have tables; densities for ⁴He and ⁶Li) |
| `src/rhoq.f90`, `src/rhoq_stream.f90` | ρ_n(q) for all q as q-independent moments; the same written one channel after the other |
| `src/phi3_dens.f90` | ρ₃, ρ₃(q), Φ₂, ρ₂(q), Φ₁ and ρ₁(q) from a Φ₃ file |
| `src/rho3_export.f90` | natural states of ρ₃ with the SRG transformation undone, ρ₃(q) between them (files of `INTERFACE.md`) |
| `src/rho2_from3.f90` | pair density inside the transformed triples |
| `src/a3_srg_t.f90`, `src/srg_dp.f90`, `run_srg_om.sh` | three-nucleon SRG in the oscillator basis; files `output/om<ħω>/`. The last argument of `a3_srg_t` names another block folder than `output/cfp`. The files end with a checksum of the bare NN potential and the isospin; `a3_srg_t check FILE TWOT POTBARE` tests a file made before they did |
| `src/a3_freqconv.f90`, `src/dilation.f90`, `run_freqconv.sh` | SRG files carried to another ħω (section "Three-nucleon SRG at another oscillator energy") |
| `src/srg3file.f90` | the header of the SRG files (versions 1 and 2) |
| `tools/read_rhoq.py`, `tools/rhoq_to_rd.py`, `tools/combine_2n_tables.py` | reader of the moment files; conversion to the layout of the two-nucleon files (called by `run_rho2.sh`) |
| `tools/read_rho3.py`, `tools/check_rho3q.py`, `tools/rho3q_at.py` | reader and checks of the files of `INTERFACE.md`; ρ₃ at one kinematic point |
| `tools/check_srg3.py` | tests that a three-nucleon SRG or force file is complete and the one wanted (called by `run_srg_om.sh` and `run_freqconv.sh`, which make it again otherwise) |
| `run_rho2.sh` | two-nucleon density file at one angle |
| `IDEA.md`, `INTERFACE.md` | the idea and its algebra; the files for three-nucleon operators |

Also needed: the modules `kinds`, `sysutil`, `lapack_interfaces`, `quadrature`, `angmom` of `../faddeev/src`, `fastla`, `ho_lib`, `pairme`,
`a3basis` of `../hobasis/src` and `srg_flow` of `../srg/src` (compiled from their place), the NN potential in the
oscillator basis and the programs `a3_tnf` and `rho2_table` of `../hobasis`.

## What the program does

- **Tables.** `tower_build` of `src/jtower.f90` builds levels 1–4 of the tower (antisymmetric states of two,
  three and four nucleons), with the isospins of the six-nucleon tower (`twoTA = 2T + A − 4`). Then `tw%amax` is set to
  A = 6, so that the step uses the kinematics of six nucleons. No table of five or six nucleons is made.
- **h₃.** `h3_build` of `src/h3mod.f90`: T₃ / 8 + (V_NN + V_C) / 4 + V_3N per three-nucleon channel,
  N ≤ N_cut. It acts on the active index a; the truncation N_a + N_s + 2n_r + l_r ≤ N_cut is the one of V, so h₃ is cut
  to the model space as on the inductive route.
- **V and W.** V = sectors of Φ₃ (`phi_alloc` for n = 3), W = sectors of Φ₄ (n = 4). Vectors are flat arrays.
- **S and Sᵀ.** `src/step3.f90` is the step Φ_n → Φ_{n+1} (operations: header of the file). It is split into units
  (spectator frame, active block) that run in parallel, largest first; every thread adds into its own copy of the
  output. Sᵀ uses the same coefficients and runs the contraction with the two tables in the opposite direction. The
  coefficients (lists, 6j/9j, rotation, isospin) are computed once and kept (`cache = .true.`, 22 MB at N ≤ 8, 0.58 GB at
  N ≤ 12). Without them 85 % of an application is spent recomputing them.
- **Q, P, H.** Q = SᵀS, P = Q(1 − 2Q)(1 − 6Q)/5 (three applications of Q; since 19 Dec 2026 one, section "One Q per
  step" below), H = 20 P (h₃ ⊗ 1) P. For other A:
  Q has the eigenvalues Q_k = 1 − k(A − k + 1)/((n + 1)(A − n)), k = 0 … min(n, A − n), with n = 3. On a vector
  antisymmetric in the active nucleons and in the spectators, Q = (1 − X/(A − n))/(n + 1), with X the sum of the
  exchanges of an active nucleon and a spectator. X is fixed on each representation [2^k 1^(A−2k)] of S_A that occurs,
  and k = 0 is the antisymmetric one. P = ∏_(k≥1) (Q − Q_k)/(1 − Q_k), H = C(A, 3) P (h₃ ⊗ 1) P. `phi3_solve` takes
  3 ≤ A ≤ 7 (spectators of Φ₃ and Φ₄ in the tables of levels 0–4); A = 3: no spectator and no step, P = 1, H = h₃;
  A = 4: Q_k = 1, 0, so P = Q; A = 5: Q_k = 1, 3/8, 0; A = 7: 1, 9/16, 1/4, 1/16.
- **mode = 'dense'.** S, Q and 20 h₃ ⊗ 1 are applied to unit vectors to give matrices. The program then prints:
  - the spectrum of Q, with the multiplicities of 0, 1/6, 1/2, 1;
  - P² − P and the trace of P;
  - the lowest eigenvalues of P H P on all of V, and of H on the eigenspace Q = 1;
  - Sᵀ against the transpose of S.
- **mode = 'lanczos'.** Lanczos iteration for P H P, started from P r (r random), with full reorthogonalisation; one
  step = one h₃ and three Q (six step applications). It stops when the residual estimate is below `tol` (MeV). Then
  it checks the vector (|Qφ − φ|, 20⟨φ|h₃ ⊗ 1|φ⟩, |P H φ − E φ|) and compares it sector by sector with the Φ₃ file
  `refphi`.
- **Output.** `OUT_phi.bin`, the eigenvector (layout: header of `src/phi3_solve.f90`; the same as the Φ₃ file of the
  inductive route).

The type of the amplitudes with `phi_find` and `phi_alloc` is the module `phiamp`, used by the solver, by the step and
by the densities. Until 7 Dec 2026 `step3` held a copy of it and of the step of the module `sstep` of the inductive
route; `sstep` without the step is now `clusterdens`.

## How to run

    make
    python3 ../generateDens.py phi 6Li --Nmax 8      # writes the namelists and runs phi3_solve and phi3_dens
    python3 ../generateDens.py phi 4He --Nmax 14     # the same for ⁴He
    ./phi3_solve NAMELIST                             # by hand

`generateDens.py` keeps its namelists and logs in `6Li-output/work/<parameters>/` (`solve.nml`, `dens12.nml`,
`dens3.nml`, `dens3nat.nml`); they are the examples for runs by hand. The namelists `input/…` named in the sections below were
removed.

Namelist `&run`:

| variable | meaning |
|---|---|
| `ma`, `twoJ`, `par`, `twoT` | the nucleus |
| `ntot` | N cut |
| `omega`, `wcoul` | oscillator energy in MeV; weight of the Coulomb force in the isospin-1 pairs (1/3 for T = 0) |
| `fpot` | NN potential on the fine momentum mesh, charge-averaged and evolved (`../hobasis/output/vnn_sms450_fine_4He_srg1.88.bin`; the name is historical, the file is the average for T = 0). `oscillator`, `oscillator:C` or `oscillator:C:V0`: no file, the pair force C ħω ρ²/A − V0 of the tests, for which E = (N₀ + 3(A − 1)/2) ħω √C − V0 A(A − 1)/2 |
| `srg1`, `srg3` | prefixes of the three-nucleon SRG files for T₃ = 1/2 and 3/2 (`output/om24/srg3_T1`, `output/om24/srg3_T3`, written by `run_srg_om.sh`, or files of `run_freqconv.sh`) |
| `cfpdir`, `towerdir` | caches of the three- and four-nucleon tables, `output/cfp` and `output/tower`. The program stops if the three-nucleon SRG files were made with other states than those of `cfpdir` or have another λ, or if one for J ≤ 9/2 is missing. A tower file made with other three-nucleon states is made again |
| `out` | prefix of the output files |
| `mode` | `dense` or `lanczos` |
| `nlanc`, `every`, `tol` | Lanczos: largest number of iterations, steps between convergence checks, residual in MeV. After `nlanc` steps without convergence the vector is written all the same, with a line `WARNING: not converged` |
| `refphi` | Φ₃ file to compare with |
| `eref` | reference energy, only printed |
| `cache` | keep the coefficients of the step |
| `swap` | A = 6: P = (1 − W)/2 · (6Q − 1)/5 with the exchange W of the two triples (default `.true.`) |
| `qrows` | Q with one projection per block of level 4 (default `.true.`; needs `cache`) |
| `nact` | number n of active nucleons, 3 … A (default 3); section "Any split n \| A − n" |
| `toptable` | build the table of level n + 1 also where only Q needs it (default `.false.`: mode `lanczos` with `cache` and `qrows` uses the product level, no table) |
| `capn` | tables only up to the quanta that the model space can hold (default `.true.`) |
| `capch` | with `capn`: that limit for every channel of the tables separately (default `.true.`) |
| `hlazy` | h_n not lifted beyond level n − 1; the last lift is done inside every application of H (default `.false.`; little gain) |
| `pcut`, `pclean` | P inside the iteration with the roots k ≤ 3 only (default `.true.`); first interval in steps between the cleanings of the other roots (6); section "Memory of the solver" |
| `lbasis` | Lanczos vectors: `'disk'` (default; a file `OUT_lanczos<process id>.tmp`, deleted at the end), `'memory'` (all kept, full reorthogonalisation), `'twopass'` (no file, the iteration twice) |
| `single` | storage in single precision, arithmetic in double precision; letters `t` tables (converted where a level is loaded for the iteration; the files stay in double precision), `h` cluster Hamiltonian h_n, `c` coefficients of the step, `l` Lanczos basis with `lbasis = 'memory'` (the eigenvector gets P once more), `a` accepted, no effect. E moves by a few 10⁻⁶ MeV, \|Qφ − φ\| rises to about 10⁻⁸; with `t` or `c` the Lanczos iteration stops at a residual of max(`tol`, 10⁻⁵ MeV) (default `''`: all double precision) |
| `nthreads` | number of threads |

Paths are relative to this folder. The level-4 tables in `output/tower` take 4.0 GB for N ≤ 12 and 20 GB for
N ≤ 14. They can be deleted and are rebuilt in 78 s and 14 min (34 s and 3 min 36 s since 19 Dec 2026). The solver
for A = 4, 5, 6 reads them only with `toptable = .true.`; `phi3_dens` reads them only with `antispec = .true.`.

## Tests (ħω = 24 MeV, SRG 1.88 fm⁻¹ at the three-nucleon level; logs in `output/`)

Dense test, Q and H as matrices:

| N ≤ | dim V | dim W | multiplicities of Q = 0, 1/6, 1/2, 1 | largest distance from {0, 1/6, 1/2, 1} | ⁶Li states (`../inductiveN`) | \|P² − P\| |
|---|---|---|---|---|---|---|
| 2 | 64 | 49 | 15, 34, 12, **3** | 2.9e-15 | 3 | 2.6e-15 |
| 4 | 1 071 | 801 | 270, 510, 243, **48** | 3.6e-15 | 48 | 2.5e-15 |
| 6 | 9 356 | 6 983 | 2 373, 4 317, 2 231, **435** | 4.0e-15 | 435 | 2.5e-15 |

Other A, with the general P (6 Dec 2026; exact counts from `tools/count_states.py`):

| nucleus | N ≤ | dim V | multiplicities of the Q_k (ascending) | largest distance | exact number of states = tr P | E (MeV), `../inductiveN` |
|---|---|---|---|---|---|---|
| ⁵He, 3/2⁻, T = 1/2 | 3 | 294 | 154, 114, **26** (0, 3/8, 1) | 3.8e-15 | 26 | |
| ⁵He | 5 | 2 407 | 1 228, 952, **227** | 4.7e-15 | 227 | −22.11641321, same |
| ⁷Li, 3/2⁻, T = 1/2 | 3 | 526 | 252, 208, 61, **5** (1/16, 1/4, 9/16, 1) | 2.2e-15 | 5 | |

For A = 6 the general P gives the numbers above to all digits printed.

Further dense checks:
- Sᵀ e_j against row j of S: 5.6e-17.
- \|Q − SᵀS\| ≤ 2.8e-16.
- ⟨y, Sx⟩ = ⟨Sᵀy, x⟩ to 2e-15 at every N (random vectors; also with the kept coefficients).

Energies (MeV) against `../inductiveN` (`../inductiveN/logs/li6_om24_Nmax8q.log`, printed to 8 decimals):

| N ≤ | method | three lowest levels / E | `../inductiveN` | Lanczos iterations | \|Qφ − φ\| | residual (MeV) |
|---|---|---|---|---|---|---|
| 2 | dense | −9.07275943, 4.40843269, 18.73930440 | same three | | | |
| 4 | dense | −19.71390327, −9.58295783, −0.76237468 | same three | | | |
| 6 | dense | −24.89037725, −15.87230149, −8.48665525 | same three | | | |
| 6 | Lanczos | −24.8903772481 | −24.89037725 | 35 | 2.2e-15 | 8.6e-10 |
| 8 | Lanczos | −27.1562907431 | −27.15629074 | 45 | 2.4e-15 | 8.9e-8 |
| 10 | Lanczos | −28.2549502469 | −28.25495025 | 55 | 2.6e-15 | 4.6e-9 |
| 12 | Lanczos | **−28.8506192978** | — | 65 | 3.0e-15 | 1.0e-8 |

The lowest eigenvalue of P H P on all of V is the ground-state energy as well (dense test). The other eigenvalues of
P H P there are 0, for the part of V outside Q = 1.

Eigenvector against the stored Φ₃ (same sector labels; the three-nucleon states of level 3 are deterministic, the
four-nucleon tables of this folder were computed independently of those of `../inductiveN`):

| N ≤ | reference | sectors | 1 − \|overlap\| | largest \|φ − sign·φ_ref\| (largest entry) |
|---|---|---|---|---|
| 6 | dense eigenvector of this program | 960 | < 2e-15 | 1.0e-12 (0.29) |
| 8 | `../inductiveN/output/li6_om24_Nmax6q_phi.bin` | 2 970 | 1.6e-14 | 7.1e-11 (0.26) |
| 10 | `../inductiveN/output/li6_om24_Nmax8q_phi.bin` | 7 488 | < 2e-15 | 4.2e-12 (0.25) |

E for N ≤ 2 … 12: −9.073, −19.714, −24.890, −27.156, −28.255, −28.851 MeV; the steps are 2.27, 1.10, 0.60 MeV
(experiment −31.99).

## Cost (12 threads, wall time, peak resident memory)

| N ≤ | dim V | level-4 states | tables (levels 2–4) | coefficients of S | one Q | Lanczos | total | peak memory |
|---|---|---|---|---|---|---|---|---|
| 6 | 9 356 | 2 542 | 0.2 s | 2.8 MB | 0.001 s | 0.1 s | 0.3 s | 0.06 GB |
| 8 | 55 690 | 10 494 | 1.1 s | 22 MB | 0.007 s | 1.2 s | 1.6 s (tables cached) | 0.17 GB |
| 10 | 256 127 | 34 628 | 18–22 s | 126 MB | 0.07–0.15 s | 13–27 s | 51 s from scratch (14 s with tables cached) | 1.7 GB |
| 12 | 976 337 | 97 306 | 78 s (4.0 GB) | 578 MB | 0.71 s | 151 s | 3 min 55 s | 5.7 GB |
| 14 | 3 222 644 | 242 156 | 14 min 4 s (20.3 GB) | 2227 MB | 3.1 s | 11 min 32 s (70 steps) | 25 min 55 s | 25.9 GB |

The ranges at N ≤ 10 come from two runs on a shared machine. N ≤ 14 ran with 16 threads next to ten one-thread
jobs (`input/cmp_new_N14.nml`, log `output/compare/new_N14_scratch.log`).

Inductive route (`../inductiveN/README.md`):
- N ≤ 8: tables A = 4, 5, 6 take 21 s and 1.4 GB; the ⁶Li run 14 s and 3.6 GB.
- N ≤ 10: tables take 11 min 20 s, 21 GB on disk and 31 GB at peak; the run 8 min 13 s and 54 GB at peak (the
  Hamiltonian).

At N ≤ 10 the direct route is about 23 times faster with about 1/30 of the memory. The time of the inductive route is
the five- and six-nucleon tables and the 12 348² Hamiltonian, neither of which exists here.

## Both routes run one after the other (`compare.sh`, 4 Dec 2026)

The same calculation by `../inductiveN/nucl_rho` (`input/cmp_old_N*.nml`, `qmom = .false.`) and by `phi3_solve`
(`input/cmp_new_N*.nml`), 16 threads, nothing else running, `/usr/bin/time -v`. "From scratch" = empty table
folders. Logs and files in `output/compare/`.

    ./compare.sh old 8 scratch;  ./compare.sh new 8 scratch      # then "cached" for the second run
    ./compare.sh new 10 scratch; ./compare.sh old 10 cached
    python checks/compare_phi.py output/compare/old_N10_phi.bin output/compare/new_N10_phi.bin

| N ≤ | route | tables | E (MeV) | wall time | peak memory |
|---|---|---|---|---|---|
| 8 | inductive | from scratch | −27.15629074 | 30.0 s | 4.58 GB |
| 8 | inductive | cached | −27.15629074 | 11.4 s | 3.49 GB |
| 8 | direct | from scratch | −27.1562907431 | 5.9 s | 0.69 GB |
| 8 | direct | cached | −27.1562907431 | 4.8 s | 0.17 GB |
| 10 | inductive | cached (`../inductiveN/output/tower_n10`) | −28.25495025 | 9 min 31 s | 51.2 GB |
| 10 | direct | from scratch | −28.2549502469 | 40.8 s | 1.78 GB |
| 10 | direct | cached | −28.2549502469 | 23.0 s | 1.03 GB |

The tables of the inductive route at N ≤ 10 were not rebuilt (11 min 20 s and 31 GB at peak on 3 Dec 2026).

Φ₃ of the two routes (`checks/compare_phi.py`; differences relative to the largest element):

| N ≤ | entries | 1 − \|overlap\| | Φ₃ | ρ₃(q = 0), summed over the spectators |
|---|---|---|---|---|
| 8 | 55 690 | < 1e-14 | 2.7e-10 | 8.9e-11 |
| 10 | 256 127 | 2.9e-15 | 1.7e-11 | 4.4e-12 |

The differences are those of the Lanczos tolerance (1e-7 MeV in the residual). The rerun of the inductive route
reproduces its stored Φ₃ files to 3e-15.

## Densities at q ≠ 0 from Φ₃, N ≤ 12 and N ≤ 14 (N_max 10, 12) (`phi3_dens`, `run_rho2.sh`, 5 Dec 2026)

`phi3_dens` reads a Φ₃ file and writes the files that `../inductiveN/nucl_rho` wrote after its chain, with the
modules `clusterdens` and `rhoq`:

- `OUT_rho.bin`: ρ₃ at q = 0; printed: trace, E = 20 ⟨h₃⟩ and ⟨T⟩ from it.
- `OUT_rhoq_n3.bin` (`qmom`): ρ₃(q) for all q as moments.
  - With `stream = .true.` the moments are written one outgoing channel after the other (`src/rhoq_stream.f90`),
    so only the blocks of one outgoing channel are in memory. The file holds the same blocks in another order.
  - Test at N ≤ 10 (`checks/compare_rhoq_any.py`): all 8651 blocks equal bit for bit, 0.7 GB in place of 10.9 GB;
    `rho3_export` and `rho2_from3` on that file give the two-nucleon table to 1e-16.
  - With `natq = .true.` (and `stream`; since 20 Dec 2026) the moments are formed between the natural states of ρ₃
    (eigenvectors per channel with weight > `nateps`, default 1e-12) and written as `OUT_nat_rho3q.bin`, the file
    that `rho3_export` makes from `OUT_rhoq_n3.bin`; the states go to `OUT_natvec.bin`, which `rho3_export` reads
    in place of `OUT_rhoq_n3.bin`. `OUT_rhoq_n3.bin` is then not written. `run_rho2.sh` takes this route when
    `PREFIX_natvec.bin` is there and not older than `PREFIX_rhoq_n3.bin`.
- `OUT_phi2.bin`, `OUT_rhoq_n2.bin` (`pair`): Φ₂ = SᵀΦ₃ with S the step Φ₂ → Φ₃ (SᵀS = 1; `ctx_make` of
  `src/step3.f90` with `nfrom = 2`, which needs the level-4 table for the four spectators), and ρ₂(q) as moments.
- `OUT_phi1.bin`, `OUT_rhoq_n1.bin` (`single`, with `pair`): Φ₁ = SᵀΦ₂, with S the step Φ₁ → Φ₂. Its spectators
  are five nucleons. They are written in the product basis [antisymmetric state of four nucleons] × [nucleon],
  the rows of a level-5 table, and are not antisymmetrised. The tower is built with `product = .true.`: level 5
  is then the unit matrix and is not stored (`jblock%ident`), so no table of five nucleons is needed. The
  amplitudes are those of the antisymmetric basis multiplied by the level-5 table B (an isometry), and every density
  summed over the spectators is the same. The antisymmetry is not imposed; it follows from that of Φ₂. Its test is
  that the Pauli-forbidden product states (N_s = 0) carry nothing: their moment of ρ₁(q) is 2e-39.

`run_rho2.sh PREFIX NTOT THETA` then makes the two-nucleon density file from these files (natural states with the
SRG transformation undone, ρ₂[U₃], ρ₂[U₂], `back3N`, HDF5 file in the layout of the downloaded file). It files
nothing. `../inductiveN/run_rho2_back3N.sh` is the same chain for the files of the inductive route.

    ./phi3_solve input/cmp_new_N12.nml                       # Phi_3
    ./phi3_dens input/dens_N12_pair.nml                      # Phi_2, rho_2(q)       (level 4 in memory)
                                                             # with single = .true. also Phi_1, rho_1(q)
    ./run_guard.sh output/compare/dens_N12.log ./phi3_dens input/dens_N12.nml     # rho_3(q): 29 GB
    ./run_rho2.sh output/compare/new_N12 12 125              # two-nucleon density file at 60 MeV, 125 deg

    ./run_guard.sh output/compare/new_N14_scratch.log ./phi3_solve input/cmp_new_N14.nml     # N <= 14
    ./run_guard.sh output/compare/dens_N14_pair.log ./phi3_dens input/dens_N14_pair.nml
    ./run_guard.sh output/compare/dens_N14.log ./phi3_dens input/dens_N14.nml      # stream: 131 GB on disk
    ./run_rho2.sh output/compare/new_N14 14 125

Against the inductive route (stored files of `../inductiveN/output`; differences relative to the largest element):

| quantity | N ≤ 8 | N ≤ 10 |
|---|---|---|
| moments of ρ₂(q), all blocks (`checks/compare_rhoq.py`) | 2.6e-10 | 2.1e-11 |
| moments of ρ₁(q), all blocks (Φ₁ = SᵀΦ₂, 6 Dec 2026) | | 8.8e-12 |
| ⟨T⟩ from Φ₁ − ⟨T⟩ from ρ₃ (MeV) | | 2.3e-13 |
| moments of ρ₃(q), all blocks | 3.4e-10 | 5.6e-11 |
| ρ₃ at q = 0 (`OUT_rho.bin`) | | 4e-12 |
| \|Φ₂\|² − 1; largest \|S Φ₂ − Φ₃\| | 2.7e-15; 6.9e-16 | −6.1e-15; 6.4e-16 |
| two-nucleon density file, 60 MeV, 125°, `back3N` (`checks/compare_h5.py`) | | 8.4e-12 |

`run_rho2.sh` on the stored files of the inductive route gives the stored HDF5 file to 1.8e-15.

N ≤ 12 (16 threads; the inductive route does not reach it: its ⁶Li run takes 51 GB at N ≤ 10):

| step | wall time | peak memory | output |
|---|---|---|---|
| tables, levels 2–4 | 78 s | 4.6 GB | 4.0 GB |
| Φ₃ (65 Lanczos steps, tables cached) | 1 min 37 s | 5.6 GB | 8 MB |
| Φ₂ and ρ₂(q) | 26 s | 4.5 GB | 12 MB |
| ρ₃(q) | 66 s | 28.8 GB | 29.3 GB |
| natural states and ρ₃(q) between them (`rho3_export`) | 23 s | 0.5 GB | 2.6 GB |
| two-nucleon density at one angle (`rho2_from3` and the rest) | 64 s | 2.5 GB | 34 MB |

N ≤ 14 (16 to 30 threads):

| step | wall time | peak memory | output |
|---|---|---|---|
| tables, levels 2–4 | 14 min 4 s | 20.4 GB | 20 GB |
| Φ₃ (70 Lanczos steps) | 11 min 32 s | 25.9 GB | 27 MB |
| Φ₂ and ρ₂(q) | 82 s | 21.7 GB | 47 MB |
| ρ₃(q), `stream` | 7 min 24 s | 10.4 GB | 130.7 GB |
| natural states and ρ₃(q) between them (`rho3_export`) | 2 min 36 s | 0.6 GB | 10.7 GB |
| two-nucleon density at one angle (`rho2_from3` and the rest) | 3 min 20 s (30 threads) | 4.9 GB | 41 MB |

| quantity | N ≤ 8 | N ≤ 10 | N ≤ 12 | N ≤ 14 |
|---|---|---|---|---|
| E (MeV) | −27.1563 | −28.2550 | −28.8506 | −29.1988 |
| ⟨T⟩ (MeV) | 90.917 | 87.322 | 84.792 | 83.006 |
| natural states of ρ₃ | 432 | 932 | 1834 | 3293 |
| ⟨exp(i q·(R₂ − R))⟩ at q = 0.5, 1, 2, 3 fm⁻¹ | 0.9383, 0.7769, 0.3780, 0.1288 | 0.9342, 0.7642, 0.3586, 0.1179 | 0.9308, 0.7539, 0.3439, 0.1100 | 0.9280, 0.7455, 0.3327, 0.1041 |
| ⟨exp(i q·(R₃ − R))⟩ at the same q | 0.9686, 0.8809, 0.6088, 0.3436 | 0.9665, 0.8734, 0.5910, 0.3272 | 0.9647, 0.8672, 0.5771, 0.3155 | 0.9632, 0.8622, 0.5664, 0.3073 |
| 60 MeV, 125° file against the downloaded one (Ntotmax 14, ħω 18): correlation; fit ours = c × file | 0.99419; 0.732 | 0.99667; 0.781 | 0.99820; 0.824 | 0.99908; 0.860 |

Checks at N ≤ 12: norm of Φ₂ − 1 = 3.6e-14, |S Φ₂ − Φ₃| = 6.7e-16, ⟨T⟩ from ρ₂ and from ρ₃ equal to 1.1e-13 MeV,
ρ_n(q = 0) of the moments against ρ_n to 1.4e-15, part of ρ₃(q) outside the natural states 1.7e-10.
At N ≤ 14: |Q φ − φ| = 3.6e-15, residual 3.1e-8 MeV, norm of Φ₂ − 1 = 7.8e-14, |S Φ₂ − Φ₃| = 6.4e-16, ⟨T⟩ from ρ₂
and from ρ₃ equal to 3.3e-13 MeV, ρ₂(q = 0) of the moments against ρ₂ to 3.2e-14, part of ρ₃(q) outside the natural
states 5.1e-9. The 125° files of N ≤ 14 and N ≤ 12 have the correlation 0.99983.

### Filed files and the Compton cross section (5 Dec 2026)

Filed with `../file_generated.py` (`GENERATED.md` of `densities-6Li` and of `results-6Li` lists every file):

| what | where | N_max 10 | N_max 12 |
|---|---|---|---|
| two-nucleon densities, 60 MeV, ten angles (1, 40, 55, 75, 90, 110, 125, 145, 159, 180°) | `densities-6Li/2Ndensities/60MeV/generated-back3N/` | `…setNtotmax12omegaH24.denshash=….v2.0.h5` | `…setNtotmax14omegaH24.denshash=….v2.0.h5` |
| Φ₃, Φ₂ | `densities-6Li/Phi/` | `li6_om24_Nmax10_phi3direct_{phi,phi2}.bin` | `li6_om24_Nmax12_phi3direct_{phi,phi2}.bin` |
| moments of ρ₂(q) | `densities-6Li/2Ndensities/generated-store/` | `…Nmax10_phi3direct_rhoq_n2.bin` | `…Nmax12_phi3direct_rhoq_n2.bin` |
| ρ₃ at q = 0, natural states, ρ₃ and moments of ρ₃(q) between them | `densities-6Li/3Ndensities/generated-store/` | `…Nmax10_phi3direct_{rho,nat_states,nat_rho3,nat_rho3q}.bin` (2.5 GB) | `…Nmax12_phi3direct_{…}.bin` (10.5 GB) |
| two-body Compton amplitudes, Odelta2, ten angles | `results-6Li/2bod/60MeV/generated-back3N/` | `…setNtotmax12omegaH24.Odelta2-j12max=2-.denshash=….v2.0.kernel=2026-12b.dat` | `…setNtotmax14omegaH24.…kernel=2026-12b.dat` |

Not filed: the moments of ρ₃(q) in the basis of the tower (`output/compare/new_N12_rhoq_n3.bin`, 29 GB, and
`new_N14_rhoq_n3.bin`, 131 GB). `phi3_dens` writes them again from the Φ₃ file in 1 and 7.5 min, and they can be
deleted. The names in `output/filed-names/` are hard links to the files of `output/compare/`.

`run_compton2n.sh NTOT [file]` runs `Compton.2n/twobodyvia2Ndensity.Compton` of DensityScattering (kernel revision
`2026-12b`) on the filed densities with the settings of the stored results, one thread per angle (260–530 s), and
files the results; run folders `output/compton60/twobody-N<NTOT>/`.

Cross section of ⁶Li at 60 MeV in nb/sr (`tools/Compton/DiffCC-60-Nmax.py` of DensityScattering, figure
`tools/Compton/figures/6Li-60MeV-Nmax.pdf`): one body Odelta3 from the downloaded densities, three body on the
generated N_max 8 density, and two body Odelta2 with the downloaded density (Ntotmax 14, ħω 18) or with the
generated ones (ħω 24); in brackets the deviation from the first column in percent.

| θ (deg) | 2N downloaded | N_max 8 | N_max 10 | N_max 12 |
|---|---|---|---|---|
| 1 | 329.211 | 333.185 (+1.21) | 330.587 (+0.42) | 328.311 (−0.27) |
| 40 | 249.285 | 252.994 (+1.49) | 250.835 (+0.62) | 248.960 (−0.13) |
| 55 | 201.307 | 204.747 (+1.71) | 202.876 (+0.78) | 201.261 (−0.02) |
| 75 | 153.023 | 156.146 (+2.04) | 154.563 (+1.01) | 153.212 (+0.12) |
| 90 | 137.498 | 140.650 (+2.29) | 139.110 (+1.17) | 137.804 (+0.22) |
| 110 | 144.768 | 148.584 (+2.64) | 146.794 (+1.40) | 145.290 (+0.36) |
| 125 | 164.710 | 169.478 (+2.89) | 167.310 (+1.58) | 165.496 (+0.48) |
| 145 | 196.855 | 203.135 (+3.19) | 200.375 (+1.79) | 198.077 (+0.62) |
| 159 | 215.183 | 222.358 (+3.33) | 219.254 (+1.89) | 216.675 (+0.69) |
| 180 | 226.700 | 234.449 (+3.42) | 231.126 (+1.95) | 228.367 (+0.74) |

- The cross section falls with the model space, by 0.8 % (1°) to 1.4 % (180°) from N_max 8 to 10 and by 0.7 % to
  1.2 % from N_max 10 to 12. The steps shrink slowly, so the result at ħω 24 is not converged at N_max 12.
- The downloaded density has another model space and ħω 18. That the N_max 12 result lies within 0.8 % of it does
  not mean that either is converged.
- The N_max 8 results were written by kernel revision `2026-12`, the others by `2026-12b`; Odelta2 on a T = 0
  target is the same in both.

### The folder of three-nucleon blocks must be the one of the SRG files

A block `cfp_T*_N*_L*_S*.bin` is an orthonormal basis of the antisymmetric states of that block, the eigenvectors
of a degenerate eigenvalue. A block that is computed again can be another basis of the same space
(`checks/compare_cfp.py`: all blocks with N ≤ 16 came out equal to rounding, 129 blocks with N ≥ 17 with other
signs or rotated). The SRG files (`output/om24/srg3_*`) refer to the states of the folder they were made
with, in H(λ) (low space, used by `h3_build`) and in U (full space N ≤ 36, used by `rho3_export`). So:

- `output/cfp` holds the blocks the SRG files were made with (949 files; `../inductiveN/output/cfp` is an identical
  copy of them, left from before the folders were rearranged) plus the 22 blocks (T₃ = 3/2, N = 11, 12, L ≥ 7) that the
  N ≤ 12 run added and the 30 blocks (T₃ = 3/2, N = 13, 14) of the N ≤ 14 run; `output/cfp_fresh` is the folder
  that was computed from nothing on 4 Dec and can be deleted.
- The energies above are not affected: every block with N ≤ 12 of `output/cfp_fresh` equals the one of
  `output/cfp` to rounding. The first export with `output/cfp_fresh` was wrong by 4e-3 in the density file.
- `h3_build` and `rho3_export` compare labels only; they cannot detect another basis.
- `output/cfp` is the folder of every program that reads three-nucleon blocks: `a3_srg_t`, `rho3_export`,
  `../hobasis/a3_tnf` as `run_srg_om.sh` calls it (the force matrix and the SRG matrices must refer to the same states;
  until 8 Dec 2026 `a3_tnf` read `../hobasis/output/cfp`, whose blocks with N ≤ 36 are identical files) and
  `../inductiveN/nucl_rho`.

`src/rhoq.f90` was changed in one place (5 Dec 2026): the blocks that stay zero are removed by moving the moments, not
by copying them (the copy doubled the memory: 58 GB at N ≤ 12). The files are identical bit for bit.

## Radial integrals at high oscillator quanta (8 Dec 2026)

`radpoly` of `src/rhoq.f90` gives the radial integral ∫ R_n′l′(x) j_L(s x) R_nl(x) x² dx as
exp(−Y) s^L Σ_p d_p Y^p. The d_p are sums of products of coefficients of Laguerre polynomials with alternating
signs. Until 8 Dec 2026 they were summed in double precision, which loses about 1.7 bits for each unit of n + n′:
the integral was wrong by 2e-11 at n = n′ = 6, 2.5e-6 at 10, 1e-4 at 12 and by order one from 16 on.

- The amplitudes of the tower have n ≤ 7 (N ≤ 14). The moments of ρ_n(q) were therefore right to rounding: with the
  corrected sums the coefficients change in their last digits and ρ₂(q) on the momentum mesh by 1e-16.
- `rho2_from3` uses the routine for the third nucleon of the transformed three-nucleon states, which reach N = 36
  (n ≤ 18). Their components with many quanta are small, but there the error entered the three-nucleon term of
  the density files: ⁶Li at 60 MeV changes by 1.6e-4 of 3.22 (N_max = 4, 125°), 1.2e-4 of 3.83 (N_max = 6, 55°) and
  1.4e-4 of 3.95 (N_max = 8, 125°; rms 9e-7; by the larger pair j of the entry: 4.5e-5 for j = 0, 1.4e-4 for j = 1,
  1.0e-6 for j = 2). The ⁶Li files filed before 8 Dec 2026 have the old sums.

The sums are now done with `real(qp)` (33 digits), and the routine stops if that would not be enough. Its values
agree with a quadrature in 50 digits to 1e-16 at s = 0.31 and to 6e-13 at s = 2 for n, n′ ≤ 18 and l ≤ 36.
Since 20 Dec 2026 `rho2_from3` takes the integrals that `radpoly` cannot give (SRG files with cuts above 36, as a
source set at 32 MeV with N ≤ 44 for J = 1/2⁺) from a Gauss–Legendre quadrature with 600 points on
[0, √(2 nq + 3) + 9]; the log counts them. Where both apply they agree to 7e-15 (n, n′ ≤ 18, l ≤ 36, s = 0.05–1.2).

## ⁴He and three nucleons (8 Dec 2026)

The algebra holds for every A, and three places in the code assumed at least two spectators:

- **Tower.** `tower_build` now has a level 0 (no nucleon: one state with J = 0, T = 0, N = 0) and builds level 1 as
  [level 0] × [nucleon with n = 0, l = 0, j = 1/2], one row with the coefficient 1. A spectator level of one or of
  no nucleon is then a level like every other, and the step that turns the last spectator into an active nucleon
  (cos β = 0) needs no special case. For A = 4 only the channel (J, T) of the nucleus is built at level 4.
- **Amplitudes.** `phi_alloc`: without a spectator (n = A) the relative motion has n_r = l_r = 0.
- **Step.** `ctx_make` sets `step = .false.` when Φ_n has no spectator; `phi3_solve` then uses P = 1, and in the
  mode `dense` diagonalises h₃ on V.

`phi3_dens` builds the spectator levels the request needs (A − 2 for Φ₂, A − 1 for Φ₁; the five spectators of ⁶Li
stay in the product basis) and takes A ≤ 6 for Φ₂ and Φ₁. `run_rho2.sh` has the direction of q as a setting
(`QDIR`): the downloaded ⁶Li files take q opposite to the ⁴He, ³He and ³H files. The ⁶Li results did not change:
the files of the runs before and after are identical at one thread (`../VALIDATION.md`).

⁴He, J = 0⁺, T = 0, ħω = 24 MeV, forces as for ⁶Li (the same SRG files):

| N ≤ (N_max) | 8 | 10 | 12 | 14 | 16 |
|---|---|---|---|---|---|
| E (MeV) | −28.0725818 | −28.0966429 | −28.1033162 | −28.1054117 | −28.1062984 |

Checks against the ⁴He programs that were removed on 7 Dec 2026 (`../hobasis/README.md`; four-nucleon wave
function in the antisymmetric basis, a different code):

- NN force only, mode `dense`, N ≤ 0, 2, 4, 6, 8: lowest eigenvalues −24.59975870, −27.07413035, −29.38932068,
  −29.73953447, −29.81935630 MeV and the excited states as in the log of that code. Q has the eigenvalues 0 and 1
  only (to 7e-15), and the multiplicity of 1 is the number of antisymmetric four-nucleon states (1, 5, 20, 64, 167).
- With the three-nucleon SRG files: E = −28.1033161853 (N ≤ 12) and −28.1062984006 (N ≤ 16) at ħω = 24 MeV,
  −28.2314677922 (N ≤ 12) and −28.2559968130 MeV (N ≤ 20) at ħω = 32 MeV; the old code gives the same eight
  decimals it prints. ⟨T⟩ from ρ₃, ρ₂ and Φ₁ agree, and F₃(q) = F₁(q/3).
- Two-nucleon density at 133 MeV, 60° (ħω = 32 MeV, N ≤ 12, both codes with the same folder of three-nucleon
  blocks): evolved density and pair term to 1.7e-10 of 2.8; three-nucleon term for pair j ≤ 2 to 1.6e-10 of 2.6.
  The old code undid the transformation for pair j ≤ 5; `run_rho2.sh` does it for j ≤ 2 as for ⁶Li, and the
  entries with j ≥ 3 carry the pair term only. This changes them by at most 1.4e-4 (the largest entry with j = 3
  is 5.9e-4, the largest of the file 2.57).
  The old code integrates on a mesh. With the sums of `radpoly` in double precision (section above) the
  three-nucleon term differed from it by 2.3e-5, which is how that loss of accuracy was found; the density file
  of ⁴He changes by 4.6e-5 of 2.57 with the correction.
- Three nucleons (J = 1/2⁺, T = 1/2) with the same forces, N ≤ 12: `dense` and `lanczos` give −8.3664752 MeV;
  |SΦ₂ − Φ₃| = 3e-15; ⟨T⟩ = 27.674925 MeV from ρ₃, ρ₂ and Φ₁; F₂(q) = F₁(q/2).
- Oscillator force (`fpot = 'oscillator'`), A = 3, 4, 5, 6: energies (N₀ + 3(A − 1)/2) ħω to all digits; A = 3
  and 4: form factors exp(−(A − n) q² b²/(4 A n)) of Φ₃, Φ₂ and Φ₁ to 5e-11 (`../tests/run_tests.py` has A = 3, 4
  and 6, and the Lanczos iteration for A = 4 with a force that mixes the shells).

Cost for ⁴He (16 threads, from empty tables of four-nucleon states; wall time, peak memory):

| N ≤ | Φ₃ | Φ₂, Φ₁, moments of ρ₁(q), ρ₂(q) | moments of ρ₃(q) | natural states | density file after them |
|---|---|---|---|---|---|
| 8 | 0.2 s, 0.06 GB | 0.3 s | 0.3 s, 0.06 GB on disk | 1.4 s | 10 s, 1.8 GB |
| 10 | 0.3 s, 0.08 GB | 0.5 s | 1.1 s, 0.45 GB | 1.5 s | 10 s |
| 12 | 0.6 s, 0.11 GB | 1.1 s | 4.4 s, 2.5 GB | 2.4 s | 10 s |
| 14 | 1.2 s, 0.23 GB | 2.7 s | 17 s, 11.1 GB (1.2 GB of memory) | 5.8 s | 11 s |
| 16 | 2.6 s, 0.52 GB | 7 s | about 50 GB (extrapolated) | | |
| 18 | 6.5 s, 1.1 GB | 18 s | | | |
| 20 | 17 s, 2.4 GB | 47 s, 2.1 GB | more than 400 GB (stopped) | | |

E = −28.1066693 MeV at N ≤ 18 and −28.1068213 MeV at N ≤ 20. The density file is limited by the moments of ρ₃(q)
in the basis of the tower, which `rho3_export` reads, as for ⁶Li ("What limits the next N cut"); of the 10 s per
file, 6 s are `rho2_from3`, whose third-nucleon space (N ≤ 36) does not depend on the N cut. The moments of ρ₃(q) at
N ≤ 14 took 15 s with the sums of `radpoly` in double precision.

## One Q per step, Q per block, no four-nucleon table (19 Dec 2026)

Four changes to the solver and the tables (`src/step3.f90`, `src/phi3_solve.f90`, `src/jtower.f90`). Each was run
against the Φ₃ of the solver before it: the energies agree in all printed digits, the vectors to 5e-15 with the
table and to 7e-11 without it (below the Lanczos tolerance).

- **P with the exchange of the two triples** (`swap = .true.`, A = 6; `swap_apply`). W takes the sector
  (c_s N_s, n_r l_r, G, c_a N_a) to (c_a N_a, n_r l_r, G′, c_s N_s), with the matrix transposed and the factor
  (−1)^(l_r + T_s + T_a − T) Ĝ Ĝ′ {J_s l_r G′; J_a J G}. W commutes with Q; it is −1 on the nucleus and (−1)^(k+1) on
  the representation k. So P = (1 − W)/2 · (6Q − 1)/5: (1 − W)/2 removes k = 1 and 3, the factor in Q removes
  k = 2 (Q = 1/6). One application of Q per Lanczos step, not three. Dense test at N ≤ 4: |W² − 1| = 3e-15,
  |W − Wᵀ| = 2e-15, |WQ − QW| = 2e-15, this P against Q(1 − 2Q)(1 − 6Q)/5: 1.4e-15.
- **Q per block of level 4** (`qrows = .true.`; `qrows_apply`). The step is taken to the rows of level 4,
  [three nucleons] × [nucleon], without the table. Every block of level 4 is then projected, X → B(BᵀX), as one
  matrix with the columns of all its sectors, and the transposed step follows. The table of a block is read twice
  per application and not once for every unit that ends in the block: S was limited by memory traffic (16 threads
  6.5 times faster than one). Against SᵀS: 4e-16. Q at N ≤ 12: 0.43 s → 0.15 s.
- **No table of four nucleons** (A = 5, 6 in mode `lanczos` with `cache` and `qrows`; `toptable = .true.` brings the
  table back). B Bᵀ is the antisymmetriser (1 − 3 P₃₄)/4 of the block. `apply_a` of `src/jtower.f90` applies it to
  the rows from the pieces of P₃₄ (`make_pieces`, the ones the table is built from), so level 4 is built as a product
  level and no B is computed or stored. Kept instead: the pieces, 0.21, 0.86, 3.0, 9.2 GB at N ≤ 10, 12, 14, 16
  (tables: 0.67, 4.0, 20.3 GB at N ≤ 10, 12, 14). A = 7 keeps the table (the spectators of Φ₃ are four nucleons),
  and so did `phi3_dens` with `pair = .true.` (the spectators of Φ₂; since 20 Dec 2026 only with `antispec`).
- **Tables built faster** (`block_states`, `apply_a`). The antisymmetriser is applied to d₄ random vectors (before:
  d₄ + 8) and the first orthonormalisation is by Cholesky (before: eigenvectors of the Gram matrix; still used when
  the factorisation fails). For the large blocks, which are built one after the other, the column chunks of
  `apply_a` run in parallel. The check of the states is now A v = v for 8 random combinations of the final states
  of every block: 4.6e-13 at N ≤ 12, 9.1e-13 at N ≤ 14.

⁶Li 1⁺, ħω = 24 MeV, `fpot` = `../hobasis/output/vnn_sms450_fine_4He_srg1.88.bin`, SRG files of `output/om24`,
`tol` = 1e-7, 16 threads; wall time and peak resident memory of `phi3_solve`, the same machine and inputs for all
columns ("before": the program of 18 Dec 2026):

| N ≤ | E (MeV) | Lanczos steps | before, table cached | now with `toptable`, table cached | now, no table |
|---|---|---|---|---|---|
| 10 | −28.2549503678 | 55 (50 without table) | 13.3 s, 1.03 GB | 4.0 s, 1.05 GB | 3.8 s, 0.58 GB |
| 12 | −28.8506194165 | 65 | 94.7 s, 5.6 GB | 18.7 s, 5.6 GB | 16.2 s, 2.4 GB |
| 14 | −29.1987551970 | 70 | 9 min 56 s, 25.6 GB | 72 s, 26.0 GB | 58 s, 8.4 GB |
| 16 | −29.4103356815 | 80 | — | — | 3 min 32 s, 26.5 GB |

Building the table (levels 2–4) comes on top in the two columns that use it: before 78 s (N ≤ 12) and 14 min 4 s
(N ≤ 14, from the table of costs above), now 34 s and 3 min 36 s.

| N ≤ | dim V | rows of level 4 | coefficients of S | pieces of P₃₄ | one Q |
|---|---|---|---|---|---|
| 10 | 256 127 | 139 108 | 127 MB | 209 MB | 0.03 s |
| 12 | 976 337 | 390 392 | 582 MB | 859 MB | 0.14 s |
| 14 | 3 222 644 | 970 732 | 2237 MB | 2990 MB | 0.52 s |
| 16 | 9 486 375 | 2 194 892 | 7519 MB | 9153 MB | 1.8 s |

Other nuclei against the program before (N ≤ 10 for ⁴He, N ≤ 7 for A = 5 and 7, NN force only): ⁴He
−29.8402623373, A = 5 (3/2⁻) −26.1410049316 (no table: 54 MB against 268 MB), A = 7 (3/2⁻, T = 1/2)
−35.9548517327; all digits equal. `phi3_dens` with `pair` and `single` on the Φ₃ made without the table (N ≤ 8):
E, ⟨T⟩ and the form factors of ρ₂ and ρ₁ equal to 1e-10.

Tried, no gain: BLAS for the small products inside a unit of the step (six times slower without a size threshold,
equal with one), allocator settings, pinning of the threads.

## Any split n | A − n: the solver for general nuclei (19 Dec 2026)

`phi3_solve` now solves for Φ_n with any number n = `nact` of active nucleons, 3 ≤ n ≤ A, and has no upper limit
for A; ⁶Li as 3 | 3 is the default and one case of it. What was tied to n = 3 and A ≤ 7, and what replaced it:

- **Hamiltonian.** H = C(A, n) P (h_n ⊗ 1) P. h_n follows from h₃ through the tables,
  h_(m+1) = (m + 1)/(A − m) · Bᵀ (h_m ⊗ 1) B (`op_lift_tri` of `src/h3mod.f90`), so that the sum of h_n over the clusters
  of n nucleons is the sum of h₃ over the triples. The cut N_a + N_s + 2n_r + l_r ≤ N_cut is the same for every n.
- **Projector.** Q_k = 1 − k(A − k + 1)/((n + 1)(A − n)), k = 0 … min(n, A − n), as before with n in place of 3.
  For A = 2n the exchange W of the two clusters (`swap_apply`) is (−1)^(n+k) on k, so
  P = (1 + (−1)^n W)/2 · ∏_(k even, ≥ 2) (Q − Q_k)/(1 − Q_k): one Q per Lanczos step for 3 | 3, two for 4 | 4 and
  5 | 5, three for 6 | 6 and 7 | 7.
  Inside the iteration fewer roots suffice (`pcut`, default): h_n ⊗ 1 is a sum of operators on the triples of the
  active cluster, the functions on the triples of A nucleons carry the representations [A − k, k] of S_A with k ≤ 3
  only, and times the antisymmetric state these are [2^k 1^(A−2k)]. So (h_n ⊗ 1) P x has no part with k > 3, and P
  needs the roots of k ≤ 3: one Q per step for every A = 2n, three instead of four for 4 | 5. Rounding puts parts of
  size 1e-16 into k > 3, which (h_n ⊗ 1) grows by about 3.6 per step (⁸Be); the last two Lanczos vectors are
  cleaned by the factors of k > 3 at intervals that keep these parts below 1e-12 (every 6 to 8 steps), and the
  eigenvector gets the full P. ⁸Be N ≤ 10: 61 applications of Q instead of 92, the same energy to 1e-10 MeV and the
  same Φ_n to 5e-14. Without the cleaning the iteration runs into the spurious states of k = 4 (−153.6 MeV at
  N ≤ 8 after 35 steps).
- **Lanczos vectors.** `lbasis = 'disk'` (default) writes them to a temporary file and reads them once for the
  eigenvector; each new vector is orthogonalised against the last two only (the lowest Ritz pair converges before
  the loss of orthogonality matters). Four vectors of V in memory instead of all of them (⁸Be N ≤ 12: 2.1 GB).
  `'memory'`: the old full reorthogonalisation; `'twopass'`: no file, the iteration twice.
- **Tables.** Antisymmetric states are needed for the two clusters only, levels n and A − n. Level n + 1, where it
  lies above both (n ≥ A − n), is the product level and has no table (previous section; `toptable = .true.` builds
  it). `capn`: the tables hold N ≤ N_cut − N₀ only, N₀ being the smallest number of quanta of the nucleons outside
  the largest cluster with a table (0 up to four nucleons, then 1, 2, 3, 4 for five to eight). No state of the model
  space has more; for ¹²C at N ≤ 8 this is 3 s and 1.1 GB against 3 min 15 s and 16 GB, with the same energy.
  `capch` (default): the limit for every channel (J^π, T) of a table level separately. A block (c, N_a) of a
  cluster has a sector of V only with a channel c′ of the other cluster and a relative motion n_r l_r that couple
  to the J^π, T of the nucleus, so N_a ≤ N_cut − min_c′ (N_min(c′) + l_r,min); N_min(c′), the lowest N at which c′
  has a state, follows from counting Slater determinants with the c.m. motion taken out (`chan_nmin` of
  `src/jtower.f90`), and the parents are kept as far as these blocks need them (`tower_caps`). V, W and the
  energy do not change; the four-nucleon tables of ⁸Be at N ≤ 12 have 33 500 instead of 116 258 states (0.69
  instead of 4.6 GB, h₄ 0.37 instead of 2.4 GB): only 0⁺, T = 0 has a state at N = 0, so the blocks of the other
  channels at large N have no partner. For seven and eight nucleons (¹⁴N, ¹⁶O) nearly every channel of the other
  cluster starts at N₀ already, and the gain is 8 to 12 %.
- **Lanczos.** The iteration stops when the new vector is rounding noise relative to the energies (before: below
  1e-12 absolute). With a degenerate lowest shell (oscillator force, N_max = 0) the Krylov space is exhausted after
  one step, and a vector made of noise does not lie in P V, where alone P H is symmetric: without the relative
  test the oscillator energy of ten nucleons came out at −207.06 instead of −207.

Checks. The energy must not depend on the split (same model space and Hamiltonian, different clusters, tables and
steps). SMS N⁴LO⁺ at 1.88 fm⁻¹, ħω = 24 MeV, Coulomb weight 1/3; "3N": with the three-nucleon SRG files:

| nucleus (J^π, T) | N ≤ | force | splits | E (MeV), all splits |
|---|---|---|---|---|
| ⁴He (0⁺, 0) | 10 | NN | 3 \| 1, 4 \| 0 | −29.8402623373 |
| A = 5 (3/2⁻, 1/2) | 7 | NN | 3 \| 2, 4 \| 1 | −26.1410049316 |
| ⁶Li (1⁺, 0) | 8 | NN + 3N | 3 \| 3, 4 \| 2 | −27.1562908669 |
| A = 7 (3/2⁻, 1/2) | 7 | NN | 3 \| 4, 4 \| 3 | −35.9548517327 |
| ⁸Be (0⁺, 0) | 6 | NN | 4 \| 4, 6 \| 2 | −47.4199325224 |
| ⁸Be (0⁺, 0) | 6 | NN + 3N | 3 \| 5, 4 \| 4, 5 \| 3 | −34.0189196261 |
| ⁹Be (3/2⁻, 1/2) | 7 | NN + 3N | 4 \| 5, 5 \| 4 | −31.5426544882 |
| ¹⁰B (3⁺, 0) | 6 | NN + 3N | 4 \| 6, 5 \| 5, 6 \| 4 | −18.9796390097 |

- ⁸Be with the NN force against the prototype of `../bisection` (another code, exchange of quarters):
  −33.8991401645 and −47.4199325224 at N ≤ 4 and 6, there −33.89914016 and −47.41993252 (49 s; here 0.3 s).
- ⁸Be, 4 | 4, N ≤ 4 by matrices: Q has the eigenvalues 0, 0.1, 0.3, 0.6, 1 with the multiplicities 180, 258, 165,
  31, 5 (largest distance 2.4e-15; 5 is the number of states of ⁸Be), |W² − 1| = 1.3e-15, |WQ − QW| = 8e-16, the
  projector with W against the polynomial 5e-16.
- Oscillator force (exact energy (N₀ + 3(A − 1)/2) ħω − V₀ A(A − 1)/2): 8 nucleons −72.0000000000 (N ≤ 4 and 6),
  10 nucleons −207.0000000000 (N ≤ 6 and 8), 12 nucleons −402.0000000000 (N ≤ 8, with and without W).
- `tests/run_tests.py --only oscn` runs 4 | 4, 4 | 2 against 3 | 3, and 5 | 5 with the oscillator force.

Runs with NN + 3N (16 threads; wall time and peak memory with empty table folders except where noted). The
energies are far from converged and leave out the induced forces of four and more nucleons, which grow with A;
⁹Be has T = 1/2, for which the charge average of the forces is not exact. They show what runs, not what the
nuclei are:

| nucleus | split | N ≤ (N_max) | dim V | E (MeV) | Lanczos steps | time | memory |
|---|---|---|---|---|---|---|---|
| ⁸Be | 4 \| 4 | 8 (4) | 111 500 | −41.8201019036 | 35 | 1.7 s | 0.33 GB |
| ⁸Be | 4 \| 4 | 10 (6) | 850 712 | −45.6806481172 | 45 | 20 s | 2.5 GB |
| ⁸Be | 4 \| 4 | 12 (8) | 5 127 476 | −47.7164650296 | 50 | 2 min 49 s | 13.9 GB |
| ¹⁰B | 5 \| 5 | 8 (2) | 673 778 | −36.1219896485 | 40 | 23 s | 1.5 GB |
| ¹²C | 6 \| 6 | 8 (0) | 99 986 | −33.6011389721 | 5 | 3 s | 1.1 GB |
| ¹²C | 6 \| 6 | 10 (2) | 2 257 661 | −54.0421975319 | 30 | 8 min 50 s | 18.3 GB |
| ¹⁴N | 7 \| 7 | 10 (0) | 1 968 062 | −36.5499002342 | 3 | 1 min 37 s | 7.6 GB |

Tables of the lower N cuts were in the folder from the runs before. Building the rest took 32 s for ⁸Be at N ≤ 12
(four nucleons, N = 11 and 12), 155 s for ¹²C at N ≤ 10 (up to six nucleons, N = 7 and 8) and 41 s for ¹⁴N (seven
nucleons, N ≤ 7); lifting h₃ to the cluster took 15, 37 and 8 s.

What limits A: a cluster of m nucleons is built from its parents with m − 1, …, 4 nucleons, and each of them
needs all its states up to the same N. For ¹²C at N_max = 2 these are the six-nucleon states with N ≤ 8 (their
N_max 6) and the four-nucleon states with N ≤ 8. ¹⁶O as 8 | 8 at N_max = 0 (N ≤ 12) needs the states of five to
eight nucleons with N ≤ 8. That run was stopped after 15 min at 43 GB of memory, before the seven-nucleon tables
were complete: on disk 0.09, 1.7, 9.6 GB for four, five, six nucleons and 22 GB so far for seven, with the
eight-nucleon tables still to come. It did not fit the 62 GB of this machine. 20 Dec 2026: with the tables per
channel and on disk between their uses it runs (section "Memory of the solver and of the density chain").

Not general yet: the densities. `phi3_dens` reads Φ₃ and makes Φ₂ and Φ₁ for A ≤ 6. For a Φ_n with n > 3 the
transposed steps down to Φ₃ exist in `step3` (with the spectators beyond the tables in the product basis), but
the densities at q ≠ 0 have not been run or checked for A > 6.
## What limits the next N cut

N ≤ 14 (N_max 12) fits: the four-nucleon tables take 20.3 GB in memory and the moments of ρ₃(q) in the basis of the
tower go to disk (130.7 GB; 0.68, 5.1, 29.3 GB at N ≤ 8, 10, 12). For N ≤ 16 (N_max 14) both grow by a factor 5–6:

- four-nucleon tables, kept in memory as dense matrices B per block: 0.08, 0.67, 4.0, 20.3 GB at N ≤ 8, 10, 12, 14,
  so roughly 100 GB at N ≤ 16, with a build time of more than an hour (1, 20, 78, 844 s);
- moments of ρ₃(q) in the basis of the tower: roughly 600 GB; between the natural states 0.07, 0.48, 2.5, 10.5 GB;
- dim V 3.2 million at N ≤ 14, roughly 10 million at N ≤ 16: 80 MB per vector, no limit.

19 Dec 2026: the solver no longer needs the four-nucleon table (section above); N ≤ 16 ran in 3 min 32 s and
26.5 GB. 20 Dec 2026: Φ₂ no longer needs it either (next section), the solver takes 9.4 GB at N ≤ 16, and Φ₂ and Φ₁
are made there in 58 s and 9.6 GB. What limits N ≤ 16 now is the time and the file of ρ₃(q) between the natural
states (19 min and 10.5 GB at N ≤ 14).

## Φ₂ and Φ₁ without the four-nucleon table, moments of ρ₂(q) by the spectator sum first (20 Dec 2026)

- **Spectators of Φ₂ in the product basis** (`phi3_dens`, `tower_build(..., nprod)` of `src/jtower.f90`). The
  levels above the spectators of Φ₃ are product levels: the four spectators of Φ₂ (⁶Li) are [three nucleons] ×
  [nucleon], the five of Φ₁ [three nucleons] × [nucleon] × [nucleon]. SᵀΦ₃ is then BΦ₂ with B the level-4 table (an
  isometry), because Φ₃ is antisymmetric; nothing is projected, and every density summed over the spectators is
  the same. Φ₂ and Φ₁ have 4 times more amplitudes (N ≤ 12: 2.9 and 5.9 million) but no longer depend on the random
  vectors of the four-nucleon table. Pauli-forbidden rows carry rounding noise, so the file of ρ₂(q) has some
  blocks of size 1e-17 in addition. `antispec = .true.` restores the old basis. A = 7 now works as well (Φ₃ with
  its four-nucleon table, Φ₂ and Φ₁ on product levels 5 and 6).
- **Moments of ρ₂(q)** (`rhoq_moments` of `src/rhoq.f90`). The radial polynomials come from a table made once
  (`rp_make`), not from the sums in real(qp) for every pair of sectors. Only the 6j symbol c1 depends on the
  spectators, so for every outgoing label u′ = (n_r′, l_r′, G′, a′) the sum over the spectator blocks is taken first,
  X_k(u′, u) = Σ c1 Φ(u′, s) Φ(u, s)ᵀ, and the 9j symbols, the radial factors and the scatter into the moments follow
  once per (u′, u). The 9j list of (l_r, G, J_a) is kept while (l_r′, G′) stays the same.

⁶Li, the chain of the tests (`phi3_dens` with `pair` and `single`, Φ₃ given); wall time and peak resident memory:

| N ≤ | threads | before | antispec (table built), new moments | now |
|---|---|---|---|---|
| 8 | 3 | 6.4 s, 0.25 GB | 1.7 s, 0.14 GB | 1.7 s, 0.05 GB |
| 10 | 3 | 35.3 s, 0.94 GB | | 5.4 s, 0.14 GB |
| 12 | 8 | (16 threads: 63 s, 5.6 GB) | 80.4 s, 4.90 GB (table 72 s) | 8.0 s, 0.82 GB |

The moments of ρ₃ (q = 0), ρ₂(q) and ρ₁(q) agree with those before to 3e-15 of the largest element (N ≤ 8, 10)
and with `antispec` to 2e-16 (N ≤ 12). Of the 0.82 GB at N ≤ 12, 0.4 GB are the copies of Φ₁ of the threads
in `st_apply`.

Not tried: the direct exchange P₃₄ between the triples (`IDEA.md`, folder `exchange/`), which needs
three-nucleon tables only. The moments of ρ₃(q) between the natural states directly are `natq` (next section).

## Memory of the solver and of the density chain (20 Dec 2026)

Before, the peak of the solver was made of the tables (30 to 65 %), the cluster Hamiltonian h_n, which stayed
allocated twice after the lift (25 to 35 %), the antisymmetrisers of the product level and the Lanczos vectors.
What changed; the results did not (energies to the 1e-10 MeV printed, Φ_n to 1e-13, density files to the rounding
of their single precision):

- **Tables per channel** (`capch`; section "Any split n | A − n").
- **Tables on disk between their uses** (`tower_build` with `release`, `tower_load`, `tower_free` of
  `src/jtower.f90`). A level is written to `towerdir` when it is built and leaves the memory when the next level is
  complete. The lift of h₃ loads the levels one after the other. The iteration reads two levels, that of the
  spectators and that of the active cluster (n, or n + 1 where the top level has a table); only these stay.
- **h_n once, as the upper triangles of the blocks that V contains** (`op_need`, `op_tri`, `op_lift_tri` of
  `src/h3mod.f90`). ⁸Be N ≤ 12: h₄ 0.26 GB in place of 4.65 GB.
- **Antisymmetrisers of the product level as products of their factors** (`piece_apply` of `src/jtower.f90`), not
  as one matrix per block. ⁸Be N ≤ 12: 86 MB in place of 1.1 GB.
- **Lanczos vectors on disk and fewer applications of Q** (`lbasis`, `pcut`; section "Any split n | A − n"). The
  vectors of the dimension of W for the test of the transpose are allocated only where that test runs.
- **Densities** (`phi3_dens`, `rho2_from3`). Φ₂ and Φ₁ with the spectators in the product basis (section above): no
  four-nucleon table. ρ₃(q) directly between the natural states of ρ₃ (`natq`): a tenth of the file and of the
  memory, and `rho3_export` reads the states (1 MB) instead of the moments in the basis of the tower. ρ₃(q) lies in
  the column space of Φ₃, which is the range of ρ₃ at q = 0, so nothing is cut. `rho2_from3`: the product
  A′ R₃ Aᵀ per pair of classes of the kept rows, without the pairs of classes that reach no pair multipole; the
  radial integrals once per pair (n l); the 9j symbols once per group of blocks.
- **`single`** (off by default): tables, h_n and coefficients of the step stored in single precision and converted
  block by block for the products, sums in double precision. E moves by 1e-6 to 3e-6 MeV (¹⁴N: 2e-5),
  |Qφ − φ| is 1e-9 to 5e-8. With Q in single precision P is a projector to 1e-7 only. The residual then does not
  fall below about 1e-7 of the matrix elements of h_n ⊗ 1 to the states that are not antisymmetric, so the iteration
  stops at max(`tol`, 1e-5 MeV). Where the Krylov space ends early (¹³C N ≤ 9: 5 steps, residual 0.04 MeV) the next
  vectors are rounding and leave P V, where H has states far below the ground state (−303 MeV there). A Ritz value
  that falls by more than ten times the smallest residual so far marks this, and the vector of that step is taken.
  A vector that fails the two final checks (|Qφ − φ| > 1e-5 or |P H φ − E φ| > 0.01 MeV) stops the program.

`phi3_solve`, 16 threads, wall time and peak resident memory, `towerdir` empty at the start; "before" is the
program of 19 Dec 2026 on the same machine and inputs. All energies of "now" equal those of "before" (the last
digit of ⁸Be N ≤ 12 differs by one).

| nucleus | split | N ≤ (N_max) | dim V | E (MeV) | before | now | `single = 'thc'` | E(single) − E (MeV) |
|---|---|---|---|---|---|---|---|---|
| ⁶Li | 3 \| 3 | 10 (8) | 256 127 | −28.2549503678 | 4.1 s, 0.55 GB | 3.2 s, 0.25 GB | 2.9 s, 0.19 GB | +2.0e-6 |
| ⁶Li | 3 \| 3 | 12 (10) | 976 337 | −28.8506194165 | 17 s, 2.30 GB | 11 s, 0.89 GB | 10 s, 0.61 GB | +1.7e-6 |
| ⁶Li | 3 \| 3 | 14 (12) | 3 222 644 | −29.1987551970 | 60 s, 8.03 GB | 42 s, 3.02 GB | 37 s, 1.94 GB | +1.9e-6 |
| ⁶Li | 3 \| 3 | 16 (14) | 9 486 375 | −29.4103356816 | 3 min 32 s, 26.5 GB | 9.4 GB | | |
| ⁸Be | 4 \| 4 | 8 (4) | 111 500 | −41.8201019036 | 2.2 s, 0.62 GB | 1.1 s, 0.15 GB | 1.3 s, 0.15 GB | −9.4e-7 |
| ⁸Be | 4 \| 4 | 10 (6) | 850 712 | −45.6806481172 | 20 s, 2.51 GB | 9.1 s, 0.77 GB | 9.0 s, 0.74 GB | −9.2e-7 |
| ⁸Be | 4 \| 4 | 12 (8) | 5 127 476 | −47.7164650297 | 174 s, 13.85 GB | 78 s, 2.75 GB | 71 s, 2.22 GB | −1.1e-6 |
| ⁸Be | 4 \| 4 | 14 (10) | 25 761 790 | −48.8594317325 | | 9 min 25 s, 9.70 GB | | |
| ⁹Be | 4 \| 5 | 7 (2) | 233 090 | −31.5426544882 | 11 s, 1.23 GB | 10 s, 0.61 GB | 11 s, 0.66 GB | −2.2e-6 |
| ¹⁰B | 5 \| 5 | 8 (2) | 673 778 | −36.1219896485 | 21 s, 1.37 GB | 19 s, 0.86 GB | 23 s, 0.70 GB | −3.1e-6 |
| ¹²C | 6 \| 6 | 8 (0) | 99 986 | −33.6011389721 | 3.4 s, 1.05 GB | 2.2 s, 0.56 GB | 2.5 s, 0.55 GB | +1.2e-6 |
| ¹²C | 6 \| 6 | 10 (2) | 2 257 661 | −54.0421975319 | 518 s, 17.42 GB | 287 s, 7.24 GB | 413 s, 4.94 GB | +1.7e-6 |
| ¹³C | 6 \| 7 | 9 (0) | 878 060 | −32.2944080852 | 34 s, 4.89 GB | 29 s, 2.06 GB | 70 s, 2.07 GB | +1.1e-6 |
| ¹⁴N | 7 \| 7 | 10 (0) | 1 968 062 | −36.5499002342 | 114 s, 6.98 GB | 115 s, 3.99 GB | 138 s, 3.34 GB | +2.3e-5 |
| ¹⁶O | 8 \| 8 | 12 (0) | 3 564 139 | −34.79648 (single) | stopped at 43 GB | | 1 h 24 min, 27.0 GB | |

The time of ⁶Li N ≤ 16 was taken with another run on the machine (5 min 35 s) and is left out. ⁸Be at N ≤ 14 and
¹⁶O are new. ¹⁶O, N_max = 0: tables 67 min (64 GB in `towerdir`, peak 25.5 GB), lift of h₃ to h₈ 5 min, 12
applications of Q at 35 s (beside another run), one Lanczos step because P V has one state. With the tables there
and all in double precision the oscillator test (`fpot = 'oscillator:1:15'`) gives −972.0000000000 MeV, the exact
value, with |Qφ − φ| = 8e-16 in 9 min 27 s and 26.3 GB (19 s per Q). ¹²C at N ≤ 12 (N_max 4) does not fit: stopped
at 45 GB after 4 min, in the tables. In the small cases
the peak is now the build of the tables, which `single` does not change. In ¹²C N ≤ 10 it is the table of six
nucleons (about 4.4 GB of the 7.2 GB), which Q reads in every step; `single` halves it and costs time in the conversions.

The ⁶Li chain to the first density file (60 MeV, 125°), 16 threads, tables from an empty `towerdir`; time, peak
resident memory, and for ρ₃(q) the size of its file. "now" is the route of `generateDens.py` (`natq`):

| N_max (N ≤) | | Φ₃ | Φ₂, Φ₁, ρ₂(q), ρ₁(q) | ρ₃(q) | density file | total | peak | disk |
|---|---|---|---|---|---|---|---|---|
| 6 (8) | before | 1.0 s, 0.13 GB | 2.2 s, 0.63 GB | 6.3 s, 0.12 GB, 0.65 GB | 48 s, 1.76 GB | 57 s | 1.76 GB | 0.76 GB |
| | now | 0.8 s, 0.08 GB | 0.6 s, 0.09 GB | 2.5 s, 0.06 GB, 0.07 GB | 11 s, 0.57 GB | 15 s | 0.57 GB | 0.12 GB |
| 8 (10) | before | 3.9 s, 0.55 GB | 12 s, 1.67 GB | 32 s, 0.64 GB, 4.9 GB | 67 s, 1.91 GB | 115 s | 1.91 GB | 5.4 GB |
| | now | 2.6 s, 0.24 GB | 1.7 s, 0.38 GB | 12 s, 0.17 GB, 0.49 GB | 15 s, 0.65 GB | 31 s | 0.65 GB | 0.56 GB |
| 10 (12) | before | 16 s, 2.30 GB | 65 s, 5.34 GB | 122 s, 2.75 GB, 28 GB | 87 s, 2.25 GB | 4 min 49 s | 5.34 GB | 30 GB |
| | now | 11 s, 0.89 GB | 4.6 s, 1.37 GB | 104 s, 0.57 GB, 2.5 GB | 20 s, 0.92 GB | 2 min 19 s | 1.37 GB | 2.6 GB |
| 12 (14) | now | 39 s, 3.06 GB | 12 s, 3.69 GB | 18 min 55 s, 1.80 GB, 10.5 GB | 28 s, 1.72 GB | 20 min 15 s | 3.69 GB | 11 GB |
| 14 (16) | now | 9.4 GB | 58 s, 9.62 GB | not run | | | | |

The density files of "now" and "before" agree to the rounding of their single precision (largest difference
1.3e-10 of the largest element at N ≤ 8, 10, 12; none of the 8.5 million elements differs by more than 1e-6 of it),
ρ₂[U₃] to 1e-13 and the moments of ρ₂(q) and ρ₁(q) to 1e-13. At N_max = 12 the four-nucleon table (20 GB) and the
moments of ρ₃(q) in the basis of the tower (131 GB) were needed before.

These comparisons need the three-nucleon blocks of the SRG files (section "The folder of three-nucleon blocks must
be the one of the SRG files"): with blocks made anew, the blocks with N ≥ 14 come out rotated, ρ₂[U₃] changes by
4e-4 already at N ≤ 10 (through the transformation up to N = 36), and ⁶Li at N ≤ 16 gives −97.3 MeV.

## Three-nucleon SRG at another oscillator energy (20 Dec 2026)

The three-nucleon SRG runs in an oscillator space whose cuts were chosen for its dimension (about 3000 per
channel), and that space is too small at low ħω. The evolved three-nucleon part is short-ranged, so it is evolved
once at a high source energy and carried to the working energy with the overlap of the two oscillator bases:
`a3_freqconv` (modules `dilation` and `srg3file`), `run_freqconv.sh` and the cut sets `SRG_CUTS` of
`run_srg_om.sh`. We call this the frequency-converted SRG (FC-SRG); `../generateDens.py` uses FC-SRG 32→16 for ⁶Li
by default.

[`../docs/fc-srg/fc-srg.pdf`](../docs/fc-srg/fc-srg.pdf) is a short guide: how to use FC-SRG, how to check a result and
why it works. The details are here: the files, the cut sets and the checks. The energies and the two-nucleon Compton
amplitude for every N_max are in [`../docs/results.md`](../docs/results.md).

With `--srg-omega W --omega W` `generateDens.py` converts nothing: the set evolved at W with the large cuts is read as
it is. When the SRG is evolved at a working ħω other than 24 MeV (or 32 MeV with the large cuts), the script prints a
warning. A converted set is kept in `output/om<ħω>-from<source>-<cuts>`, and the Φ file records the sha256 of its files.

The index s marks the source energy at which the SRG is evolved, t the target energy of the calculation.
`a3_freqconv` converts one channel; `run_freqconv.sh` runs it for all channels of a folder.

### The overlap of the two bases

The oscillator lengths β of both Jacobi momenta are proportional to b ∝ ω^(−1/2), so the bases of the two energies are
related by a dilation with ρ = β_s/β_t = √(ω_t/ω_s). R_nl(x) with x = kβ is the momentum-space function of
`INTERFACE.md`. The module `dilation` (`src/dilation.f90`) has the overlap in three steps:

- Radial functions: ⟨n_s l; ω_s | n_t l; ω_t⟩ = ρ^(3/2) ∫ x² R_{n_t l}(x) R_{n_s l}(ρx) dx. With y = (1 + ρ²) x²/2
  the integrand is y^(l+1/2) e^(−y) times a polynomial of degree n_t + n_s in y, so generalised Gauss–Laguerre
  quadrature is exact.
- jj states of three nucleons: the product X of the radial overlaps of the two Jacobi momenta, between states with
  equal angular momenta, spins and isospins.
- Antisymmetric states: they are combinations B of jj states of one N, and B does not depend on ω. A dilation
  commutes with the permutations of the nucleons, so O(a_s, a_t) = ⟨a_s; ω_s | a_t; ω_t⟩ = B_sᵀ X B_t.

A target state expanded in the source states with N ≤ N_s stays antisymmetric, because that set is closed under
permutations. What it loses is its part with N > N_s.

### What is carried over

The three-nucleon part of the evolved Hamiltonian and the transformation:

    V₃,s = H_s(λ) − T_s − 3 V_NN,s(λ)             on the source states with N ≤ 20
    H_t(λ) = T_t + 3 V_NN,t(λ) + Oᵀ V₃,s O        on the target states with N ≤ 20
    U_t = Oᵀ U_s                                  rows: target states, columns: bare source states

V₃ holds the evolved three-nucleon force and the three-nucleon force induced by the NN force; V_NN(λ) is the NN
potential of one pair, evolved in the two-nucleon space. V₃ is short-ranged, so the source states of low N carry it. T
is not short-ranged, so the whole H would need far more source states. T and V_NN are therefore calculated at ω_t
directly, T in closed form and V_NN from the potential file, and only V₃ goes through the overlap. `a3_freqconv` stops
if T at ω_s, which it calculates on N ≤ 20, differs from the one stored in the source file.

With the source states up to N = 36 in place of 20, where the cut of the channel allows it, E(⁶Li) is 1.4 and 3.7 keV
higher at N_max 14 and 16.

The columns of U_t stay in the source basis: U_t leads from an evolved state at ω_t to the bare states at ω_s. The
transformation needs the source set stored for its whole space (`run_srg_om.sh … full`): the target states reach
rows of U_s beyond N = 20, which is where a set for the solver alone stops.

### The files

- The converted file is of version 2 (`src/srg3file.f90`): its header also gives the ω of the bare space
  and `ukind` (1: U follows). Files of `a3_srg_t` (version 1) mean a bare space at their own ω. `h3_build` reads
  both; a reader of version 1 stops at a file of version 2 (its first word is −2).
- A source stored only up to N = 20 gives a file without U (`ukind = 0`), good for energies and the pair-level
  density; `rho3_export` stops on it, and on a file of version 1 whose U is exactly 1 (a conversion of the
  Hamiltonian alone written by an earlier script).
- The three-nucleon states of `output/cfp` are fixed up to rotations within a block (section "The folder of
  three-nucleon blocks must be the one of the SRG files" above). The converted files refer to the blocks the source
  set was made with, and every calculation with them must use the same folder.

### The density file with a converted set

The density file undoes the SRG transformation: for pairs with U₂ (pair level), and for clusters of three nucleons
with U₃ (`back3N`, the file that `density` writes).

- `rho3_export` writes the natural states of ρ₃ in the basis of the bare energy when the files are converted
  (version 2 of the states file, `INTERFACE.md`): the channels with a file through U_t, those without
  (J_a ≥ 11/2) by the dilation of their jj states up to N ≤ NXS (9th argument, `NXS` of `run_rho2.sh`; default the
  largest cut of the files). All channels are then in one basis, also the elements of ρ₃(q) between a channel with
  a file and one without.
- `rho2_from3` takes the matrix elements of the third nucleon and writes the pair density in that basis, while the
  moments of ρ₃(q) keep the scale of the density. It needs the quadrature of the section "Radial integrals at high
  oscillator quanta" above for the large set (J = 1/2⁺ up to N = 44).
- `rho2_table` converts each pair density with its own b, so the U₂ term (at ω_t) and the U₃ term (at ω_s) are
  combined on the momentum mesh.
- `run_rho2.sh` makes the natural states again when `SRGDIR` differs from the folder of the last export
  (`PREFIX_nat_states.srgdir`) or a file of it is newer.
- `generateDens.py density` writes `nateps = 1.0e-8, lmaxq = 8` into `dens3nat.nml`: natural states of ρ₃ with
  weight above 1e-8, multipoles up to 8. At N_max 14 this step is 7.8 times faster with a ninth of the disk space,
  and the density files change by about 1e-5 (4.2e-6 at 18 MeV, N_max 8); `--all-natural` keeps everything.

### The truncation and what the programs print

Three things are truncated: V₃ is taken on the source states with N ≤ 20, U_t on the whole source space (N ≤ cut of
the channel at ω_s), and the channels without a file on N ≤ NXS.

- `a3_freqconv` prints the largest part of a target state outside the source space, max (1 − Σ_s O²), for target
  N_t ≤ 12, 14, 16, 20; max |U_t U_tᵀ − 1| is the same number. It also prints the lowest eigenvalue of H_t and that
  of H_s on N ≤ 20.
- `rho3_export` prints the weight of the natural states outside the space written, summed with their occupations,
  and their orthonormality.

For 16 ← 32 the largest part outside is (⁶Li at N_max uses N_t ≤ N_max + 2):

| channels | cuts | N_t ≤ 12 | N_t ≤ 14 | N_t ≤ 16 |
|---|---|---|---|---|
| J = 1/2, 3/2⁻ | 44, 37, 35 | below 1e-4 | below 1e-3 | below 1 % |
| 3/2⁺, 5/2⁻ | 34, 33 | below 0.1 % | 0.2–0.5 % | 2.2–4.5 % |
| 5/2⁺ | 30 | 0.5–0.6 % | 3.8 % | 15–18 % |
| 7/2, 9/2 | 23–25 | 2–7 % | 11–29 % | 32–42 % |

The natural states of ⁶Li have little weight there: weighted with their occupations, the part outside is 5.4e-6 at
N_max 14, where the states written are orthonormal to 3.4e-2 (9.0e-3 at N_max 12).

### Cut sets and cost

Cut sets of `run_srg_om.sh` (environment variable `SRG_CUTS`; the file names do not carry the cuts, so a set other
than the stock one goes to a folder of its own, by default `output/om<ħω>-large`). `stock` is the default
of the script; `generateDens.py` takes `large` for FC-SRG:

| `SRG_CUTS` | N cuts, J = 1/2⁺, 1/2⁻, 3/2⁻, 3/2⁺, 5/2⁺, 5/2⁻, 7/2⁻, 7/2⁺, 9/2⁺, 9/2⁻ | whole space stored (`full`) |
|---|---|---|
| `stock` (default) | 36, 33, 27, 26, 26, 25, 25, 24, 24, 23 | at 24 MeV: 23 min with 8 threads, 2.5 GB on disk |
| `large` | 44, 37, 35, 34, 30, 33, 25, 24, 24, 23 | at 32 MeV: 55 min with 16 threads, at most 8.9 GB of memory (5/2⁻, d = 6449), 6.1 GB on disk |

A conversion took 21 s per target energy with 16 threads (2.3 GB of memory; 1–3 min beside other jobs). Since then it
also compares the three-nucleon states of all stored rows with the block folder, which adds about 3 s for the largest
channel (5/2⁻) and brings its memory to 3.0 GB. The converted set takes 0.9 GB (16 MeV).

### Checks of the conversion

The first checks used a source set at 24 MeV with the stock cuts, stored for its whole space, where the direct
calculation at 24 MeV is the reference (from ``):

    ./run_srg_om.sh 24 16 '' output/om24full full     # source set, H(λ) and U stored for the whole space (2.5 GB at 24 MeV)
    ./run_freqconv.sh output/om24full 18 output/om18c 16   # converted set (about 30 s): srg1/srg3 of phi3_solve, SRGDIR of run_rho2.sh

⁶Li at 60 MeV and 40°; t ← s means a set converted from s to t MeV:

| check | result |
|---|---|
| 24 ← 24: E at N_max 8 / 10 | −28.2550 / −28.8506 MeV, as with the stock files |
| 24 ← 24, back3N against the filed files, N_max 8 / 10 (‖d‖/‖ρ‖) | 3.7e-5 / 3.4e-5 (repeat runs differ by 3e-5) |
| 24 ← 24 against the stock files, same Φ₃ | 2.5e-10; max \|U_t U_tᵀ − 1\| ≤ 7.4e-11 |
| dilation of the channels without file forced at ρ = 1 (NXS = 36) | identical file |
| triton J = 1/2⁺, lowest eigenvalue on N ≤ 20: 24 ← 24 / 18 ← 24 | −8.41904 / −8.42675 MeV (direct at 18 MeV −8.2806) |
| 18 ← 24, max \|U_t U_tᵀ − 1\| on target N ≤ 12 / 14 / 16 / 20, worst channel | 4.3e-6 / 2.2e-4 / 3.9e-3 / 0.20 (J = 7/2⁺, cut 24) |
| 18 ← 24, N_max 8 and 10: orthonormality of the natural states written; weight outside | 5e-10 and 4e-8; below 1e-10 |
| 18 ← 24, NXS = 28 / 32 against 36 (N_max 8) | 7e-11 / 3e-11 |
| source files with U = 1: back3N against 4 evolved − 3 pair level (U₃ term = evolved density), 24 ← 24 / 18 ← 24 | 1.4e-7 / 1.3e-6 (N_max 8, all natural states) |

18 ← 24 with the stock cuts, N_max 8 / 10: E = −28.8973 / −29.3378 MeV; n(p) of the files of 40° at p = 0.006,
0.85, 2.1 fm⁻¹ and the trace Σ w p² n over the stored channels:

| file | N_max | n(0.006) | n(0.85) | n(2.1) | trace |
|---|---|---|---|---|---|
| pair level | 8 | 16.665 | 0.9276 | 0.00120 | 0.9723 |
| back3N | 8 | 15.106 | 0.9494 | 0.00192 | 0.9533 |
| downloaded, 18 MeV | 8 | 16.405 | 0.9357 | 0.00122 | 0.9712 |
| pair level | 10 | 17.572 | 0.8898 | 0.00130 | 0.9691 |
| back3N | 10 | 15.916 | 0.9141 | 0.00201 | 0.9490 |
| downloaded, 18 MeV | 10 | 17.335 | 0.8940 | 0.00131 | 0.9672 |

The three-nucleon level lies 9.4 % below the pair level at p = 0 and its trace 0.019 lower, as in the direct
calculations at 24 MeV (10 %, 0.02). The pair level is 1.6 % (whole file) from the downloaded file; the energies of
this source lie 1.5 MeV above those of the 32 MeV source with the large cuts (table under "Why 16 MeV").

### The SRG part does not depend on ħω

Before, with the SRG evolved at the working ħω and the stock cuts, ⁴He (N_max = 16) had −28.106 MeV at 24 MeV but
−27.321 at 18 MeV, and the NN part alone does not depend on ħω. With the large set at 32 MeV as source, ⁴He (N_max =
20) has −28.2679, −28.2680, −28.2680, −28.2679 MeV at 16, 18, 20, 24 MeV (−28.268 at N_max = 16 and 18 MeV). The
triton on N ≤ 20 moves by 1.5 keV between the targets 14 and 18 MeV (−8.4579 and −8.4564 MeV).

### Why 16 MeV

Source at 32 MeV with the large cuts, files of 40°. The last column is the weight of the natural states outside the
space written (`rho3_export`); "A downloaded" is from the downloaded file of the same N_max and ħω:

| ω_t | N_max | E (MeV) | n(0.006) pair / back3N | trace pair / back3N | A pair / back3N | A downloaded | outside |
|---|---|---|---|---|---|---|---|
| 18 | 8 | −30.3945 | 16.342 / 14.863 | 0.9718 / 0.9522 | −11.623 / −11.519 | −11.619 | 3e-9 |
| 18 | 10 | −30.8541 | 17.234 / 15.657 | 0.9682 / 0.9475 | −11.665 / −11.551 | −11.656 | 3e-8 |
| 18 | 12 | −31.0837 | 17.778 / 16.142 | 0.9653 / 0.9439 | −11.655 / −11.531 | −11.637 | 2e-7 |
| 16 | 8 | −30.3448 | 17.074 / 15.600 | 0.9707 / 0.9513 | −11.394 / −11.274 | −11.378 | 4e-8 |
| 16 | 10 | −30.8705 | 17.776 / 16.198 | 0.9670 / 0.9465 | −11.529 / −11.398 | −11.508 | 3e-7 |
| 16 | 12 | −31.1174 | 18.167 / 16.533 | 0.9641 / 0.9427 | −11.574 / −11.432 | −11.544 | 1.4e-6 |
| 16 | 14 | −31.2399 | 18.651 / 16.944 | 0.9618 / 0.9400 | −11.582 / −11.430 | | 5.4e-6 |

From N_max 10 on, 16 MeV gives the lower energy (by 16 and 34 keV), which is why it is the default. Up to N_max 12 the
steps of E and A are smaller at 18 MeV. The table has the two energies with density files.

### Steps in N_max with FC-SRG 32→16

Cross section of Compton scattering on ⁶Li, one-nucleon part plus two-nucleon part at O(e²δ²), change per step of 2
in N_max:

| | energy, angle | first step | second step |
|---|---|---|---|
| FC-SRG 32→16, N_max 10→12→14 | 60 MeV, 1° | +0.24 % | +0.01 % |
| | 60 MeV, 180° | −0.21 % | −0.34 % |
| FC-SRG 32→16, N_max 12→14 | 86 MeV, 40° | −0.11 % | |
| | 86 MeV, 159° | −0.78 % | |
| old set-up `--omega 24 --srg-direct`, N_max 8→10→12 | 60 MeV, 1° | −0.78 % | −0.69 % |
| | 60 MeV, 180° | −1.42 % | −1.19 % |

The density at p near 0 still grows by 2.1–2.7 % per step from N_max 10 on, because ⁶Li is weakly bound. The pair-level
density files differ from the downloaded ones of the same N_max and ħω by 0.3–0.9 % (whole file).

### What did not help

- A lower λ_SRG (1.5 fm⁻¹): the error of the SRG space stays, and the steps in N_max do not shrink faster.
- A larger N_max at 24 MeV with the SRG evolved there: N_max 16 gives −29.54 MeV, still above the α + d threshold.
- Other bases: a selective truncation does not go together with the projector P of the method.

## What is not done

- Only the ground state, and only nuclei with T = 0 (⁴He, ⁶Li): the charge average of the forces is exact there.
  Excited states need a block Lanczos or deflation (the dense test gives the three lowest at N ≤ 6).
- Φ₁ in the antisymmetric basis of the five spectators (it would need their table, 16 GB at N ≤ 10 on the
  inductive route); the product basis gives the same densities. Φ₂ and Φ₁ are made for A ≤ 6.
- No three-nucleon Compton run on the N ≤ 12 and N ≤ 14 densities; the filed natural states and moments are its
  input.
- The multiplicity test (Q = 1 eigenspace = number of ⁶Li states) is dense, so it was made at N ≤ 6 only. At N ≤ 8
  and above, Q φ = φ holds for the eigenvector and the energy agrees, but the dimension of the space is not
  counted.

## Differences from IDEA.md

- The algebra holds exactly as stated: Q = (3 − X)/12 has the eigenvalues 1, 1/2, 1/6, 0 to 4e-15, and the factor
  20 and the truncation of h₃ give the existing energies to all digits.
- dim V ≈ 21 × the number of ⁶Li states, as estimated (22, 21.5, 21.0, 20.7 at N ≤ 4 … 10).
- The cost is not in the projection: the four-nucleon table is needed for S and is the memory limit (N ≤ 16).
- Each Lanczos step is one h₃ and three Q = six step applications. h₃ is 1–3 % of the time.
- Recomputing the angular coefficients of the step at every application would dominate the time (85 %), so they
  are kept.
- The tower needed no change: level 4 is built with `amax = 4` and `tw%amax` is then set to 6.
- Lanczos needs only 35–65 iterations from a random start inside the space.
