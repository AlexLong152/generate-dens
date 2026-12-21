# hobasis

The Jacobi oscillator basis and the programs of the ⁴He and ⁶Li chain that work in it. The folder was called
`he4/` until 7 Dec 2026, when the ⁴He programs were removed; these are the files it holds now. ⁴He is computed
by `../directphi` since 8 Dec 2026, which reproduces the numbers of the removed programs (`../directphi/README.md`).

| file | content | used by |
|---|---|---|
| `src/ho_lib.f90`, `src/fastla.f90`, `src/pairme.f90`, `src/a3basis.f90` | oscillator functions and brackets, OpenBLAS interface, pair operators, antisymmetric three-nucleon basis | compiled into `../directphi` and into the programs here |
| `src/a3_tnf.f90` (`a3_tnf`, with the module `../tnf/src/tnf_mod.f90`) | matrix of the N²LO three-nucleon force in the oscillator basis, with a trailer that holds N, J, parity, ħω, c_E, c_D and Λ (header of the source) | `../directphi/run_srg_om.sh` |
| `src/vnn_avg.f90` (`vnn_avg`) | charge average of an NN potential file; stops if a charge state of an isospin-1 block is missing | `../generateDens.py` |
| `src/rho2_table.f90`, `src/rdens.f90` (`rho2_table`) | a two-nucleon density given in the oscillator basis of the pair on the momenta and in the channel layout of a downloaded file, as it is and with the pair transformation of the SRG applied | `../directphi/run_rho2.sh` |
| `tools/dump_2N.py`, `tools/write_2N_h5.py` | a downloaded two-nucleon file as plain binary; a table of `rho2_table` as an HDF5 file in the layout of the downloaded ones | `../directphi/run_rho2.sh` |

The antisymmetric three-nucleon states are fixed only up to rotations within a block, so every block is computed once and
kept in a folder `cfp` (`src/a3basis.f90`). A program always uses the states of the file, also if it has just computed
them: of two programs that make a block at the same time, the first one decides. The programs write a file as
`NAME.part<process number>` and give it its name when it is complete.

The ⁴He programs (`a3_energy`, `a3_srg`, `he4_solve`, `he4_back`, `he4_rho1`, `a3_ff`, `pair_ucheck`, `test_ho`),
`run_a3.sh`, the inputs and the other tools were removed and are in the history of the repository (`git log --diff-filter=D --name-only -- he4`).
`rho2_table` and `rdens` are what the ⁶Li chain uses of the former `rho2_ind` and `ind2n` (reading a density, pair
transformation, comparison, table); their construction of Φ₂ for ⁴He and ³He/³H, the store and `he4_wf` were
removed on 7 Dec 2026 and are in the history as well. The module `tnf_modj` is now `../tnf/src/tnf_mod.f90`.
The rest of this file is the record of the ⁴He calculation made with them, with the folder and file names of that time.

⁴He with SRG-evolved forces up to three nucleons, and its one-nucleon density transformed back with clusters of up to
three nucleons (no four-nucleon terms), compared with the downloadable densities (Λ = 450 MeV; bare, and SRG with
λ = 1.88 fm⁻¹ for the NN and 3N forces). Everything is Fortran; the Python tools only download and read the reference
files.

## Result (2026-12-02)

Production run: ħω = 32 MeV; ⁴He with N ≤ 20; three-nucleon channels J₃^π = 1/2± … 9/2± evolved in N ≤ 36 (1/2+),
33 (1/2−), 27 (3/2−), 26 (3/2+, 5/2+), 25 (5/2−, 7/2−), 24 (7/2+, 9/2+), 23 (9/2−); multipoles ≤ 3; pair basis with 80
quanta. Tables: `results/back_sF_N20.dat` (F, S), `results/rho1_sF_N20.txt` (entries and S against the 85 downloaded files), `results/kin_all_q.dat` (the 54 kinematic
points).

1. **Truncating at three-nucleon clusters reproduces the bare one-nucleon density of ⁴He.** Deviation of the 32
   entries, max |ours − file| / (largest entry of the density), largest value over the files:

   | | q ≤ 0.82 fm⁻¹ | 0.82 < q ≤ 1.25 fm⁻¹ |
   |---|---|---|
   | evolved state vs SRG files (22 files), as is | 1.3e-4 | 3.0e-4 |
   | the same, files divided by their norm 1.0000897 | 4.7e-5 | 2.2e-4 |
   | transformed back vs bare files (63 files), as is | 8.8e-4 | 8.8e-4 |
   | the same, files divided by their norm 0.9991472 | 8.9e-5 | 2.5e-4 |

   The bare files are normalised to 0.99915 (F at q = 0), which is the whole "as is" deviation of 8.5e-4–8.8e-4.
   The entries with S are at most 4 % of the largest entry; S itself, ours/file − 1: evolved ≤ 2.2e-4; transformed
   back ≤ 3.0e-3 for q ≤ 0.82 fm⁻¹ and 5.6e-3 at q = 1.25 fm⁻¹.
2. **Functions** (n: file divided by the norm of its set):

   | q (fm⁻¹) | F evolved: ours − file n | F back (3N) − bare n | F pairs only − bare n | S evolved: ours, file (fm⁻¹) | S back (3N), bare file, pairs only (fm⁻¹) |
   |---|---|---|---|---|---|
   | 0.2027 | | −3.7e-6 | +7.3e-5 | | −7.0711e-3, −7.0780e-3, −6.628e-3 |
   | 0.5068 | −4e-6 | +2.4e-5 | +5.0e-4 | −5.8932e-3, −5.8943e-3 | −1.6972e-2, −1.7001e-2, −1.5884e-2 |
   | 0.8108 | −3.3e-5 | +2.5e-5 | +1.2e-3 | −8.5061e-3, −8.5076e-3 | −2.5194e-2, −2.5269e-2, −2.3508e-2 |
   | 1.0004 / 1.0135 | −7.4e-5 | +5.5e-6 | +1.8e-3 | −9.6756e-3, −9.6771e-3 | −2.9168e-2, −2.9286e-2, −2.7145e-2 |
   | 1.2163 / 1.2500 | −1.25e-4 | −3.6e-5 | +2.6e-3 | −1.0357e-2, −1.0358e-2 | −3.2887e-2, −3.3073e-2, −3.0473e-2 |

   The SRG shifts F by 4.0e-3 (q = 0.51) and 9.3e-3 (q = 0.81) and S by a factor 2.9–3.2; the three-nucleon clusters
   recover the shift of F to 3e-5 and S to 0.2 % (q = 0.51), 0.3 % (0.81), 0.6 % (1.25). Pairs only: F off by up to
   2.6e-3, S by 6.6–7.9 %.
3. **Energy and radius.** E = −28.2560 MeV for N ≤ 20 (−28.2515 for 16, −28.2545 for 18); density index: −28.3098 MeV
   (SRG), −28.3203 MeV (bare). Point radius² ⟨(r − R)²⟩: evolved 2.1517 fm², transformed back 2.0493 fm² (pairs only
   2.0393 fm²). The 54 keV to the index are not explained in full: the space of the three-nucleon evolution gives
   86 keV between N ≤ 28 and N ≤ 36 in the channel 1/2+ (about 16 keV more expected beyond 36), 1.9 keV for 1/2−
   (27 → 33), 0.3 keV for 3/2− (27 → 31), 0.2 keV for 3/2+ (26 → 30); N ≤ 20 in ⁴He leaves about 1.5 keV. Other candidates, not tested: the
   0.6 % difference of ⟨V_3N⟩ to the reference seen for ³H and ³He (`../VALIDATION.md`), isospin averaging, Coulomb force
   not evolved.
4. **Density index**: its 156 columns contain nothing on four-nucleon forces. The ⁴He SRG rows have `nnsrg = 1`,
   `tnfsrg = 1`, `lambdaSRGNN = lambdaSRG3N = 1.88`, `srgback = 0`; there are no back-transformed one-body ⁴He files.
5. **Stored densities**: `~/.dens-saved/rho/Rho_n=1_Z=2_N=2_energy=…MeV_Theta=…deg_wf=sms450-ho32N20_gen=srg1.88-{evolved,back3N}_20261203T000052.bin`,
   54 kinematic points × 2 = 108 files of 1352 bytes (layout in the header of `src/he4_rho1.f90`).

## Two-nucleon density by the inductive construction (2026-12-03)

`src/ind2n.f90` (module, any A, J, T) and `src/rho2_ind.f90` (driver). Input: Φ_1 of the nucleus, i.e. amplitudes of
[cluster state β of A−1 nucleons] × [nucleon A], and the table Φ_1[β] of the cluster states (amplitudes of β in
[state γ of A−2 nucleons] × [nucleon A−1]; coefficients of fractional parentage). Steps: successor
Φ_2 = Σ_β Φ_1[β] Φ_1 (one matrix product per channel); coupling of the two active nucleons to pair partial waves
(recoupling and a rotation of two Jacobi coordinates); sum over the spectator states with the shift
exp(i q·(R_pair − R)). Result: reduced densities R^{KLk} in the oscillator basis of the pair, from which every entry
(α′ m′, α m; M′ M; p′, p) at any direction of q follows.

Providers: ⁴He (`he4_wf`, `a3basis`: β = antisymmetric three-nucleon states, γ = pair states); ³He/³H (Faddeev wave
function of `../faddeev` projected on oscillator functions; γ = nucleon 1, Φ_1[β] = recoupling of the pair).

SRG, clusters up to three nucleons, per pair: ρ = (A−2) ρ[U3ᵀΨ; pair inside the triple] − (A−3) ρ[U2ᵀΨ; pair].
U2 acts on the pair index of the reduced densities (any nucleus). For A = 4 the triple is the cluster of Φ_1: U3ᵀ is
applied to Φ_1, and the coupling step returns Φ_2 with the roles exchanged (pair 1 2 inside the triple as the pair of
the density, nucleons 3 4 as spectators, all their states). A > 4 needs Φ_3 for this term (not done).

Check on ³He (J = 1/2, downloaded file 131.857 MeV, 59.98°, wave function with j12 ≤ 10, ħω = 20 MeV):
max |ours − file| / largest value 3.2e-4, 2.9e-4, 7.4e-5 for N ≤ 75, 90, 105 (rms 2.4e-7, 2.2e-7, 8.3e-8), diagonal sums
0.947023 against 0.947001; frame k ∥ z, q = k − k′ (other frames 8e-3 … 2e-2). The projection integrates the cubic
spline through the mesh values on a fine mesh (on the mesh of the wave function the functions with many nodes are not
orthonormal: norm 1.00024 at N ≤ 90 before this correction, 0.999986 after; wave function 0.999987).

⁴He (wave function N ≤ 20, ħω = 32 MeV, three-nucleon spaces N ≤ 36/33, j12 ≤ 5, pair basis 80 quanta), 11 downloaded
files; deviation = max |ours − file| / largest value of both, file divided by its diagonal sum at q → 0 (SRG 1.00014,
bare 0.998497):

| | max | max without the first momentum point | rms | max with weight p p′ √(w w′), entries m12′ = m12 | diagonal sums, ours − file |
|---|---|---|---|---|---|
| evolved against SRG files (5) | 2.9e-2 … 3.4e-2 | 0.8e-2 … 1.1e-2 | 2.5e-5 … 3.6e-5 | 2.2e-3 … 2.8e-3 | ≤ 6e-6 |
| back (3N) against bare files (6) | 3.6e-2 … 4.0e-2 | 1.2e-2 … 1.5e-2 | 3.4e-5 … 4.5e-5 | 3.8e-3 … 4.7e-3 | −9e-5 … +2.8e-4 (q = 0: −1.6e-4) |
| back (pairs only) against bare files | 9.8e-2 … 1.0e-1 | the same | 2.7e-4 | 1.0e-1 | −1.4e-3 … −7.7e-3 |
| evolved against bare files | 1.1e-1 | the same | 3.2e-4 | 1.5e-1 | −1.4e-3 … −7.7e-3 |

- Small pair momenta: the ⁴He files jump at their first momentum point (p12 = 0.0017 fm⁻¹): the ³S₁ diagonal at the
  points 1–4 relative to point 2 is 1.0233, 1, 0.9979, 0.9917 (bare: 1.0251; ¹S₀: 1.006; the ³He file: 1.0002), a
  factor 1.012 per momentum argument, which a smooth function of p² cannot have. About 2.3 % of the 3–4 % at that
  point is this jump; the rest, about 1 % for p12 ≲ 0.1 fm⁻¹ (2.3 % with N ≤ 16), is the resolution of the oscillator
  basis of the ⁴He wave function. The weight p² dp vanishes there.
- The downloaded ⁴He files agree with the frame k ∥ z, q = k − k′ in the entries with m12′ = m12 (90°: weighted
  2.6e-3; q ∥ z: 1.1e-2; q reversed: 6.8e-3). Their entries with m12′ ≠ m12 are ≤ 3e-7 at every angle. For J = 0 the
  density is Σ_K (−1)^(j−m) ⟨j′m′ j −m|K κ⟩ (4π/K̂) Y_Kκ(q̂) R^K, which has κ = m′ − m ≠ 0 unless q̂ ∥ z; ours are up to
  6.4e-3 of the largest value at 100 MeV, 90°.
- Role exchange for the antisymmetric state (pair 1 2 with spectators 3 4 against pair 3 4 with spectators 1 2):
  3e-17. Pair basis 60/80/100 quanta: 4e-7 in the diagonal sums.
- Time (32 threads): 43 s once (40 s of it the coupling of U3ᵀΨ), 5.1 s per kinematic point (both densities).
  Production 2026-12-03: the 95 distinct points of ⁴He, Λ = 450 in the index (75 bare, 22 SRG; `input/kin_4He_all.dat`,
  up to q = 6 fm⁻¹; compared with files only up to 1.25 fm⁻¹) in 528 s; saved on the user's choice: 190 files, 668 MB,
  `~/.dens-saved/rho/Rho_n=2_Z=2_N=2_…_wf=sms450-ho32N20_gen=srg1.88-{evolved,back3N}_20261203T….bin`
  (0.40 MB and 6.97 MB per point; log `results/rho2_all_sF_N20.txt`, comparisons `results/rho2_check_sF_N20.txt`).
- Channels of the triple without a transformation file (weight 7.4e-6 of the norm) enter the three-nucleon term
  untransformed, i.e. with the opposite sign of their pair correction.
- Independent review (`checks/review_rho2/`): m-scheme calculation without recoupling coefficients, rotation
  generator or multipole expansion (random amplitudes; A = 3, 4, 5, 6; J = 0 … 2; mixed T) against the module: ≤ 8e-15,
  also for the exchanged roles; 17 single mutations of phases, 6j arguments and the angle all detected (2e-3 … 9e-2);
  u from U H Uᵀ = H_λ (1e-3 MeV; other ordering 0.8–35 MeV); pair term by the independent route U2ᵀ on the strands:
  5e-17; the counting 2 ρ3 − ρ2 against the alternatives (weighted 7.8e-3 against 5e-2 … 3e-1). No defect in the
  module; corrected afterwards in the driver: projection of the Faddeev wave function, default of the largest
  multipole for J > 0, comment lines of the point list, the deviation without the first momentum point. Not covered:
  ⁴He entries with m12′ ≠ m12 against a reference (none exists), A ≥ 5 with a physical wave function, ³H.

## Method

1. **Forces.** SMS N⁴LO⁺ (450 MeV) NN potential on the mesh `radial_mesh(200, 48, 5, 10, 36)`, isospin-1 blocks
   averaged over nn, np, pp with weights 1/3 (`vnn_avg`); Coulomb force with weight 1/3 in the isospin-1 pairs, not
   evolved. N²LO three-nucleon force with the constants of the density files (c_D = 0.8918, c_E = −0.38595), pair
   states j12 ≤ 5 (`a3_tnf`, module `../tnf/src/tnf_mod.f90` with `twoJ` of its options).
2. **Evolution.** NN: `../srg/srg_nn` (potential and U₂). Three nucleons: for every channel J₃^π (T = 1/2) the
   Hamiltonian T + V_NN + V_3N in the antisymmetric Jacobi oscillator basis (ħω = 32 MeV, N ≤ NMAX₃) is evolved with
   dH/ds = [[T, H], H] to λ = 1.88 fm⁻¹ (`a3_srg`); kept are H(λ), T and the rows of U₃ for N ≤ 20.
3. **⁴He** (`he4_solve`): antisymmetric Jacobi oscillator basis, N ≤ 20 (7775 states); Hamiltonian = cluster operator
   (3/2) T₃ + 2 V_NN(3) + 4 V_3N with V_3N = H₃(λ) − T₃ − V_NN(3)(λ) (induced and evolved three-nucleon force) in the
   channels with a file. No induced four-nucleon force.
4. **Operators transformed back** (`he4_back`): for a one-nucleon operator, with Ψ the evolved state,

       X = X_λ + 3 Δ₃ − 3 Δ₂,   Δ₃ = ⟨Ψ| U₃ o₃ U₃ᵀ − o₃ |Ψ⟩,   Δ₂ = ⟨Ψ| U₂ o₁ U₂ᵀ − o₁ |Ψ⟩

   (U₃ for the nucleons 1 2 3, U₂ for the pair 1 2; "pairs only" is X_λ + 3 Δ₂). Two functions fix the density of a
   J = 0 nucleus: the point form factor F(q) = ⟨exp(i q·(r_i − R))⟩ and the spin-orbit function
   S(q) = ⟨(j₁(q r)/r) σ·ℓ⟩ (r, ℓ of one nucleon relative to the centre of mass). The operators of nucleon 3 and of
   nucleon 1 are expanded in multipoles of two Jacobi coordinates (formulas in the header of `src/he4_back.f90`).
5. **Density entries** (`he4_rho1`): the 32 entries (2m_s, 2m_t, 2M, 2m_s′, 2m_t′, 2M′, κ, K) of the files are

       K = 0:  δ(m_s, m_s′) F/4
       K = 1:  δ(m_s, m_s′) (F/4) e_κ·(−k/4 − 3q/8)  −  (i/8) S ⟨m_s|σ|m_s′⟩·(e_κ × q̂),

   k = ω ẑ, k′ = ω (sin θ, 0, cos θ), q = k − k′ (structure read off the downloaded files, `tools/so_fit.py`).

- Reaction test (2026-12-03; `inductiveN/test-densGeneration/`, section ⁴He): two-body π–⁴He code of DensityScattering
  (threshold kernel, all diagrams, j12max = 1) with the generated densities written in the layout of the downloaded
  files (`table` in the namelist, then `tools/write_2N_h5.py`), amplitudes in 10⁻³/m_π:

  | density (kinematics of the file) | set | π⁻ | π⁰ | (set − downloaded) / downloaded |
  |---|---|---|---|---|
  | bare, 131.857 MeV, 0° (q = 0) | downloaded | −52.06106 | −48.67515 | |
  | | generated, back (3N clusters) | −52.36734 | −48.94546 | +5.9e-3, +5.6e-3 |
  | | generated, back (pairs only) | −50.88353 | −47.55439 | −2.3e-2, −2.3e-2 |
  | | generated, evolved (no back-transformation) | −43.08299 | −40.18278 | −17.2 %, −17.4 % |
  | bare, 132.620 MeV, 59.99° (q = 0.672 fm⁻¹) | downloaded | −49.04794 | −45.85501 | |
  | | generated, back (3N clusters) | −49.35747 | −46.12933 | +6.3e-3, +6.0e-3 |
  | | the same, entries with m12′ ≠ m12 set to zero | −49.35747 | −46.12933 | the same to 1e-13 |
  | SRG 1.88 fm⁻¹, 50 MeV, 1° (q = 0.0044 fm⁻¹) | downloaded | −43.10839 | −40.20513 | |
  | | generated, evolved | −43.08288 | −40.18268 | −5.9e-4, −5.6e-4 |

  - Like against like (evolved density against the SRG file): 6e-4, of which 1.4e-4 is the norm of the file (1.00014).
  - Against the bare file the sequence evolved, pairs, three-nucleon clusters gives −17 %, −2.3 %, +0.6 %. Of the
    0.6 %, 0.15 % is the norm of the bare file (0.998497; pair form factor of the code in j12 ≤ 1: 0.974396 downloaded,
    0.975226 generated). The rest (0.4 %) has the size of the corresponding one-body result (spin–orbit function
    0.1–0.6 %); the four-nucleon cluster term and the space N ≤ 20 are not separated.
  - This kernel does not use the entries with m12′ ≠ m12 (third row of the second block), so it does not test the
    entries that the downloaded ⁴He files lack.
  - Export check: the generated HDF5 file read back against the downloaded one gives the numbers of `rho2_ind`
    (60°: max 3.86e-2, 1.37e-2 without the first momentum point, rms 4.49e-5; with momenta or channels transposed the
    rms is 9.8e-5). Not checked independently.

## How to run

Of the commands below, `make`, `vnn_avg`, `srg_nn`, `tools/dump_2N.py` and `tools/write_2N_h5.py` can still be run;
the others belong to the removed programs. `rho2_table` takes a namelist as `rho2_ind` did, with `load` only; it is
written by `../directphi/run_rho2.sh` (variables: header of `src/rho2_table.f90`).

    make                           # a3_tnf, vnn_avg, rho2_table
    # potential files (bare file with the three charge states on the fine mesh -> average -> evolution)
    ./vnn_avg output/vnn_sms450_fine.bin output/vnn_sms450_fine_4He.bin 0.3333333333333333 0.3333333333333333 0.3333333333333333
    ../srg/srg_nn output/vnn_sms450_fine_4He.bin 1.88 output/vnn_sms450_fine_4He_srg1.88.bin output/u_sms450_fine_4He_srg1.88.bin 200 48 5 10 36
    # three-nucleon channels: run_a3.sh TWOJ PAR NMAX TAG [NLOW [LAMBDA [OMEGA [THREADS]]]]
    ./run_a3.sh 1 0 36 x2          # J = 1/2+, N <= 36: 15 min on 10 threads
    # 4He and the functions F, S at the photon energies and angles of a list ("energy_MeV angle_deg" per line)
    ./he4_solve 32 20 output/vnn_sms450_fine_4He_srg1.88.bin 0.3333333333333333 output/srg3_4He_sF output/wf_4He_sF_om32_N20.bin
    ./he4_back output/wf_4He_sF_om32_N20.bin output/srg3_4He_sF output/u_sms450_fine_4He_srg1.88.bin results/kin_all_q.dat results/back_sF_N20.dat 3 80 2 3
    # densities: comparison with the downloaded files; "save" writes them to ~/.dens-saved/rho (default: not saved)
    ./he4_rho1 results/back_sF_N20.dat sms450-ho32N20 nosave densfiles/files.txt densfiles

    # two-nucleon densities (namelist: header of src/rho2_ind.f90; save = .false. by default)
    python -I tools/dump_2N.py densfiles/twobody-….h5 densfiles/dumps/NAME.bin     # reference file -> plain binary
    ./rho2_ind input/rho2_4He_check.nml          # 11 files, evolved and transformed back, 100 s
    ./rho2_ind input/rho2_3He_132_60_conv.nml    # check of the module on 3He, 35 s
    python -I tools/list_2N_kin.py INDEX.h5 2 2 450 > input/kin_4He_all.dat          # points of the index
    # files for the reaction codes: tables on the momenta of the reference dumps, then HDF5 (template = downloaded file)
    ./rho2_ind input/rho2_4He_react.nml          # table = 'output/tables/4He': 443 MB per table, 114 s for 3 points
    python -I tools/write_2N_h5.py densfiles/twobody-….h5 output/tables/4He_…_back3N.bin OUT/twobody-….h5
    inductiveN/test-densGeneration/run_reaction_4He.sh                                    # 9 runs together, 8 min

`output/srg3_4He_<set>_J<2J><p|m>.bin` are links to the channel files of a set. Reference files:
`python -I tools/download_4He.py INDEX.h5 densfiles` (addresses `<base>/<hashname>.gz`), then `tools/ff_from_files.py`,
`tools/so_fit.py` (F and S of every file), `tools/compare_ff.py` (quick table).

## Programs

| File | Content |
|---|---|
| `src/ho_lib.f90`, `src/fastla.f90` | Wigner coefficients, oscillator functions, rotations of two Jacobi momenta; OpenBLAS of numpy |
| `src/pairme.f90`, `src/a3basis.f90` | pair operators in the oscillator basis; antisymmetric three-nucleon basis (LS blocks, jj expansion) |
| `src/a3_energy.f90`, `src/a3_srg.f90`, `src/a3_tnf.f90`, `src/tnf_modj.f90` | three nucleons: energies, evolution of one channel, matrix of the three-nucleon force |
| `src/he4_solve.f90` | ⁴He ground state |
| `src/he4_back.f90` | F and S: evolved, and transformed back with pair and three-nucleon clusters |
| `src/he4_rho1.f90` | 32-entry density from F and S, comparison with files, store |
| `src/ho_ops.f90`, `src/he4_wf.f90` | multipole tables of one coordinate; ⁴He wave function and three-nucleon transformations (shared by `he4_back` and `rho2_ind`) |
| `src/ind2n.f90`, `src/rho2_ind.f90` | two-nucleon density by the inductive construction (any nucleus with a provider), SRG back-transformation, comparison, store |
| `tools/download_4He_2N.py`, `tools/dump_2N.py`, `tools/list_2N_kin.py`, `tools/write_2N_h5.py` | interface to the index and the downloaded two-nucleon files; `write_2N_h5.py` writes a table of `rho2_ind` as an HDF5 file of the downloaded form |
| `src/a3_ff.f90`, `src/pair_ucheck.f90`, `src/test_ho.f90`, `src/vnn_avg.f90` | checks and helpers |
| `run_a3.sh` | three-nucleon force and evolution of one channel |
| `results/` | final tables and logs |

## Checks

1. Three-nucleon evolution: |U Uᵀ − 1| ≤ 3.2e-12, |U H(0) Uᵀ − H(λ)| ≤ 1.6e-9 MeV, lowest eigenvalue unchanged to
   2e-11 MeV (14 channel runs, logs `logs/a3_srg_4He_*.log`).
2. Three-nucleon force in the oscillator basis: table route against the direct application of the module, 4.4e-15 MeV
   (N ≤ 8); symmetry of the matrix 2e-15.
3. Pair transformation in the oscillator basis (`pair_ucheck`): |U H Uᵀ − H_λ| = 8e-3, 1e-3, 7e-5 MeV with 36, 60, 90
   quanta; the other ordering fails (18–35 MeV).
4. Sum rules of `he4_back` (operator without transformation, three coordinate sets: nucleon 4, nucleon 3 in the
   three-nucleon coordinates, nucleon 1 in the coordinates (12)(34)): F equal to 3e-7 and 4e-6 at q = 1.25 fm⁻¹
   (multipoles ≤ 3 and ≤ 2; 2e-9 with ≤ 4), radius² equal to 1e-8; S equal to 1e-10 relative at q = 0.02 fm⁻¹ and to
   2e-7, 1e-6 fm⁻¹ at q = 1.25 fm⁻¹. These test the multipole forms, not the transformations.
5. Cut-offs of the back-transformation (N ≤ 16, q = 0.51, 0.81, 1.25 fm⁻¹): multipoles of F 2 → 3: 1e-8, 1e-7, 1.5e-6;
   multipoles of S 2 → 3: 7e-7, 7e-6, 5e-5 fm⁻¹; pair basis 60 → 90 quanta: 2e-7 in F, 1e-8 fm⁻¹ in S; pair multipoles
   2 → 4: 2e-8. Pair term alone with 20 … 110 quanta: converged to 1e-8 from 80.
6. Model spaces: ⁴He N ≤ 16 → 20 changes F by −1.8e-4 (q = 0.51) to −4.0e-4 (q = 1.22 fm⁻¹), S by 1e-6 fm⁻¹; channel
   1/2+ N ≤ 28 → 36: E by −86 keV, F by +1.4e-4 … +5.0e-4; 1/2− 27 → 33: −1.9 keV, F 2e-6, S −6e-6 fm⁻¹; 3/2− 27 → 31:
   −0.3 keV, F 1e-6, S 3e-7 fm⁻¹; 3/2+ 26 → 30: −0.2 keV, F 1e-6 … 3e-6, S 4e-7 … 8e-7 fm⁻¹ (the last two are not in the
   production set).
7. Reference files: 6 (1 − F/F(0))/q² of the bare files rises from 2.02 fm² (q = 0.02) to 2.04 fm² (q = 0.1 fm⁻¹),
   which a form factor of a positive density cannot do; ours falls from 2.0493 to 2.0459 fm² and agrees with the files
   from q = 0.2 fm⁻¹ on (2.0336 against 2.0330 fm²). The files therefore carry an error of about 1e-5 in F at small q.
   The entries with K = 1 without spin flip of the bare files deviate from (F/4)(−k/4 − 3q/8) by up to 0.5 % of their
   value (coefficient of q between −0.3750 and −0.3768).
8. Independent review of `he4_back` (spin-orbit part) and `he4_rho1` with a separate calculation (own derivation of the multipole form and of the factors +3 Δ₃ − 3 Δ₂; operator identity checked numerically to 2e-16; tables of `orbtab` against direct integration, 2e-11; a dilation and a rotation of the tensor-coupled pair states used as known transformations in an instrumented copy: Δ₃ and Δ₂ of S and F reproduced to 1e-15; bounds-checked run; 1 against 4 threads): no defect that changes the numbers. Applied afterwards: check NPAIR ≥ N, description of QFILE, more digits for energy and angle, a row limit, the count of list entries, comments on the sign for c < 0, and S compared directly (in units of the largest entry a wrong S would only show as 1e-2). Its tests are in `checks/review_he4/`; the report exists only as returned text. Not covered: the N ≤ 20 run, the content of the U files, the size of the four-nucleon terms.
9. Triton with the three-nucleon force in the same code (ħω = 32 MeV, N ≤ 36, c_E of the set `fit`): −8.4757 MeV
   (28: −8.4487, 32: −8.4680; Faddeev −8.4827). Its form factor in the low space N ≤ 20 is not a test: the radius is
   1.636 fm against 1.69 fm of the files (space too small for the triton).

## Not done

- Induced four-nucleon force and four-nucleon clusters of the operator (the point of the test).
- Other ħω, larger three-nucleon spaces than N ≤ 36, N > 20 for ⁴He (needs channel files with a larger low space).
- Two-nucleon densities: three-nucleon term of the back-transformation for A > 4 (needs Φ_3); files in the layout of the
  downloaded ones (HDF5) for all 95 points (written for three; 8–230 MB each as float64 with gzip); a reaction
  that uses the entries with m12′ ≠ m12.
- Coulomb force and charge dependence in the evolution (the state has T = 0 exactly; the files have F_n = F_p).
