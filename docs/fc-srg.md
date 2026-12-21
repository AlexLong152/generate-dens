# Frequency-converted SRG (FC-SRG)

For ⁶Li the three-nucleon SRG is evolved once in an oscillator basis of ħω = 32 MeV and then converted to the ħω of
the calculation. We call this the frequency-converted SRG, FC-SRG, and write a set as FC-SRG 32→16: evolved at 32 MeV,
used at 16 MeV. It is the frequency conversion of Roth et al. [12], applied to the three-nucleon part of the
Hamiltonian and also to the transformation U. Numbers in brackets refer to [references.md](references.md).

## What it does for us

### The problem

The oscillator basis needs forces softened by the SRG ([method.md](method.md)). The NN force is evolved in momentum
space. The NN and three-nucleon forces together are evolved in the three-nucleon space, in an oscillator basis,
channel by channel. That basis had the ħω of the calculation, and its N cuts were chosen for the dimension of the
matrices, about 3000 per channel, and not for convergence. The space is too small, the more so the lower ħω:

- ⁴He depended on ħω: −27.32, −28.11 and −28.26 MeV at 18, 24 and 32 MeV. With the NN force alone it does not
  (−29.8466 MeV at 18 and at 24 MeV), so the solver is not the cause.
- ⁶Li came out 1.9 MeV too high: −29.41 MeV at N_max = 14 with ħω = 24 MeV (1.8 MeV at N_max = 16), where LENPIC
  published −31.32(6) MeV for this Hamiltonian [3]. That is 0.9 MeV above its own α + d threshold: ⁴He from the same
  files and the deuteron give −30.33 MeV. A state that is not bound against break-up spreads further with every step
  of the basis, so the density at low momentum kept growing with N_max.
- ⁶Li is weakly bound and needs a low ħω to reach large distances. Lowering ħω made the SRG space worse.

### The fix

We evolve the three-nucleon SRG once at 32 MeV with larger cuts. Its three-nucleon part and its transformation are
carried to the working ħω by expanding the oscillator states of one frequency in those of the other. The nucleus is
then run at ħω = 16 MeV. A weakly bound nucleus needs a low ħω, and there the space of an SRG evolved at the working
ħω is smaller still.

`generateDens.py` does this by default for ⁶Li.

### What we gain

| | before: SRG evolved at the working ħω | FC-SRG 32→16 |
|---|---|---|
| E(⁶Li) at N_max 12 / 14 / 16; published −31.32(6) MeV | −29.20 / −29.41 / −29.54 MeV (ħω = 24 MeV) | −31.117 / −31.240 / −31.302 MeV |
| ⁶Li against its α + d threshold; experiment 1.47 MeV below | 0.8 to 1.1 MeV above it (threshold −30.33 MeV) | 0.81 MeV below it at N_max 16 (threshold −30.49 MeV) |
| E(⁴He) at ħω = 18 / 24 MeV | −27.32 / −28.11 MeV | −28.268 / −28.268 MeV, the same to 1 keV over 16–24 MeV |
| ⁶Li Compton cross section at 60 MeV and 1°, change per step of 2 in N_max | −0.78 %, then −0.69 % (N_max 8→10→12) | +0.24 %, then +0.01 % (N_max 10→12→14) |
| the same at 180° | −1.42 %, then −1.19 % | −0.21 %, then −0.34 % |

The cross section is the one-nucleon part plus the two-nucleon part at O(e²δ²). At 86 MeV the step from N_max 12 to
14 is −0.11 % at 40° and −0.78 % at 159°. The downloaded density files undo the SRG for pairs only [7]. Our density
at the same level (16 MeV, pair level) gives a cross section at 60 MeV and 40° within 0.33 % (N_max 14) and 0.40 %
(N_max 16) of the one from the downloaded files (N_totmax 14, ħω = 18 MeV).

### What it costs

The set at 32 MeV is made once: 55 min with 16 threads, 8.9 GB of memory, 6.1 GB on disk, and 1.6 GB of force matrices
(`tnf_N*.bin`) that can be deleted afterwards. `generateDens.py` asks before it starts it. Each conversion to a
working ħω takes about 20 s.

## How to use it

```
python3 generateDens.py phi 6Li --Nmax 12              # Φ at ħω = 16 MeV with FC-SRG 32→16
python3 generateDens.py density 6Li --angles 40 125    # density files at 60 MeV from the stored Φ
```

No option is needed: ⁶Li runs at ħω = 16 MeV with FC-SRG 32→16. The first run asks, makes the set at 32 MeV and
converts it; later runs find the converted set. ⁴He keeps ħω = 24 MeV with the SRG evolved at 24 MeV, the set-up of
its checks against the four-nucleon wave function. Its energy is then −28.11 MeV, 0.16 MeV above the value with FC-SRG
(`--srg-omega 32`).

| option | effect |
|---|---|
| `--omega W` | another working ħω; the set of 32 MeV is converted to W (FC-SRG 32→W) |
| `--srg-omega W` | FC-SRG from a set evolved at W MeV; also gives FC-SRG to ⁴He (`--srg-omega 32`) |
| `--srg-cuts large\|stock` | N cuts of the space of the SRG (table in Method); `large` is the default with FC-SRG, `stock` without |
| `--srg-direct` | no FC-SRG: the SRG is evolved at the working ħω itself, 24 MeV if `--omega` is not given. The old set-up of ⁶Li is `--omega 24 --srg-direct` |

`density` takes the same options and picks the stored Φ of that set-up. `--srg-direct` and `--srg-omega` exclude each
other. With `--srg-omega W --omega W` nothing is converted: the set evolved at W with the large cuts is read as it is.
When the SRG is evolved at a working ħω other than 24 MeV (or 32 MeV with the large cuts), the script prints a
warning.

Files:

- `directphi/output/om32-large-full`: the source set, H(λ) and U of every channel for its whole space.
- `directphi/output/om16-from32-large`: the converted set (`om<ħω>-from<source>-<cuts>`). It is the SRG folder of
  the solver and of `run_rho2.sh`, and the one whose sha256 the Φ file records. Only a new working ħω needs the
  source set again.
- Φ and density files carry `-srg3=from32-large` in their names, as in
  `6Li-output/phi-N_max=12-omegaH=16-lambdaSRG=1.880-LambdaCut=450-srg3=from32-large.h5`. Files of the old set-up
  have `omegaH=24` and no such tag. `generateDens.py list` shows the SRG of each stored Φ.

By hand, from `directphi/` (threads as second and fourth argument; the heads of the scripts have the others):

```
SRG_CUTS=large ./run_srg_om.sh 32 16 '' output/om32-large-full full        # source set at 32 MeV, whole space
./run_freqconv.sh output/om32-large-full 16 output/om16-from32-large 16    # FC-SRG 32→16
```

The converted folder then gives `srg1` and `srg3` of `phi3_solve` (`FOLDER/srg3_T1`, `FOLDER/srg3_T3`) and `SRGDIR` of
`run_rho2.sh`, which also needs `OMEGA=16` ([by-hand.md](by-hand.md)).

## Method

The index s marks the source energy at which the SRG is evolved, t the target energy of the calculation.
`a3_freqconv` converts one channel; `run_freqconv.sh` runs it for all channels of a folder.

### The overlap of the two bases

The oscillator lengths β of both Jacobi momenta are proportional to b ∝ ω^(−1/2), so the bases of the two energies are
related by a dilation with ρ = β_s/β_t = √(ω_t/ω_s). R_nl(x) with x = kβ is the momentum-space function of
`directphi/INTERFACE.md`. The module `dilation` (`directphi/src/dilation.f90`) has the overlap in three steps:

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

- The converted file is of version 2 (`directphi/src/srg3file.f90`): its header also gives the ω of the bare space
  and `ukind` (1: U follows). Files of `a3_srg_t` (version 1) mean a bare space at their own ω. `h3_build` reads
  both; a reader of version 1 stops at a file of version 2 (its first word is −2).
- A source stored only up to N = 20 gives a file without U (`ukind = 0`), good for energies and the pair-level
  density; `rho3_export` stops on it, and on a file of version 1 whose U is exactly 1 (a conversion of the
  Hamiltonian alone written by an earlier script).
- The three-nucleon states of `directphi/output/cfp` are fixed up to rotations within a block
  (`directphi/README.md`, "The folder of three-nucleon blocks must be the one of the SRG files"). The converted
  files refer to the blocks the source set was made with, and every calculation with them must use the same folder.

### The density file with a converted set

The density file undoes the SRG transformation: for pairs with U₂ (pair level), and for clusters of three nucleons
with U₃ (`back3N`, the file that `density` writes).

- `rho3_export` writes the natural states of ρ₃ in the basis of the bare energy when the files are converted
  (version 2 of the states file, `directphi/INTERFACE.md`): the channels with a file through U_t, those without
  (J_a ≥ 11/2) by the dilation of their jj states up to N ≤ NXS (9th argument, `NXS` of `run_rho2.sh`; default the
  largest cut of the files). All channels are then in one basis, also the elements of ρ₃(q) between a channel with
  a file and one without.
- `rho2_from3` takes the matrix elements of the third nucleon and writes the pair density in that basis, while the
  moments of ρ₃(q) keep the scale of the density. It needs the quadrature of the section "Radial integrals at high
  oscillator quanta" of `directphi/README.md` for the large set (J = 1/2⁺ up to N = 44).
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
than the stock one goes to a folder of its own, by default `directphi/output/om<ħω>-large`). `stock` is the default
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
calculation at 24 MeV is the reference (from `directphi/`):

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

## Why we think it is converged

No extrapolation in N_max is used. We judge by the steps between computed model spaces, by the ħω independence of ⁴He
and the triton, and by the published energy.

### ⁶Li with FC-SRG 32→16

![⁶Li convergence with N_max, FC-SRG against the standard SRG](figures/6Li-convergence.png)

The figure has the energy, the two-nucleon density of the 40° file at the lowest pair momentum, and the amplitude A
below, for FC-SRG 32→16 and for the SRG evolved at ħω = 24 MeV itself (`figures/6Li-convergence.csv`).

A is the amplitude A(1,1,++) of the two-nucleon Compton amplitude at 60 MeV and 40° in 1e-4 MeV⁻¹. It comes from the
pair-level density files (U₂ only), and the last row from the files of `density` (back3N). Steps of A are relative to
|A|, so a negative step is a growing magnitude:

| N_max | 6 | 8 | 10 | 12 | 14 | 16 | |
|---|---|---|---|---|---|---|---|
| E (MeV) | −29.2318 | −30.3448 | −30.8705 | −31.1174 | −31.2399 | −31.3020 | published −31.32(6) |
| step of E (MeV) | | −1.113 | −0.526 | −0.247 | −0.122 | −0.062 | |
| A, pair level | −11.051 | −11.394 | −11.529 | −11.574 | −11.582 | −11.573 | downloaded, N_max 12: −11.544 |
| step of A | | −3.1 % | −1.2 % | −0.40 % | −0.07 % | +0.08 % | |
| A, back3N | | −11.274 | −11.398 | −11.432 | −11.430 | | |

- Each energy step is about half the one before, and the value at N_max 16 lies inside the uncertainty of the
  published energy. At 24 MeV with the stock SRG files the last two steps are about twice as large (−0.212 and −0.133
  MeV), and A (back3N) still moves by +0.9 % from N_max 12 to 14.
- A moves by less than 0.1 % per step from N_max 12 on, at the pair level and with back3N.
- The pair-level files differ from the downloaded ones of the same N_max and ħω by 0.3–0.9 % (whole file).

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

The comparison of this cross section with experiment is in [compton-6Li.md](compton-6Li.md).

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

## Open points

- The steps of the cross section at back angles are small but not shrinking: −0.21 %, then −0.34 % at 60 MeV and
  180°.
- The independence of ħω has not been tested for the ⁶Li cross section with the converted set. Only 16 MeV was run.
  In the amplitude A the two energies of the table above are further apart than the steps in N_max: −11.432 at
  16 MeV and −11.531 at 18 MeV (back3N, N_max 12), a difference of 0.9 %.
- The remaining error of the SRG space in E(⁶Li) is estimated at about 0.1 MeV. It has not been measured.
- The density at p near 0 still grows by 2.1–2.7 % per step from N_max 10 on, because ⁶Li is weakly bound. Over the
  same two steps the Compton amplitude changes by 0.3–0.4 % and then by less than 0.1 %.
- At N_max 14 the natural states written for the density file are orthonormal to 3.4e-2 only, with a weight of
  5.4e-6 outside the space.
- No extrapolation in N_max is used anywhere, so every number above is that of a finite model space.

## What did not help

- A lower λ_SRG (1.5 fm⁻¹): the error of the SRG space stays, and the steps in N_max do not shrink faster.
- A larger N_max at 24 MeV with the SRG evolved there: N_max 16 gives −29.54 MeV, still above the α + d threshold.
- Other bases: a selective truncation does not go together with the projector P of the method.
