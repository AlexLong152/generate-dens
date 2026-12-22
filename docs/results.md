# Results

Energies and comparisons with the downloaded densities for ³H, ³He, ⁴He and ⁶Li. The times and the memory of the
runs are in [timings.md](timings.md), the checks behind the numbers in [`VALIDATION.md`](../VALIDATION.md) and in
the READMEs of the code folders.

## ³H and ³He

Two sets of constants are used. `pub` has the published values (c_E = −0.38595). In `fit`, c_E is changed by 0.3 % to
−0.384809, so that E(³He) equals the energy quoted with the reference densities. `fit` is the default of
`generateDens.py`.

| | ³He pub | ³He fit | ³He reference | ³H pub | ³H fit | ³H reference |
|---|---|---|---|---|---|---|
| E (MeV) | −7.738245 | −7.739674 | −7.7396739 | −8.481229 | −8.482730 | −8.4831 |
| ⟨T⟩ (MeV) | 34.7168 | 34.7214 | 34.72 | 35.4554 | 35.4600 | 35.46 |
| ⟨V_NN⟩ strong + Coulomb (MeV) | −42.0065 | −42.0112 | −42.0112 | −43.4809 | −43.4856 | |
| ⟨V_3N⟩ (MeV) | −0.4485 | −0.4499 | −0.452 | −0.4557 | −0.4571 | −0.460 |
| norm in the 62 channels with j12 ≤ 5 | 0.999564 | 0.999564 | 0.999534 | 0.999614 | 0.999615 | 0.999588 |
| point proton radius (fm) | 1.77042 | 1.77025 | 1.76999 | 1.58036 | 1.58024 | |
| P_D (%), in the 62 channels | 7.220 | 7.220 | | 7.244 | 7.244 | |
| P_D (%), overlap form 3⟨ψ\|P_L\|Ψ⟩ | 7.258 | | 7.26 | 7.278 | | 7.28 |
| E with T = 1/2 only (MeV) | −7.750897 | | | −8.481787 | | exp. −8.481798 |
| P(T = 3/2) (%) | 5.5e-3 | 5.5e-3 | | 1.0e-3 | 1.0e-3 | |

The reference norm is f1bp + f1bn of the q = 0 file. The experimental E(³H) is −8.4818 MeV.

One-nucleon densities compared with all 29 bare reference files per nucleus (60 to 170 MeV, q up to 1.40 fm⁻¹, 128
entries per file, K = 0 and 1). The numbers are |ours − file|. The largest entries are 0.34 (K = 0) and 0.11
(K = 1).

| nucleus | set | f1bp ours − file | f1bn ours − file | K = 0: max over files (median) | K = 1: max over files (median) |
|---|---|---|---|---|---|
| ³He | fit | +5.3e-6 … +1.8e-5 | +1.2e-5 … +1.6e-5 | 1.1e-5 (8.0e-6) | 2.9e-6 (2.5e-6) |
| ³He | pub | −3.1e-5 … +1.7e-5 | −4.6e-6 … +1.5e-5 | 1.8e-5 (8.5e-6) | 1.5e-5 (4.2e-6) |
| ³H | fit | +7.0e-6 … +1.4e-5 | −3.9e-6 … +1.5e-5 | 8.5e-6 (5.6e-6) | 5.1e-6 (2.3e-6) |
| ³H | pub | −9.0e-6 … +1.4e-5 | −4.0e-5 … +1.4e-5 | 2.2e-5 (1.0e-5) | 1.8e-5 (5.6e-6) |

Two-nucleon densities of ³He (set `fit`, all 207 pair channels with j12 ≤ 5):

| | f2b np: ours, reference | f2b pp: ours, reference | max \|ours − file\| | where |
|---|---|---|---|---|
| 0°, q = 0 | 0.666468, 0.666458 | 0.333095, 0.333081 | 1.9e-3 of 16.06 | ¹S0–¹S0 (pp) at p12 < 0.1 fm⁻¹; next: ³S1–¹S0 1.4e-4 of 9.9, ³S1–³S1 5e-5 of 12.5 |
| 60°, q = 0.668 fm⁻¹ | 0.629303, 0.629292 | 0.317724, 0.317710 | 1.8e-3 of 14.84 | the same; ¹S0–¹S0 (np) 2.4e-4 of 7.26, ³S1–³S1 5e-5 of 11.5 |

With the set `fit` the downloaded one-nucleon files are reproduced to 1e-5 (absolute), and with `pub` to 2e-5. The
files print six or seven digits, so the agreement is not complete, and the remaining difference is systematic. We
have not found the reason for two things:

- The norm in the channels with j12 ≤ 5 is 0.999564 here and 0.999534 in the files. The S waves agree to 5e-6, and
  the excess is in the higher partial waves. None of the numerical parameters we varied changes it by more than
  5e-6.
- With the published constants ³He is 1.43 keV and ³H 1.9 keV less bound than the reference. Restricted to total
  isospin 1/2, the same constants give E(³H) = −8.4817872 MeV, within 0.011 keV of the experimental value that c_E
  was fitted to. Different values of F_π and g_A in the three-nucleon force would explain part of this but make
  other numbers worse.

[`VALIDATION.md`](../VALIDATION.md) discusses both points and describes the second implementation of each part that
we wrote to search for errors. It found none.

At single kinematic points `construct/` reproduces the downloaded ³H densities at 60 MeV, 180° to 2.1e-5 (ρ₁) and
6.1e-5 (ρ₂) of the largest value, and those of ³He at 132 MeV, 60° to 2.8e-5 and 1.2e-4.

## ⁴He

J = 0⁺, T = 0, λ_SRG = 1.88 fm⁻¹, ħω = 24 MeV with the three-nucleon SRG evolved at 24 MeV (stock cuts):

| N_max | 8 | 10 | 12 | 14 | 16 | 18 | 20 | experiment |
|---|---|---|---|---|---|---|---|---|
| E (MeV) | −28.0726 | −28.0966 | −28.1033 | −28.1054 | −28.1063 | −28.1067 | −28.1068 | −28.296 |

The energy changes by 0.15 keV from N_max = 18 to 20. With ħω = 32 MeV and the three-nucleon SRG files made for it
the result is −28.2560 MeV at N_max = 20, 0.15 MeV lower. The dependence on ħω comes from the space of the
three-nucleon SRG: with the SRG set of 32 MeV and the large cuts, converted to the working ħω, ⁴He has −28.268 MeV
at ħω = 16, 18, 20 and 24 MeV ([fc-srg/fc-srg.pdf](fc-srg/fc-srg.pdf)).

The ⁴He programs that were removed in December 2026 worked with a four-nucleon wave function; the solution for Φ₃
reproduces their energies to the ten digits printed and their two-nucleon densities to 2e-10
(`directphi/README.md`). Against the downloaded bare files the density files at N_max = 14 differ by 3.7 % of the
largest entry, at the first momentum point of the ³S₁ wave, where the downloaded files jump, and by 1.1e-4 in the
rms (`VALIDATION.md`). Filed: Φ and the two-nucleon densities at 133 MeV, 60° and at 132 MeV, 0° (N_max = 14).

## ⁶Li

J = 1⁺, T = 0, λ_SRG = 1.88 fm⁻¹. Experiment: −31.994 MeV.

### ħω = 16 MeV with FC-SRG 32→16 (the default)

The three-nucleon SRG is evolved at 32 MeV with the large cuts and converted to 16 MeV ([fc-srg/fc-srg.pdf](fc-srg/fc-srg.pdf)). A
is the amplitude A(1,1,++) of the two-nucleon Compton amplitude at 60 MeV and 40° in 1e-4 MeV⁻¹. It comes from the
pair-level density files (U₂ only), and the last row from the files of `density` (back3N):

| N_max | 6 | 8 | 10 | 12 | 14 | 16 | |
|---|---|---|---|---|---|---|---|
| E (MeV) | −29.2318 | −30.3448 | −30.8705 | −31.1174 | −31.2399 | −31.3020 | published −31.32(6) |
| A, pair level | −11.051 | −11.394 | −11.529 | −11.574 | −11.582 | −11.573 | downloaded, N_max 12: −11.544 |
| step of A | | −3.1 % | −1.2 % | −0.40 % | −0.07 % | +0.08 % | |
| A, back3N | | −11.274 | −11.398 | −11.432 | −11.430 | | |

The last energy steps are −0.122 and −0.062 MeV. At 24 MeV with the stock SRG files they are about twice as large
(−0.212 and −0.133 MeV; A, back3N: +0.9 % from N_max 12 to 14). The conversion carries the three-nucleon part on the
source states with N ≤ 20 (`directphi/run_freqconv.sh`); with the source states up to N = 36, where the cut of the
channel allows it, E is 1.4 and 3.7 keV higher at N_max 14 and 16. ⁴He with the same SRG set does not depend on ħω to
1 keV over 16–24 MeV (−28.267 to −28.268 MeV at N_max 16). N_max 16 takes 6 min and 15.7 GB for Φ₃ (16 threads,
`single = 'thc'` of `phi3_solve`).

The cross section of Compton scattering with these densities is compared with experiment in
[compton-6Li.md](compton-6Li.md).

### ħω = 24 MeV with the SRG evolved at 24 MeV (the old set-up, `--omega 24 --srg-direct`)

This was the default until 21 Dec 2026. The three-nucleon SRG runs at 24 MeV itself with the stock cuts:

| N_max | 6 | 8 | 10 | 12 | experiment |
|---|---|---|---|---|---|
| E (MeV) | −27.1563 | −28.2550 | −28.8506 | −29.1988 | −31.994 |

The energy is not converged at N_max = 12, which takes 5 min and 3.7 GB up to the first density file
([timings.md](timings.md)). N_max = 14 gives −29.4103 MeV (`directphi/README.md`) and N_max = 16 −29.54 MeV. The space
of the three-nucleon SRG is too small in this set-up, and the energies are 1.8 to 1.9 MeV too high
([fc-srg/fc-srg.pdf](fc-srg/fc-srg.pdf)).

At N_max = 6 and 8 the energy, Φ₃ and the densities agree to 3e-10 or better with a calculation through the
six-nucleon wave function (`directphi/README.md`). At N_max = 8 that calculation takes 19.5 min and 54 GB. Φ₃ with its
tables took 51 s and 1.7 GB on 6 Dec 2026, and the eigenvalue problem alone now takes 2.6 s and 0.24 GB. For N_max =
10 and 12 we have filed the two-nucleon densities at 60 MeV for ten angles, Φ₃, Φ₂ and the three-nucleon density
between its natural states (1834 and 3293 states).
