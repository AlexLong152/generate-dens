# ⁶Li three-nucleon Compton amplitudes, 60 MeV

These are the three-nucleon (3N) Compton amplitudes for ⁶Li at 60 MeV, computed with the three-nucleon Compton code of DensityScattering.

- **Binary:** `Compton.threebody/threebodyvia3Ndensity.Compton.kc2` (see `run.sh`).
- **Density:** the N_max 8, ħω 24 ⁶Li three-nucleon density of `generate-dens/inductiveN`, with the SRG transformation undone (`nat`).
- **Diagrams 1–6 (topology 1):** a Kroll–Ruderman vertex at both ends with the ππNN vertex in the middle. These diagrams are order ν = 5, so they serve as a size estimate; they are not order-consistent with the two-body Odelta4.
- **Normalisation:** binom(6,3)·⟨Σ diagrams⟩. The `.dat` format and normalisation are the same as the two-body output (`outputroutineCompton`).
- **q orientation:** every file uses `qsign = -1` (`-qrev-` in the name). The downloaded ⁶Li NCSM densities appear to use q opposite to the convention of the 3N code, so these runs evaluate the density at −q and leave the kernel unchanged. The evidence for the orientation is one two-body file at one angle (`li6/README.md`); the downloaded one-body densities were not tested. The two orientations differ by 0.004 % (1°) to 3.3 % (125°) of the 3N amplitude (rms over the 36 amplitudes; `../threebody-results-qkmkp/README.md`), which is irrelevant at the size below.
- **Density mismatch:** the 3N density is N_max 8, ħω 24, `nat`, while the 1N and 2N amplitudes come from N_tot 14, ħω 18. Going from N_max 6 to 8 moves the 3N amplitude by 10 %, and so does `nat` against `evo`.

## Files and checks

- **Copied here:** from the run folder on Dec 4 2026.
- **Per angle:** a `.nml` (input), `.out` (log) and `.dat` (amplitudes) file. Each angle took about 2600 s.
- **Checks:** check 2 (pairflip) agrees to 0.9 %, and the permutation test to 1.5e-3 on the medium grid.

## Effect on the cross section

Computed with `tools/Compton/DiffCC-60-threebody.py`. The one-body amplitudes are Odelta3 with the code's default polarisabilities; the `varyA` term enters with zero shifts and adds nothing. The two-body amplitudes are Odelta4 from the corrected kernel (`../twobody-Odelta4-fixed`), all nine corrections). The script reads the filed copies: `COMPTON-RESULTS-FROM-DENSITIES/results-6Li/3bod/60MeV/generated-nat/threebody-6Li.060MeV-TTTdeg.dens-generated-nat-…setNtotmax10omegaH24.diagrams1-6-qrev-.denshash=<sha256 of the density>.dat` (this output, `.out` and `.nml` in one file) and `2bod/60MeV/kernel-2026-12/` (names ending `.kernel=2026-12.dat`). The densities are filed in `densities-6Li/3Ndensities/60MeV/generated-nat/`.

**Why so small, and why this is not a size estimate of 3N physics.** The sum of diagrams 1–6 is a pure rank-1 (spin-vector) amplitude, of the form (ε×ε′)·(σa×σb), with no ε·ε′ part. The Weinberg–Tomozawa ππNN vertex is antisymmetric in the two pions, which removes the ε·ε′ part. In the files, M′=M=+1 is (V0, V2, −V2, −V0), M′=M=−1 is its negative, and M′=M=0 vanishes.

- It therefore does not interfere with the dominant spin-independent amplitude. Its square alone is 4–7e-4 nb/sr.
- The change in the table is interference with the spin-dependent part of 1N+2N, mostly the Odelta4 pole amplitude. With the stored two-body Odelta2 amplitudes in place of Odelta4, the change is +0.011 % (1°), +0.010 % (40°), −0.005 % (90°), −0.018 % (125°) and −0.019 % (180°).
- max|3N|/max|2N| is 3–4e-3. A hand-derived oscillator shell-model estimate reproduces the production amplitude to 2 % (Fable review). That excludes a missing overall factor; triples inside the α core contribute zero.
- Diagrams 1–6 are 6 of 24 ν = 5 diagrams. Nothing here bounds the remaining diagrams, which may have a coherent ε·ε′ part.

| θ (deg) | 1+2 body (nb/sr) | +3 body (nb/sr) | change |
|---|---|---|---|
| 1 | 332.673 | 332.584 | −0.027 % |
| 40 | 255.294 | 255.178 | −0.045 % |
| 55 | 208.806 | 208.674 | −0.063 % |
| 75 | 162.042 | 161.894 | −0.092 % |
| 90 | 147.141 | 146.987 | −0.105 % |
| 110 | 154.681 | 154.528 | −0.099 % |
| 125 | 174.604 | 174.456 | −0.085 % |
| 145 | 206.663 | 206.525 | −0.067 % |
| 159 | 224.954 | 224.823 | −0.059 % |
| 180 | 236.454 | 236.326 | −0.054 % |

The plot is in `tools/Compton/figures/6Li-60MeV-threebody-Nmax8.pdf` (also `.png`).
