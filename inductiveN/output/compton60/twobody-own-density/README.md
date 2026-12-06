# ⁶Li two-body Compton amplitudes at 60 MeV from the generated two-nucleon densities

Work directory of the runs; the results are filed in
`COMPTON-RESULTS-FROM-DENSITIES/results-6Li/2bod/60MeV/generated-back3N/` with names ending
`.kernel=2026-12.dat` (kernel revision, `Compton.twobody/KERNEL.md`).

- **Densities:** `densities-6Li/2Ndensities/60MeV/generated-back3N/twobody-6Li.060MeV-TTTdeg.dens-generated-
  back3N-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax10omegaH24.denshash=<sha256>.v2.0.h5` (N_max 8, ħω 24,
  SRG transformation undone with three-nucleon clusters; `../../../run_rho2_back3N.sh`), ten angles.
- **Code:** `twobodyvia2Ndensity.Compton.fixed-copy` = `Compton.twobody/twobodyvia2Ndensity.Compton` with the nine
  corrections of Dec 2026 (`Compton-fixes/Compton-fixes.pdf`), i.e. kernel revision `2026-12`. The
  copy was built on 4 Dec 2026, 09:30, before the executable printed its revision, so the label is given at filing
  (`file_generated.py result --kernel 2026-12`); the kernel sources have not changed since.
  Check: the build of commit `5144670`, which prints `Kernel revision: 2026-12`, gives the Odelta2 output at 125°
  byte for byte (615 s, one thread).
- **Settings:** those of the stored results: `Odelta2` and `Odelta4`, `j12max=2`, 14 + 2 radial points, 50
  Lebedev–Laikov directions (`rO2-TTT/in.dat`, `rO4-TTT/in.dat`).
- **Run:** `./run_all.sh` (20 jobs, one thread each); output of the code in `twobody-6Li.…Odelta{2,4}-j12max=2-.denshash=….dat`,
  log in `rO*/log.txt`.
- **Plots** (read the filed results):
  - `tools/Compton/DiffCC-60-density-effect.py [4|2]` → `tools/Compton/figures/6Li-60MeV-density-effect-Odelta{4,2}.pdf`:
    1N (downloaded) + 2N (downloaded) + 3N (generated) against 1N (downloaded) + 2N (generated) + 3N (generated).
  - `tools/Compton/DiffCC-60-generated-vs-downloaded.py` → `tools/Compton/figures/6Li-60MeV-generated-vs-downloaded.pdf`:
    two panels with Odelta2, Odelta4 and Odelta4 + three body.

## Result (4 Dec 2026)

Final cross section (one body Odelta3 downloaded, two body Odelta4 of kernel revision `2026-12`, three body on the
generated 3N density, nb/sr) with the downloaded (N_tot^max 14, ħω 18) and the generated (N_max 8, ħω 24) two-nucleon
densities; last column for two body Odelta2:

| θ (deg) | 2N downloaded | 2N generated | deviation (%) | deviation at Odelta2 (%) |
|---|---|---|---|---|
| 1 | 332.584 | 335.781 | +0.96 | +1.21 |
| 40 | 255.178 | 257.997 | +1.10 | +1.49 |
| 55 | 208.674 | 211.201 | +1.21 | +1.71 |
| 75 | 161.894 | 164.162 | +1.40 | +2.04 |
| 90 | 146.987 | 149.393 | +1.64 | +2.29 |
| 110 | 154.528 | 157.788 | +2.11 | +2.64 |
| 125 | 174.456 | 178.813 | +2.50 | +2.89 |
| 145 | 206.525 | 212.557 | +2.92 | +3.19 |
| 159 | 224.823 | 231.824 | +3.11 | +3.33 |
| 180 | 236.326 | 243.948 | +3.22 | +3.42 |

- The two densities differ in model space (and ħω), so the deviation is not a test of the construction alone. Scale:
  the stored results from downloaded densities at N_tot^max 10, ħω 18 differ from those at N_tot^max 14, ħω 18 by
  +0.33 % (40°) and +3.85 % (159°) (one + two body, Odelta2; one body of the same set). No downloaded set has ħω 24.
- Run times: Odelta2 900–1110 s, Odelta4 2280–2510 s per angle, one thread, machine shared.
