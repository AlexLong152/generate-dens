# Two-body Compton reference: ⁶Li, 60 MeV, 125°

Output of `Compton.twobody/twobodyvia2Ndensity.Compton` (DensityScattering) on the density
`../twobody-6Li.060MeV-125deg.dens-chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax10omegaH24-inductive-qrev-back3N.h5`
(N_max 8, ħω 24, SRG transformation undone with three-nucleon terms, q orientation of the ⁶Li NCSM files).

Settings, as in the stored v2.0 results: j12max = 2, grid 14 + 2 (1.1 / 5.0 / 15.0 fm⁻¹), Lebedev–Laikov 50.

| file | content |
|---|---|
| `in-t8-O2.dat`, `t8-O2.dat`, `log-t8-O2.txt` | Odelta2: input, amplitudes, stdout |
| `in-t8-O4.dat`, `t8-O4.dat`, `log-t8-O4.txt` | Odelta4 |

Against the stored results (density lambda450-lambdaSRG1.880setNtotmax14omegaH18), max |dev| / max amplitude:
0.041 (Odelta2), 0.029 (Odelta4). The original density run through the same code reproduces the stored Odelta2
result to 2.3e-6. The run folder needs parallel.dat, book-para.dat, rmeshpoints.dat and amplitudes.dat from
`Compton.twobody/`; the output file name in line 3 of the input is relative to the run folder.
