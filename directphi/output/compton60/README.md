# ⁶Li at 60 MeV: two-nucleon densities of the Φ₃ route and their two-body Compton amplitudes

Work directory. The densities and results are filed (`../../README.md`, "Filed files and the Compton cross
section"); plots and tables read the filed copies.

| folder or file | content |
|---|---|
| `twobody-6Li.060MeV-TTTdeg.…setNtotmax{10,12,14}omegaH24-phi3-qrev-back3N.h5` | two-nucleon densities written by `../../run_rho2.sh` (N_max 8: 125° only, the test against the inductive route; N_max 10 and 12: ten angles) |
| `work-<NTOT>-<TTT>/` | logs and timings of the chain for one angle (`times.log`) |
| `twobody-N12/`, `twobody-N14/` | runs of `run_compton2n.sh` (removed on 7 Dec 2026, in the history of the repository) on the filed densities of N_max 10 and 12: `rO2-TTT/in.dat`, `log.txt`, and the output of the code next to the run folders |

Runs of 5 Dec 2026, kernel revision `2026-12b` of `Compton.2n` (DensityScattering), Odelta2, j12max = 2, 14 + 2
radial points (1.1 / 5.0 / 15.0 fm⁻¹), 50 Lebedev–Laikov directions, one thread per angle:
N_max 10 309–528 s, N_max 12 263–372 s per angle.
