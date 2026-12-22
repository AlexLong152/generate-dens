# Timings

Wall times with 16 threads on a computer with 32 cores and 62 GB (³He: 6 Dec 2026, ⁶Li: 20 Dec 2026). For ³He the
column Φ_n gives the time to make Φ_n and the size of its file. The next columns give the time for ρ_n once Φ_n
exists, the total time from nothing, and the size of ρ_n.

## ³He

³He in momentum space (Faddeev, 62 channels with j12 ≤ 5, set `fit`), at 131.857 MeV and 59.98° (q = 0.668 fm⁻¹)
with 110 directions of p⃗₃. Here ρ_n is the density at this one kinematic point.

| n | Φ_n: time, file | Φ_n → ρ_n: time | total | ρ_n |
|---|---|---|---|---|
| 1 | 0.5 s from the wave function; 6.4 GB (one array Φ₁ = Φ₂ at this q) | 2.0 s | 8.0 s | 5.9 kB (downloaded layout: 7 kB) |
| 2 | the same array | 137.5 s | 143.5 s | 4.3 GB (float64); downloaded layout 131 MB (the downloaded file: 138 MB) |
| 3 | 5.5 s (Faddeev solution; Φ₃ is the wave function); 1.8 MB | none: ρ₃ = \|Ψ⟩⟨Ψ\| | 5.5 s | the wave function |

## ⁶Li

Wall time and peak resident memory of the four steps that `generateDens.py` runs, each timed alone on the machine,
with the three-nucleon blocks of `directphi/output/cfp` present. The steps are Φ₃ (`phi3_solve`); Φ₂ and Φ₁ with
the moments of ρ₂(q) and ρ₁(q) (`phi3_dens`); the moments of ρ₃(q) between the natural states of ρ₃ (`phi3_dens`;
the third entry is the size of their file); and the two-nucleon density file for 60 MeV and 40° with the SRG
transformation undone for clusters of three nucleons (`directphi/run_rho2.sh`). The moments do not depend on q, so
a further angle or energy needs only the last step. `Ntotmax` = N_max + 2.

ħω = 16 MeV with FC-SRG 32→16 (the default; [fc-srg/fc-srg.pdf](fc-srg/fc-srg.pdf)):

| N_max (`Ntotmax`) | E (MeV) | Φ₃ | Φ₂, Φ₁, ρ₂(q), ρ₁(q) | ρ₃(q): time, memory, file | density file, one angle | total | peak memory | disk |
|---|---|---|---|---|---|---|---|---|
| 6 (08) | −29.2318 | 0.7 s, 0.08 GB | 0.6 s, 0.09 GB | 2.5 s, 0.06 GB, 0.07 GB | 23 s, 1.2 GB | 27 s | 1.2 GB | 0.13 GB |
| 8 (10) | −30.3448 | 2.6 s, 0.24 GB | 1.8 s, 0.38 GB | 12 s, 0.13 GB, 0.4 GB | 40 s, 1.2 GB | 56 s | 1.2 GB | 0.5 GB |
| 10 (12) | −30.8705 | 9.1 s, 0.89 GB | 4.7 s, 1.4 GB | 63 s, 0.38 GB, 1.4 GB | 63 s, 1.2 GB | 2.3 min | 1.4 GB | 1.7 GB |
| 12 (14) | −31.1174 | 37 s, 3.0 GB | 12 s, 3.7 GB | 5.3 min, 0.90 GB, 3.3 GB | 86 s, 1.4 GB | 7.6 min | 3.7 GB | 3.9 GB |
| 14 (16) | −31.2399 | 2.3 min, 9.4 GB | 32 s, 9.6 GB | 19.5 min, 1.9 GB, 5.6 GB | 109 s, 1.6 GB | 24 min | 9.6 GB | 7.0 GB |
| 16 (18) | −31.3020 | 6.2 min, 15.7 GB | 79 s, 25.4 GB | not run | | | | |

At N_max = 14 the moments of ρ₃(q) and the density file are from a run of the same day beside small jobs of at most
4 threads. N_max = 16 ran with `single = 'thc'` of `phi3_solve`.

ħω = 24 MeV with the SRG evolved at 24 MeV, stock cuts (the old set-up, `--omega 24 --srg-direct`):

| N_max (`Ntotmax`) | E (MeV) | Φ₃ | Φ₂, Φ₁, ρ₂(q), ρ₁(q) | ρ₃(q): time, memory, file | density file, one angle | total | peak memory | disk |
|---|---|---|---|---|---|---|---|---|
| 6 (08) | −27.1563 | 0.9 s, 0.08 GB | 0.6 s, 0.09 GB | 2.6 s, 0.06 GB, 0.07 GB | 11 s, 0.57 GB | 15 s | 0.6 GB | 0.11 GB |
| 8 (10) | −28.2550 | 2.6 s, 0.24 GB | 1.8 s, 0.38 GB | 12 s, 0.13 GB, 0.4 GB | 13 s, 0.63 GB | 29 s | 0.6 GB | 0.5 GB |
| 10 (12) | −28.8506 | 11 s, 0.89 GB | 5.0 s, 1.4 GB | 55 s, 0.35 GB, 1.2 GB | 16 s, 0.74 GB | 1.4 min | 1.4 GB | 1.4 GB |
| 12 (14) | −29.1988 | 39 s, 3.0 GB | 12 s, 3.7 GB | 3.9 min, 0.80 GB, 2.5 GB | 19 s, 0.86 GB | 5.1 min | 3.7 GB | 2.9 GB |

Φ₃, Φ₂ and Φ₁ cost the same at the two energies. At 16 MeV more natural states pass the cut (1969 against 1716 at
N_max = 12), and the density file takes longer because the states are written in the basis of the bare energy
(32 MeV, N ≤ 44).

The total is the time from nothing to the first density file, without the SRG evolution. The moments of ρ₃(q) are
those between the natural states of ρ₃ with a weight above 1e-8 and with multipoles up to 8; the density file
changes by about 1e-5 against all states and multipoles (`--all-natural`: 104 s and 2.6 GB of disk at N_max = 10,
19 min and 11 GB at N_max = 12, both at 24 MeV). `--rho3` writes the moments for all states of the basis: 0.7, 5,
29, 131 GB at N_max = 6, 8, 10, 12. Φ₃, Φ₂, Φ₁ and the moments are made once for an N_max, so a further angle or
energy needs only the density file.

## ⁴He

ħω = 24 MeV with the three-nucleon SRG evolved at 24 MeV, 16 threads, measured on 20 Dec 2026. The lowest
configuration of ⁴He has no oscillator quanta, so `Ntotmax` = N_max.

| N_max (`Ntotmax`) | Φ₃ | Φ₂, Φ₁, moments of ρ₁(q), ρ₂(q) | moments of ρ₃(q) | density file, one angle | disk space during the run | total time without the SRG evolution |
|---|---|---|---|---|---|---|
| 10 (10) | 0.3 s, 0.1 GB | 1 s | 1 s | 11 s, 1.8 GB | 0.02 GB | 13 s |
| 12 (12) | 1 s, 0.1 GB | 1 s | 1 s | 14 s, 1.8 GB | 0.03 GB | 17 s |
| 14 (14) | 3 s, 0.2 GB | 3 s | 3 s | 10 s, 1.8 GB | 0.07 GB | 19 s |

Φ₃ of ⁴He alone is cheap up to N_max = 20 (17 s and 2.4 GB; Φ₂ and Φ₁ 47 s). Before 20 Dec 2026 the disk space for
the moments of ρ₃(q) limited a density file (11 GB at N_max = 14); between the natural states they take 0.07 GB
there.

## SRG evolution

The SRG evolution is made once for a potential and used for every N_max; the files are kept in `hobasis/output/`
and `directphi/output/`. The NN potential is evolved once for both nuclei. The source set at 32 MeV is made once,
and each further working ħω needs only a conversion.

| step | time | peak memory | files |
|---|---|---|---|
| NN potential, SRG to 1.88 fm⁻¹ | 12 min (10 threads) | | |
| three-nucleon SRG at 24 MeV, stock cuts (⁴He; ⁶Li with `--omega 24 --srg-direct`) | 19 min (10 threads) | | |
| three-nucleon SRG at 32 MeV, large cuts, stored for the whole space (source set of FC-SRG) | 55 min | 8.9 GB | 6.1 GB |
| conversion of that set to 16 MeV, FC-SRG 32→16 (`directphi/run_freqconv.sh`); without the comparison of the states over all rows added later | 21 s | 2.3 GB (now 3.0 GB) | 0.9 GB |

## What changed since 6 Dec 2026

Against 6 Dec 2026, for ⁶Li at ħω = 24 MeV with the SRG evolved at 24 MeV (`--omega 24 --srg-direct`) and
N_max = 10 (976 337 amplitudes in Φ₃):

| step | 6 Dec 2026 | 20 Dec 2026 |
|---|---|---|
| Φ₃ | 160 s, 5.5 GB | 11 s, 0.89 GB |
| Φ₂, Φ₁, ρ₂(q), ρ₁(q) | 26 s, 4.6 GB | 5 s, 1.4 GB |
| ρ₃(q) between the natural states | 140 s, 2.9 GB; 29.3 GB on disk for the moments in the oscillator basis | 55 s, 0.35 GB; 1.2 GB on disk |
| density file, one angle | 67 s | 16 s |
| total to the first density file | 6.6 min | 1.4 min |
| Φ₃ at N_max = 12 | 26 min, 26 GB | 39 s, 3.0 GB |

What changed is in `directphi/README.md`, sections of 19 and 20 Dec 2026. The density file of ⁶Li has 9 to 10 MB. For
³He it is the ρ₂ row above, 138 s per point.

Only Φ₃ has to be kept. Its file (8 MB at N_max = 10) is enough to make Φ₂, Φ₁ and all densities again with
`directphi/phi3_dens`, so the moments of ρ₃(q) (1.2 GB between the natural states) need not be stored. For ⁶Li
nothing up to the moments depends on the photon energy or the angle. The kinematics enters in the last step, which
evaluates the moments at q and projects them onto the momentum mesh of the density file. In momentum space (³He,
³H), Φ is the wave function at shifted momenta, so Φ, ρ₁ and ρ₂ are calculated again for each kinematic point
(140 s) and only the wave function (5.5 s) is reused.

The density files store RHO as the downloaded files do, as float32 with the ZFP filter at a fixed accuracy of 1e-8.
Before 6 Dec 2026 we wrote float64 with gzip. The ⁶Li file became 10 MB instead of 41 MB (the downloaded one has
9.6 MB), and the stored values changed by at most 2.3e-7 of 5.4. `hobasis/tools/write_2N_h5.py` and
`construct/write_densfiles.py` still write the old form with the argument `exact`. Files that were filed before
keep their form, because their hashes are part of the names of the results computed from them.
