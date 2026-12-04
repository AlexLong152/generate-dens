# ⁶Li two-body Compton, 60 MeV, Odelta4, fixed kernel

These are the downloaded ⁶Li two-body densities, recomputed with the fixed `Compton.twobody` (Dec 2026).

- **Densities:** `densities-6Li/2Ndensities/60MeV/`, with chiral SMS N4LO+, 3NF N2LO, Λ = 450, λ_SRG = 1.880, Ntotmax 14, ħω 18.
- **Angles:** 1, 40, 55, 75, 90, 110, 125, 145, 159 and 180°.

The output files here carry the names of the stored files in `results-6Li/2bod/60MeV/`. Filed copies, in the layout of the stored files (output, log, production date, run time, input): `COMPTON-RESULTS-FROM-DENSITIES/results-6Li/2bod/60MeV/kernel-2026-12/`, with names ending `.kernel=2026-12.dat` (kernel revision `2026-12`, `Compton.twobody/KERNEL.md`); the stored files in `2bod/60MeV/` are of the original kernel and untouched.

## The fixes

The fixes are in `Compton.twobody`. Each changed line is marked `Fix Dec 2026`. All of the fixes touch only the e²δ⁴ part, so Odelta2 is unchanged.

- The pair c.m. momentum is now −(k+k′)/A, with A = nint(Mnucl/Mnucleon). The old value, −k/6 − k′/2, was specific to ³He.
- The `hi2` magnetic term has the opposite sign for the outgoing x′ polarisation, in `spintrick.f` and `spintrickasy.f`.
- The `jm` yy element uses `q12y` in place of `qy`.
- `singlesigmaasy` in `spinstructures.f` is now Hermitian, in the convention of `doublesigmaasy`.
- Five more fixes (5–9) are in the isospin-changing branch (t12 ≠ t12′, operator (τ1×τ2)_z), in `spintrick.f` and `spintrickasy.f`. They were found with two symmetry tests: rotation about the beam at θ = 0 and π (x and y polarisations equivalent there), and time reversal. Before them this branch violated both tests at order 1; with them it obeys both to 1e-15. The t12 = t12′ elements are unchanged bit for bit.
  - 5: `CalcCompton2Bd2jmni` had a stray factor `k*qz` in its two incoming-x updates (the x elements were ~1000× the y ones).
  - 6: `CalcCompton2Bhini(asy)` used σ·q for outgoing y where outgoing x′ uses σ·(q−(1+κs)k).
  - 7: `CalcCompton2Bdnoni(asy)` had `Comp2Bxy=Comp2Bxx+…` and `Comp2Byy=Comp2Byx+…`, which overwrote the accumulated xy and yy elements.
  - 8: `CalcCompton2Bdnoniasy` called `doublesigma` where it needs `doublesigmaasy`.
  - 9: `CalcCompton2Bhini(asy)` had the wrong sign on the 1↔2 exchange term.
  - On ⁶Li this branch is multiplied by density blocks of relative size below 2e-8 (the ten downloaded files; an
    earlier "3–5e-5" here was wrong, corrected after the review of 4 Dec 2026). It matters for ³He and ³H.
  - Check: `Compton-fixes/scripts/isospin-branch/check_isospin_branch.py`. The results from before fixes 5–9 are kept in `prev-before-kqz-fix/`.

The derivation is in `Compton-fixes/Compton-fixes.tex`.

## Settings

The settings are the same as for the stored files:

- j12max = 2
- grid 14+2 with P12 = 1.1/5/15
- Lebedev 50

The runs used a frozen copy of the fixed executable, `twobodyvia2Ndensity.Compton.fixed-copy`. Each `runNNN/` holds the input and log of one angle; `run_all.sh` reruns them all.

## Check

The fixed binary reproduces the scratch build checked independently (its patched variant) to 7e-17. That comparison was made on the back3N N_max 8 density at 125°, at Odelta4.

## Change against the stored Odelta4 files

Numbers of the final executable (corrections 1–9, run of 4 Dec 2026). Corrections 5–9 alone change the amplitudes by
1e-6 (1°) to 1e-4 (110°) of the largest amplitude and the cross section by at most 0.002 nb/sr.

**Two-body amplitudes:** max |fixed − stored| / max |stored| over the 36 amplitudes.

| θ (deg) | 1 | 40 | 55 | 75 | 90 | 110 | 125 | 145 | 159 | 180 |
|---|---|---|---|---|---|---|---|---|---|---|
| change | 0.0035 | 0.0051 | 0.0066 | 0.0099 | 0.0135 | 0.0113 | 0.0101 | 0.0092 | 0.0088 | 0.0086 |

**Cross section:** one-body Odelta3 with the default polarisabilities (the varyA term enters with zero shifts and adds nothing), plus two-body Odelta4.

| θ (deg) | stored (nb/sr) | fixed (nb/sr) | fixed / stored |
|---|---|---|---|
| 1 | 332.57 | 332.67 | 1.0003 |
| 40 | 255.58 | 255.29 | 0.9989 |
| 55 | 209.18 | 208.81 | 0.9982 |
| 75 | 162.27 | 162.04 | 0.9986 |
| 90 | 147.10 | 147.14 | 1.0003 |
| 110 | 154.26 | 154.68 | 1.0027 |
| 125 | 173.99 | 174.60 | 1.0035 |
| 145 | 205.96 | 206.66 | 1.0034 |
| 159 | 224.26 | 224.95 | 1.0031 |
| 180 | 235.80 | 236.45 | 1.0028 |
