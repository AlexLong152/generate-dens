# ⁶Li three-nucleon Compton amplitudes, 60 MeV: q = k − k′ (partial set)

The same calculation as `../threebody-results/`, with the density taken at q = k − k′ (`qsign = +1`): the momentum
given to the nucleus is the same in the operator and in the density. `../threebody-results/` takes the density at −q
(`qsign = −1`), the orientation of the downloaded ⁶Li NCSM densities and of the stored one- and two-body amplitudes.

**Partial:** the angles 1, 40, 55, 75, 90, 110, 125° are finished. The runs were stopped on 4 Dec 2026 during 145°;
145, 159 and 180° are missing.

- **Binary:** `Compton.3n/threebodyvia3Ndensity.Compton.kc`. Density: N_max 8, ħω 24, `nat` (SRG transformation
  undone), `threebody-6Li.060MeV-<θ>deg.Nmax08omegaH24-nat.rho3.bin` with `threebody-6Li.Nmax08omegaH24-nat.states.bin`.
  The `.nml` files name these under the former folder `DensityScattering/generate-densities/`, now `generate-dens/`.
- **Diagrams 1–6** of `kernel-creation/out/n3_o5_photon_photon` (Kroll–Ruderman at both ends, ππNN in the middle),
  order ν = 5: a size estimate, not order-consistent with the two-body Odelta4.
- **Grid:** default (40 + 8 radial points to 12 / 24 fm, 32 angles, lrot 6). Constants as in `constants.def`
  (m_π = 139.5675, f_π = 92.42 MeV, g_A = 1.267).
- **Format and normalisation:** `outputroutineCompton`, as the two-body output; binom(6,3)·⟨Σ diagrams 1–6⟩, MeV⁻¹.
- Per angle: `.nml` (input), `.out` (log), `.dat` (amplitudes). Between 2590 and 4190 s per angle (the machine was shared).

## Difference from the qsign = −1 set

Root mean square of the difference over the 36 amplitudes, divided by that of the amplitudes:

| θ (deg) | difference | difference / sin²(θ/2) |
|---|---|---|
| 1 | 0.004 % | 0.537 |
| 40 | 0.506 % | 0.043 |
| 55 | 0.892 % | 0.042 |
| 75 | 1.524 % | 0.041 |
| 90 | 2.054 % | 0.041 |
| 110 | 2.785 % | 0.042 |
| 125 | 3.313 % | 0.042 |

The two sets agree at q → 0, and from 40° on the difference grows as q². The two are different calculations, not
one quantity computed twice: reversing q in the density changes the sign of the odd multipoles of exp(i q·(R₃ − R)),
and the operator is the same in both.

## Checks (N_max 8 `evo`, 125°)

- The two-body ν = 3 kernel as the pair (1,2) inside the triple against the generated two-body kernel on the
  two-nucleon density (`Compton.generated.2n` with `singlet_sign = −1`, not `Compton.2n` itself; the two
  are equal at Odelta2: 4e-16 through the density, 8e-16 pointwise in all blocks): 0.9 % on
  `…Ntotmax10omegaH24-inductive.h5` with `qsign = +1` (0.68 % with a finer two-body grid), 2.0 % on `…-inductive-qrev.h5`;
  with `qsign = −1, pairflip` (the pair density at −q) 0.9 % on `…-inductive-qrev.h5`. Coarse three-nucleon grid
  (20 + 4, 12); the medium-grid repeat was not run. Inputs and outputs:
  `DensityScattering/Compton.3n/checks/check2/`.
- Σ diagrams 1–6 against 6 × diagram 1: 5.0e-3 (coarse grid), 1.5e-3 (medium grid, 30 + 6, 20).
