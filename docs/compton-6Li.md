# ⁶Li Compton scattering against experiment

Elastic Compton scattering on ⁶Li was measured at HIγS at 60 MeV [1] and 86 MeV [2]. We calculated the cross
section with the two-nucleon densities of this repository on 21 Dec 2026. The calculation does not agree with
either data set, and the disagreement has opposite signs at the two energies. The densities are not the reason.

![⁶Li Compton scattering against experiment](figures/6Li-compton-vs-experiment.png)

## The calculation

- Reaction code: DensityScattering, one-nucleon kernel at O(e²δ³) and two-nucleon kernel `Compton.2n` at O(e²δ⁴)
  (revision `2026-12b`, j12 ≤ 2), nucleon polarisabilities at its default values, centre-of-mass frame (within 2 %
  of the laboratory frame for ⁶Li). No three-nucleon kernel: with the amplitudes we have for N_max = 8 it changes
  the cross section by less than 0.1 %.
- Two-nucleon density: `generateDens.py density 6Li` at N_max = 14 (`Ntotmax16`), ħω = 16 MeV with FC-SRG 32→16
  ([fc-srg/fc-srg.pdf](fc-srg/fc-srg.pdf)), SRG transformation undone at the three-nucleon level.
- One-nucleon density: the downloaded files (N_totmax 14, ħω = 18 MeV). `generateDens.py` does not yet write the
  one-nucleon density of ⁶Li in the downloaded layout.

The numbers are in [`figures/6Li-compton.csv`](figures/6Li-compton.csv); `python3 docs/figures/plot_6Li_compton.py`
draws the figure and prints the table and the fits below.

| θ (deg) | 60 MeV: experiment | theory | exp / theory | 86 MeV: experiment | theory | exp / theory |
|---|---|---|---|---|---|---|
| 40 | 196 ± 12 | 251.2 | 0.78 | 203 ± 21 | 168.7 | 1.20 |
| 55 | 176 ± 10 | 205.2 | 0.86 | 147 ± 13 | 134.2 | 1.10 |
| 75 | 125 ± 8 | 158.8 | 0.79 | 140 ± 14 | 100.9 | 1.39 |
| 90 | 135 ± 8 | 144.0 | 0.94 | 160 ± 15 | 90.1 | 1.78 |
| 110 | 138 ± 9 | 151.3 | 0.91 | 146 ± 21 | 92.3 | 1.58 |
| 125 | 177 ± 11 | 170.9 | 1.04 | | 101.4 | |
| 145 | 178 ± 11 | 202.4 | 0.88 | 167 ± 20 | 115.7 | 1.44 |
| 159 | 193 ± 10 | 220.4 | 0.88 | 172 ± 15 | 123.6 | 1.39 |
| χ² | | 64.7 for 8 points | | | 56.3 for 7 points | |

Cross sections in nb/sr; the experimental uncertainties are statistical and systematic added in quadrature.

## What it is not

Each of these was varied; none comes near the size of the disagreement, and none changes sign between 60 and 86 MeV.

| changed | effect on the cross section |
|---|---|
| model space of the two-nucleon density, N_max 12 → 14 | at most 0.34 % at 60 MeV; 0.11 % (40°) and 0.78 % (159°) at 86 MeV (kernel at O(e²δ²)) |
| our two-nucleon density against the downloaded one | −1.4 to −2.2 % at 60 MeV; with the kernel at O(e²δ²) −1.2 to −1.7 % at 60 MeV and −1.8 to −2.6 % at 86 MeV |
| SRG undone at the pair level instead of the three-nucleon level | +0.9 % (60 MeV, 40°) |
| two-nucleon kernel O(e²δ²) → O(e²δ⁴) | +0.9 to +6.3 % at 60 MeV, −0.2 to +4.5 % at 86 MeV |
| α_E1 of both nucleons by ±2 × 10⁻⁴ fm³ | ∓3.3 to 3.8 % at 60 MeV, ∓6.7 to 9.2 % at 86 MeV |
| β_M1 of both nucleons by ±2 × 10⁻⁴ fm³ | ∓3.6 % (40°) to ±3.3 % (159°) at 60 MeV, ∓8.6 % to ±6.8 % at 86 MeV |
| three-nucleon kernel | below 0.1 % |

By proportion, α_E1 alone would have to rise by about 7 units to remove the 13 % at 60 MeV (12 units for the point at
40°), and fall by 7 to 10 units to remove the 33 % at 86 MeV (about 20 for the point at 90°). Its value is about 11.

## 86 MeV: the data are probably not purely elastic

- At a fixed angle the measured cross section does not fall with energy: σ(86 MeV)/σ(60 MeV) is 0.84 to 1.19 over
  the seven common angles. The calculation gives 0.56 to 0.67. An elastic cross section has to fall, because the
  momentum transfer grows by 43 % and the form factor of ⁶Li drops.
- A constant added to the calculation at all angles describes the 86 MeV data better (42 ± 6 nb/sr, χ² = 9.2) than
  a common factor (1.33 ± 0.05, χ² = 15.9). A contribution that does not carry the elastic form factor looks like
  this.
- ⁶Li breaks up into α + d at 1.47 MeV and has its first excited state at 2.19 MeV. The beam had an energy spread
  of about 6 % at 86 MeV [2], so neither is separated from the elastic peak. Ref. [2] puts the inelastic part at
  1 to 25 % of the elastic yield, consistent with zero, and neglects it; Ref. [1] bounds it at 6 % of the yield at
  60 MeV.
- The same kernels describe ⁴He, which has no excited state below 20 MeV, within 10 % from 50 to 120 MeV [3].

This does not settle it. 42 nb/sr is 26 to 43 % of the elastic yield, above the range of Ref. [2]. A rough estimate
of the inelastic strength of the one-nucleon current, Z (1 − F²) σ_p with F² = 0.43 and σ_p ≈ 11 nb/sr, gives about
19 nb/sr at 90°, summed over all final states. The two-nucleon currents, which raise the elastic cross section by a
factor 3.2 to 3.4 at this energy, would have to dominate the inelastic channel as well, or the background under the
peak is underestimated.

## 60 MeV: a difference in normalisation

The data lie 13 % below the calculation: a common factor of 0.870 ± 0.018 brings χ² from 64.7 to 15.3. The largest
deviation is at 40°, where the momentum transfer is 41 MeV and the squared form factor is about 0.9, so the
structure of ⁶Li hardly enters there. What remains:

- The calculation leaves out the propagation of the whole nucleus between the absorption and the emission of the
  photon. At ω → 0 this is what restores the Thomson limit, and without it the one-nucleon amplitude is too large by a
  factor A/Z = 2. The power counting suppresses it above about 50 MeV [3]; how much is left at 60 MeV in ⁶Li is not known.
- The two-nucleon currents are large: they raise the cross section by a factor 2.4 to 2.6 at 60 MeV. An error of 10 % in
  their amplitude is 7 % in the cross section.
- The normalisation of the experiment. Ref. [1] quotes 2.0 % for the number of photons and 2.4 % for the solid angle
  (Ref. [2] at 86 MeV: 3.0 % and 3.7 %).

An inelastic contribution at 60 MeV would lower the elastic data and make the difference larger.

## What would decide it

- The inelastic cross section to the 3⁺ state at 2.19 MeV, from a transition density between the two states. The
  solver finds the lowest state of a channel only.
- The forward cross section from the measured photoabsorption cross section of ⁶Li through the dispersion relation,
  against the calculated 328 nb/sr (60 MeV) and 229 nb/sr (86 MeV) at 1°. This tests the missing propagation.
- New data with better energy resolution.

## References

1. L. S. Myers et al., *Compton scattering from ⁶Li at 60 MeV*, Phys. Rev. C 86, 044614 (2012).
2. L. S. Myers et al., *Compton scattering from ⁶Li at 86 MeV*, Phys. Rev. C 90, 027603 (2014),
   [arXiv:1405.5049](https://arxiv.org/abs/1405.5049).
3. H. W. Grießhammer, J. Liao, J. A. McGovern, A. Nogga, D. R. Phillips, *Compton scattering on ⁴He with nuclear
   one- and two-body densities*, [arXiv:2401.16995](https://arxiv.org/abs/2401.16995).
