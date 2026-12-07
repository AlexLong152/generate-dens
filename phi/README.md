# Amplitudes Φ of ³He and ³H (SMS N⁴LO⁺ 450 MeV + N²LO 3NF + Coulomb)

**In this folder since 7 Dec 2026:** `phi_io.py`. `python phi_io.py pack WFFILE OUT.h5 NUCLEUS SET` writes the Φ_3
file described below from a wave function of `../faddeev`; `../generateDens.py phi` calls it and keeps the result
inside the stored Φ of the nucleus. `phi_io.read_phi3` and `phi_io.read_phi2` read the two formats. The script
`make_phi.sh`, which also wrote the Φ_2 files through the program `he3dens`, was removed with that program; both
are in the history of the repository (`git log --diff-filter=D --name-only -- phi dens`). The sections below are
the record of the files and of their checks.

Written by `./make_phi.sh` from the wave functions `../run/output/sms450_<nuc>_<set>_full.wf`
(`<nuc>` = `3He`, `3H`; all 62 channels with j12 ≤ 5, T = 1/2 and 3/2). Two sets:

| set | c_E | E(³He) | E(³H) | use |
|---|---|---|---|---|
| `pub` | −0.38595 (as published) | −7.738245 MeV | −8.481229 MeV | the Hamiltonian as specified |
| `fit` | −0.384809 | −7.739674 MeV | −8.482730 MeV | c_E changed by 0.3 % so that E(³He) equals the value of the density index (−7.7396739 MeV); reproduces the downloaded one-nucleon files uniformly in q |

Conventions (`../SPEC.md`): pair (1,2), spectator 3; p12 = (k_1 − k_2)/2, p_3 = (2k_3 − k_1 − k_2)/3; momenta in
fm⁻¹; Condon–Shortley phases, no factor i^l; M_T = +1/2 for ³He, −1/2 for ³H; the state is normalised to 1 with
all partial waves, the channels kept carry 0.999564 (³He) and 0.999615 (³H).

## Φ_3: `Phi3_sms450_<nuc>_<set>.h5` (1.8 MB)

HDF5. `psi[α, i, k]` = ψ_α(p12_i, p3_k) = ⟨p12 p3 α|Ψ⟩ with α = [(l12 s12) j12, (l3 ½) j3] J = ½, (t12 ½) T; real.
Datasets `p12, w12` (56 points), `p3, w3` (64 points), channel tables `l12, s12, j12, t12, l3, twoj3, twoT` (62).
Attributes: `nucleus, set, twoMT, E_MeV, T_MeV, VNN_MeV, V3N_MeV, norm`
(norm = Σ_α ∫p12² dp12 ∫p3² dp3 ψ_α²). Reader: `phi_io.read_phi3`.

## Φ_2 = Φ_1: `Phi2_sms450_<nuc>_<set>.bin` (2.5 GB)

Φ_2(p12 α_2 | p⃗_3, ms3, mt3; M), eq. (uncoupled) of the paper, with α_2 = (l12 s12 j12 t12; m12, mt12) and
mt3 = M_T − mt12. Read with nucleon 3 active it is Φ_1(ms3 mt3 | p⃗_3; p12 α_2). Grid: p12 mesh of the wave function
(56 points), |p⃗_3| on 20 + 6 points up to 10 fm⁻¹, directions of p⃗_3 on 8 Gauss–Legendre points in cos θ × 16
equidistant points in φ.

Unformatted stream, little endian:

```
int32   twoMT, np12, na2, nc2, np3, nang                       (na2 = 207, nc2 = 22, np3 = 26, nang = 128)
float64 p12(np12), w12(np12), p3(np3), w3(np3), dir(3, nang), wang(nang)
int32   l12(nc2), s12(nc2), j12(nc2), t12(nc2); chan(na2) (1-based), twom12(na2), twomt12(na2)
np3 records: complex128 th(na2, np12, nang, 2, 2)              (Fortran order; last two: ms3, M; index 1 = +1/2)
```

Reader: `phi_io.read_phi2` (memory map `th[ip3, M, ms3, angle, p12, α_2]`). Weights: ∫d³p_3 →
Σ w3 p3² wang, ∫p12² dp12 → Σ w12 p12². The file holds the amplitudes at the mesh points; the densities at q ≠ 0
need them at p⃗_3 + q⃗/3 and p⃗_3 + 2q⃗/3, which `../dens/he3dens` evaluates from Φ_3 (spline in p3). A file for
another set or grid: edit the namelist in `make_phi.sh` (`phifile`, `nth`, `nph`, `np3a`, `np3b`, `jdens`).

## Checks

Run with `check_phi.py` (a second implementation of eq. (uncoupled) and of ρ_1 at q = 0 in Python), removed on
2 Dec 2026 together with the other Python duplicates of the Fortran code; the last version is in the first commit
of the repository.

| | ³He | ³H |
|---|---|---|
| Φ_2 rebuilt in Python from Φ_3 (sympy Clebsch–Gordan, scipy Y_lm, natural spline): max difference, 5 shells, all α_2, M, ms3, angles | 3.6e-15 | 1.8e-15 |
| the same with a not-a-knot spline (size of the interpolation error in p3) | 2.7e-5 of 8.4 | 2.3e-5 of 7.7 |
| norm of Φ_2 on the grid | 0.99956313 | 0.99961411 |
| ρ_1 at q = 0 from the stored Φ_2 against the downloaded file (886b03de / 6f117e62): K = 0, K = 1 | 8.4e-6, 2.0e-6 | 7.9e-6, 1.7e-6 |

Largest entries of the files: 0.340 (K = 0), 0.076 (K = 1). The first row tests the transcription of eq. (uncoupled)
(same formula and spline as `he3dens`), and the q = 0 comparison tests normalisation, couplings and isospin only
(no shift, no sign of q). The formulas themselves and the conventions at q ≠ 0 are tested against GMNP (2.14),
(2.22) with independent code in `inductiveN/checks/audit_dens/` (see `../VALIDATION.md`, Independent cross-checks).
