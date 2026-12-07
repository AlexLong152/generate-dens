# SMS N4LO+ nucleon-nucleon potential: partial-wave tables for np, pp, nn (Λ = 450, 500 MeV)

**In this folder since 7 Dec 2026:** the generator (`make_vnn.py`, `smsnn.py`, `port/`, `ppnn_lecs.json`,
`make_mesh.py`, the mesh of the Faddeev code in `data/`). The scattering code, the readers and the check,
validation and fit scripts were removed and are in the history of the repository (`git log --diff-filter=D --name-only -- nn`).
The sections below are the record of the conventions and of the validation made with them.

Generator of the potential files of `../SPEC.md` Sec. 3 for the semilocal momentum-space regularised chiral
potential of Reinert, Krebs, Epelbaum, EPJA 54, 86 (2018), arXiv:1711.08821 ("the paper"), at N4LO+.
All numbers below come from the logs in `logs/`; the commands are listed in Sec. 9.

## 1. Files

| File | Content |
|---|---|
| `make_vnn.py` | generator: `python3 make_vnn.py --mesh MESHFILE --lambda 450 --out OUTFILE [--ppset default\|lo\|hi]` |
| `smsnn.py` | the potential: long-range functions (calls the port), partial-wave projection, contact terms, isospin |
| `port/` | unmodified copy of the np Python port (`sms_chiral_potential.py`, `constants.py`, the two files of np constants, `LICENSE` (MIT, BUQEYE 2022), `SHA256SUMS`) |
| `ppnn_lecs.json` | refitted 1S0 constants of pp and nn, sets `default`, `lo`, `hi` (written by `fit_pp_nn.py`) |
| removed: `nnscatt.py`, `fast1s0.py` | deuteron, K matrix, phase shifts, Vincent-Phatak matching for pp, effective-range expansion |
| `make_mesh.py` | mesh file from the map `radial_mesh` (`smsnn.radial_mesh`, the same as in `../faddeev/src/quadrature.f90`) |
| removed: `read_vnn.py`, `read_vnn.f90` (+ `Makefile`) | readers of the potential file; both recompute the deuteron from the file |
| removed: `check_*.py`, `validate_*.py`, `fit_pp_nn.py`, `paper_tables.py`, `sample_elements.py` | checks, validation, fit, reference numbers transcribed from the TeX source of the paper |
| `data/mesh_44_20_1_7_35.dat` (`.weights`) | mesh `radial_mesh(44, 20, 1, 7, 35)`: 64 points, 8.52e-4 … 34.9038 fm⁻¹ |
| `data/vnn_sms_n4lop_lam450.bin`, `data/vnn_sms_n4lop_lam500.bin` | potential files, set `default` |
| `data/vnn_sms_n4lop_lam{450,500}_{lo,hi}.bin` | the same with the alternative pp/nn sets |

Each file: 64 mesh points, 42 blocks (all j ≤ 6; t = 0: np; t = 1: nn, np, pp), 2 557 600 bytes.
A mesh file is plain text, one momentum (fm⁻¹) per line. Options of `make_vnn.py` beyond the required ones:
`--jmax` (default 6; not validated above 6), `--n-ang`, `--n-spl`, `--lecfile`, `--ct-nn` (override of C̃_1S0^nn).

## 2. The downloaded port

`sms_chiral_potential.py` and `constants.py` were read completely before use: they import only `numpy`,
`scipy.special.erfc`, `typing` and their own constants and do numerics only (no file, network or process access).
The copies in `port/` are unmodified (checksums in `port/SHA256SUMS`); constants other than the port's own are
set as module attributes at run time by `smsnn.set_port_constants`. Only the scalar functions of the long-range
part are taken from the port (its `_c_functions_*`, `_spectral_integrals_*`, `_spectral_function_terms`);
`smsnn.LongRange.ops` is a vectorised copy of the port's `_long_range_interaction` and agrees with it to
≤ 6e-15 (`logs/check_port.log`, part a). The port's own partial-wave projection is not used: it has 64
Gauss-Legendre points in cos θ and a 200-point spline, which is sufficient for np scattering but not for momenta
up to 35 fm⁻¹ (Sec. 7), and its function `coupled_potential` changes the sign of the off-diagonal elements.
The N3LO branch of the port refers to undefined names; only N4LO+ (and LO for the check of Sec. 4) is used.

## 3. Conventions established

**Units and normalisation.** The port works in GeV. With v the potential in GeV⁻² normalised as in the paper
(long-range part and contacts divided by (2π)³, contact constants in 10⁴ GeV⁻²⁻²ⁿ), the matrix elements of
SPEC Sec. 3 are

    V [MeV fm³] = (ħc)³ · 10⁻⁶ · v [GeV⁻²],      ħc = 197.327 MeV fm,      p [GeV] = p [fm⁻¹] · ħc · 10⁻³.

(The arrays returned by the port contain an extra factor π/2, and its K-matrix helper a factor ħc·m_N; neither
is in the files.) For chiral order ≥ N3LO the whole long-range part is multiplied by
(m_N/2)(1/√(m_N² + p'²) + 1/√(m_N² + p²)), as in the port.

**Equation.** App. C of the paper: T = V + m_N ∫ dq q² V T/(k² − q² + iε), S = 1 − iπ k m_N T, "the relativistic
Schrödinger equation cast in nonrelativistic form", with m_N = 2m_p m_n/(m_p + m_n) for np, m_p for pp, m_n for
nn, and the relativistic relation between E_lab and k². In the units of the SPEC this is exactly

    (ħ²/m_N) p² ψ_l(p) + Σ_l' ∫ dp' p'² V_ll'(p, p') ψ_l'(p') = E ψ_l(p),      E = (ħ²/m_N) k².

For the deuteron E = −(ħ²/m_N) γ² is the eigenvalue of this equation, and the binding energy quoted in the
paper follows from the relativistic relation E_d = 2√(m_N² − γ²) − 2 m_N, i.e. B = 2m_N − 2√(m_N² − m_N|E|).

**Constants.** Those printed in Sec. 6.1 of the paper: m_p = 938.272, m_n = 939.565, m_N = 938.918,
M_π± = 139.57, M_π0 = 134.98, M_π = 138.03 (two-pion exchange), F_π = 92.4 MeV, g_A = 1.29; πN constants and
np contact constants (8 digits) as in the port. The port's own constants (more digits for the masses,
M_π = (M_π0 + 2M_π±)/3) are rejected by the np 1S0 scattering length (Sec. 5).

**Basis, signs, ordering.** Basis of SPEC Sec. 2: Clebsch-Gordan coupling of Y_lm(p̂) with |s m_s⟩,
Condon-Shortley phases, no factor i^l. `V(row, col) = ⟨p_row l_row|V|p_col l_col⟩`, index (ic − 1)·npts + ip,
ic = 1 for l1 = j − 1, ic = 2 for l2 = j + 1; the matrix of a block is symmetric. In this basis the
off-diagonal elements have the sign of the paper's contact terms, ⟨3S1, p'|V|3D1, p⟩ = C_ε1 p² + …, and the
one-pion exchange gives ⟨3S1|V|3D1⟩ > 0 at low momenta; the D-wave component ψ_2(p) of the deuteron then has the
sign opposite to ψ_0(p) (w(r) = −√(2/π) r ∫ dp p² j_2(pr) ψ_2(p) > 0). In the convention with i^l (the
paper's S matrix, and the port's `coupled_potential`) the off-diagonal elements have the opposite sign.
Example from `data/vnn_sms_n4lop_lam450.bin` (`logs/sample_elements.log`), p_20 = 0.732564, p_30 = 2.354418 fm⁻¹:
⟨p_20 3S1|V|p_30 3D1⟩ = V(20, 64+30) = V(64+30, 20) = +19.5693106, ⟨p_20 3D1|V|p_30 3S1⟩ = V(64+20, 30) =
+0.169171491 MeV fm³.

**Isospin.** One-pion exchange: np: −V(M_π0) + 2(−1)^(t+1) V(M_π±); pp and nn: V(M_π0). Two-pion exchange:
isospin symmetric (M_π = 138.03 MeV). Contacts: C̃_1S0 different for np, pp, nn; C_1S0 different for np and
pp = nn; D_1S0 and all other constants common. These are all isospin-breaking terms of the paper's strong
potential (its Sec. 2, 4 and 6; no charge dependence of the πN coupling). The nucleon-mass difference enters
only through the mass in the scattering equation, the electromagnetic interactions (improved Coulomb, magnetic
moment, vacuum polarisation) are not part of the potential and not in the files.

## 4. Sign and ordering fixed independently (`check_ope_projection.py`, `check_port.py`)

The regularised one-pion exchange of the paper (its Eqs. for V_1π,Λ with the subtraction constant C(M_π)) was
projected by a four-dimensional angular quadrature with explicit Pauli matrices, Clebsch-Gordan coefficients and
Y_lm(p̂) in the SPEC basis, and compared with the long-range part of the unmodified port at LO and with `smsnn`
(momentum pairs (0.3, 0.3), (0.5, 1.2), (1.2, 0.5), (1.5, 2.5) fm⁻¹; 1S0, 3P0, 1P1, 3P1, 3S1-3D1, 1D2, 3D2,
3P2-3F2, all four elements of the coupled blocks):

| | Λ = 450 | Λ = 500 |
|---|---|---|
| largest \|quadrature/port − 1\| (np) | 7.6e-6 | 3.2e-6 |
| largest \|quadrature/smsnn − 1\| (np) | 5.7e-10 | 1.1e-9 |
| largest \|quadrature/smsnn − 1\| (pp, π⁰ only) | 3.4e-12 | 6.7e-12 |

All signs agree: the port's internal arrays `spectral[3]`, `spectral[4]` are ⟨j−1|V|j+1⟩ and ⟨j+1|V|j−1⟩ of
the SPEC basis (first momentum = row). The differences to the port are its 64-point angular integration.
Full N4LO+ (`logs/check_port.log`): kernels of all operator structures agree with the port's projection for
j = 0 … 6 (largest deviation of the ratio from 1: 2.4e-12); matrix elements of all blocks j ≤ 6 agree to
1.4e-6 (450) and 1.6e-6 (500) of the block maximum, the contact part to rounding.

## 5. Validation, np

`logs/validate_np.log` (dense mesh 0 … 48 fm⁻¹, 216 points; constants of the paper), paper: Tables VI-VIII, App. D.

| Deuteron | Λ = 450 | paper | Λ = 500 | paper |
|---|---|---|---|---|
| E, eigenvalue with ħ²/m_N = 41.4711 MeV fm² (MeV) | −2.223288 | | −2.223335 | |
| B = 2m_N − 2√(m_N² − m_N\|E\|) (MeV) | 2.224605 | 2.224575 (fitted) | 2.224653 | 2.224575 (fitted) |
| P_D (%) | 4.5886 | 4.59 | 5.0135 | 5.01 |
| A_S (fm^−1/2) | 0.88474 | 0.8847 | 0.88494 | 0.8849 |
| η | 0.02553 | 0.0255 | 0.02567 | 0.0257 |
| r_d (fm) | 1.96629 | 1.966 | 1.96732 | 1.967 |
| Q (fm²) | 0.27008 | 0.270 | 0.27312 | 0.273 |
| ⟨T⟩ (MeV) | 14.2187 | 14.22 | 15.1151 | 15.11 |

The same E and P_D are obtained from the potential files on the 64-point mesh by both readers
(`logs/read_vnn_py.log`, `logs/read_vnn_f90.log`): −2.223288 MeV, 4.5886 % and −2.223335 MeV, 5.0135 %.
With distinct m_p, m_n in the relativistic relation B changes by less than 1e-6 MeV.

| Effective range (fm) | Λ = 450 | paper | Λ = 500 | paper |
|---|---|---|---|---|
| a(1S0 np) | −23.7409 | −23.739 | −23.7456 | −23.742 |
| r(1S0 np) | 2.6966 | 2.697 | 2.6983 | 2.698 |
| a(3S1) | 5.4204 | 5.420 | 5.4212 | 5.421 |
| r(3S1) | 1.7540 | 1.754 | 1.7549 | 1.754 |

np phase shifts and mixing angles, Λ = 450, E_lab = 1, 5, 10, 25, 50, 100, 150, 200, 250, 300 MeV, 17 waves
tabulated in App. D of the paper (1S0, 3S1, ε1, 3D1, 3P0, 1P1, 3P1, 3P2, ε2, 3F2, 1D2, 3D2, 3D3, ε3, 1F3,
3F3, 3F4): largest |this work − paper| = 0.0050° (the paper prints two decimals), up to 200 MeV and up to
300 MeV alike. The full tables for both cutoffs are in the log. Stapp parameters are obtained from the S matrix
after S_l'l → i^(l−l') S_l'l.

Remaining differences to the paper: B_d is 0.03 keV (450) and 0.08 keV (500) above the fitted value and a(1S0 np)
0.002 and 0.004 fm below the printed one. They are not due to the numerics of the matrix elements: the
unmodified port gives the same deuteron energy to 0.4 and 0.5 eV (`logs/check_port_deuteron.log`) and the same
a(1S0) to 1e-4 fm (`logs/check_port_1s0.log`). With the port's own constants B_d = 2.224570 (450) and 2.224727
(500) MeV, a(1S0 np) = −23.7234 and −23.7240 fm (0.016 and 0.018 fm from the paper), which is why the constants
printed in the paper are used. The digits of the constants the authors used beyond those printed are not known.

## 6. pp and nn

**Method.** pp: neutral-pion exchange, C̃_1S0^pp, C_1S0^pp,nn, mass m_p, k² = m_p E_lab/2, V_C1 = α'/r with
α' = α(1 + 2k²/m_p²)/√(1 + k²/m_p²) (Sec. 5 of the paper) cut off at R = 20 fm in momentum space, K matrix
matched at R to Coulomb functions (Vincent-Phatak); phase shifts with respect to Coulomb functions, as in App. D
and Table VI of the paper (δ_C1+N^C1). Effective-range function C_0²(η') k cot δ + 2kη' h(η'), cubic in k²,
k = 0.02 … 0.10 fm⁻¹. Stability (`logs/fit_pp_nn.log`): R = 15, 20, 30 fm, 12 or 24 points per panel, other
fit windows change a_pp by ≤ 3e-5 fm, r_pp by ≤ 5e-5 fm and the phases by ≤ 3e-5° (R = 12 fm: r_pp by 1.6e-4 fm). With α instead of α' the
1S0 phase changes by +0.018° at 1 MeV and −0.11° at 300 MeV, so the paper's tables can be reproduced only with α'.

**Waves without refitted constants** (`logs/validate_pp.log`, Λ = 450): 3P0, 3P1, 3P2, ε2, 3F2, 1D2, 3F3, 3F4 at
the ten energies agree with App. D of the paper to ≤ 0.0052° (two printed decimals). This tests the neutral-pion
exchange, the np constants in pp and the Coulomb treatment.

**Refit of the 1S0 constants** (`fit_pp_nn.py`, `logs/fit_pp_nn.log`). These constants are refitted here; they
are not the authors' values, which are published to three decimals only. With the three-decimal values of
Table II the pp 1S0 phase at Λ = 450 is 0.014 … 0.023° below the paper's table, and a_pp = −7.8101 (450),
−7.8947 fm (500) instead of −7.815, −7.816 fm.

- Λ = 450: C̃_pp and C_pp,nn from a least-squares fit to the ten pp 1S0 phase shifts of App. D, a_pp = −7.815 fm
  and r_pp = 2.770 fm (Table VI), each with the uncertainty of its rounding. All twelve numbers are reproduced
  within their rounding interval (χ² = 2.7).
- Λ = 500: no phase-shift table is published. a_pp = −7.816 fm, r_pp = 2.772 fm and the rounding interval of
  C_pp,nn in Table II are used: C_pp,nn at the centre of the allowed interval, C̃_pp from a_pp.
- nn: C̃_nn from a_nn = −18.90 fm with C_nn = C_pp, neutral-pion exchange, mass m_n, no electromagnetic term.
- `lo`, `hi`: the two ends (moved 3 % inwards) of the interval of C_pp,nn compatible with all rounding intervals,
  with the corresponding C̃_pp, and C̃_nn refitted to a_nn = −18.90 fm.

Units 10⁴ GeV⁻² (C̃) and 10⁴ GeV⁻⁴ (C); D_1S0 = 2.57891210 (450), 1.72212400 (500) ×10⁴ GeV⁻⁶ is the np value.

| Λ | set | C̃_1S0^pp | C_1S0^pp,nn | C̃_1S0^nn | a_pp | r_pp | a_nn | r_nn |
|---|---|---|---|---|---|---|---|---|
| 450 | default | 0.01198812 | 0.1326142 | 0.01143430 | −7.81506 | 2.77002 | −18.90000 | 2.81458 |
| 450 | lo | 0.01199174 | 0.1325148 | 0.01143625 | −7.81452 | 2.77002 | −18.90000 | 2.81452 |
| 450 | hi | 0.01198485 | 0.1327183 | 0.01143226 | −7.81549 | 2.77003 | −18.90000 | 2.81464 |
| 450 | Table II / VI | 0.012 | 0.133 | 0.012 | −7.815 | 2.770 | −18.90 | |
| 500 | default | 0.05830267 | 0.1310000 | 0.05760546 | −7.81600 | 2.77209 | −18.90000 | 2.81648 |
| 500 | lo | 0.05829745 | 0.1305150 | 0.05760006 | −7.81552 | 2.77191 | −18.90000 | 2.81621 |
| 500 | hi | 0.05830788 | 0.1314850 | 0.05761090 | −7.81650 | 2.77228 | −18.90000 | 2.81674 |
| 500 | Table II / VI | 0.058 | 0.131 | 0.058 | −7.816 | 2.772 | −18.90 | |

How well they are determined (rounding of the published numbers only):

- Λ = 450: C̃_pp = 0.0119881 ± 0.0000012, C_pp,nn = 0.132614 ± 0.000035 (1σ, correlation −0.68); region compatible
  with all rounding intervals: C_pp,nn ∈ [0.132512, 0.132721], C̃_pp ∈ [0.0119848, 0.0119919]. Both round to the
  values of Table II.
- Λ = 500: a_pp and r_pp alone give C_pp,nn = 0.130811 ± 0.00059, C̃_pp = 0.0582999 ± 0.0000086 (correlation
  +0.99), compatible interval [0.12969, 0.13194]; with Table II: C_pp,nn ∈ [0.1305, 0.1315],
  C̃_pp ∈ [0.0582934, 0.0583119]. The allowed interval of C_pp,nn is five times wider than at 450.
- Between `lo` and `hi` the pp 1S0 phase changes by ≤ 0.009° (450) and ≤ 0.048° (500, at 300 MeV), a_pp by 0.001 fm.

pp 1S0 phase shifts (degrees, with respect to Coulomb functions), set `default`:

| E_lab (MeV) | 1 | 5 | 10 | 25 | 50 | 100 | 150 | 200 | 250 | 300 |
|---|---|---|---|---|---|---|---|---|---|---|
| Λ = 450 | 32.7902 | 54.8779 | 55.2613 | 48.7493 | 39.0500 | 25.1770 | 15.1124 | 7.1893 | 0.7206 | −4.6398 |
| paper, 450 | 32.79 | 54.88 | 55.26 | 48.75 | 39.05 | 25.18 | 15.11 | 7.19 | 0.72 | −4.64 |
| Λ = 500 | 32.7909 | 54.8678 | 55.2455 | 48.7302 | 39.0433 | 25.2112 | 15.1633 | 7.1965 | 0.5971 | −5.0012 |

**Unresolved: C̃_nn at Λ = 450.** The value fitted to a_nn = −18.90 fm, 0.011434, rounds to 0.011, while Table II
prints 0.012. In this calculation the interval [0.0115, 0.0125) of Table II corresponds to a_nn between −18.78 and
−17.18 fm (d a_nn/d C̃_nn = 1767 fm per unit), so the two statements of the paper differ by at least 0.12 fm in
a_nn or 6.6e-5 in C̃_nn. At Λ = 500 there is no such difference (0.057605 rounds to 0.058). The fit to a_nn is
used, as stated in the paper; `--ct-nn` overrides it. nn pairs do not occur in ³He.

For orientation (default sets): the same nn potential with m_N instead of m_n in the scattering equation gives
a_nn = −18.761 (450), −18.756 fm (500); pp without Coulomb interaction a = −17.718, −17.546 fm; nn with
C̃_nn = C̃_pp a_nn = −17.968, −17.801 fm.

## 7. Numerical accuracy of the tables

**Integration over the angle and spline** (`logs/check_convergence.log`). The partial-wave projection is done
in the momentum transfer q between |p − p'| and min(p + p', 12Λ) with n_ang = 96 Gauss-Legendre points (Legendre
moments of the scalar functions, kernels from Clebsch-Gordan algebra); the long-range functions are splined on
12000 equidistant points in q. Tables for all blocks j ≤ 6 (np; pp for t = 1; nn has the long-range part of pp)
on the production mesh (64 points, 20 of them above 7 fm⁻¹) were recomputed with other settings. Largest
difference to the default tables relative to the largest element of the block, the same restricted to
p, p' > 7 fm⁻¹ (relative to the largest element there), and the change of the deuteron energy:

| variant | 450: all | 450: p, p' > 7 | 450: ΔE_d | 500: all | 500: p, p' > 7 | 500: ΔE_d |
|---|---|---|---|---|---|---|
| n_ang = 64 | 7.5e-12 | 5.0e-12 | < 0.01 eV | 1.0e-11 | 2.4e-12 | < 0.01 eV |
| n_ang = 128 | 6.5e-12 | 6.2e-12 | < 0.01 eV | 1.3e-11 | 2.5e-12 | < 0.01 eV |
| n_ang = 192 | 7.0e-12 | 4.4e-12 | < 0.01 eV | 9.8e-12 | 2.9e-12 | < 0.01 eV |
| spline on 6000 points | 2.6e-10 | 2.1e-10 | < 0.01 eV | 2.0e-10 | 1.2e-10 | < 0.01 eV |
| spline on 24000 points | 4.8e-12 | 1.0e-11 | < 0.01 eV | 1.2e-11 | 6.4e-12 | < 0.01 eV |
| no spline (direct evaluation) | 4.9e-12 | 1.1e-11 | < 0.01 eV | 1.2e-11 | 7.0e-12 | < 0.01 eV |
| n_ang = 192, no spline | 6.7e-12 | 1.2e-11 | < 0.01 eV | 1.2e-11 | 6.1e-12 | < 0.01 eV |
| inner integration of the spectral functions, 128 instead of 64 points | 3.2e-14 | 8.9e-13 | < 0.01 eV | 2.8e-14 | 2.1e-13 | < 0.01 eV |
| spectral integration, upper limit 4 instead of 2.5 GeV | 4.0e-9 | 1.8e-8 | 0.01 eV | 3.0e-7 | 6.4e-7 | +0.83 eV |
| spectral integration, 256 instead of 128 points | 2.4e-4 | 1.9e-3 | +1320.8 eV | 2.8e-4 | 8.8e-4 | +1563.9 eV |
| spectral integration, 512 instead of 128 points | 3.7e-4 | 2.9e-3 | +1985.7 eV | 4.2e-4 | 1.3e-3 | +2351.1 eV |

The differences are largest for j = 5, 6 (≤ 1.3e-11 except with the 6000-point spline; per-j numbers in the log). The deuteron energy on the
production mesh and on the dense mesh agree to 0.1 eV (−2.2232876 MeV at 450; −2.2233353 and −2.2233352 MeV at 500).
With respect to the angular integration and the spline the tables are therefore converged to about 1e-11 of the
block maximum for all j ≤ 6 and up to 35 fm⁻¹, and the deuteron energy to better than 0.01 eV.

**Symmetry.** With both triangles computed independently, max|V − Vᵀ|/max|V| = 1.2e-14 (450) and 9.4e-15 (500)
over all blocks. `make_vnn.py` writes (V + Vᵀ)/2; the files are exactly symmetric (column `asym` of the reader logs).

**Spectral integration: the port's 128-point rule is kept; it is not a converged integral** (`logs/check_spectral.log`). The port
integrates the two-pion-exchange spectral functions over μ with a fixed 128-point Gauss-Legendre rule. Two of the
spectral functions behave like 1/√(μ − 2M_π) at threshold, so the rule converges only like 1/N: on doubling the
number of points the isovector central function W_C changes by 2.6e-3 (450) and 3.7e-3 (500), then by half as much
at each further doubling; V_C by 9e-5 and 4e-5; all other functions by ≤ 3e-6. The deuteron energy moves by

| points | 128 | 256 | 512 | 1024 |
|---|---|---|---|---|
| E_d − E_d(128), Λ = 450 (keV) | 0 | +1.321 | +1.986 | +2.319 |
| E_d − E_d(128), Λ = 500 (keV) | 0 | +1.564 | +2.351 | +2.746 |

i.e. B_d = 2.224605, 2.223283, 2.222617, 2.222283 MeV at 450. The value 2.224575 MeV to which the constants were
fitted is reproduced (to 0.03 and 0.08 keV) only with the 128-point rule. This indicates that the constants were
fitted with it; the rule is therefore treated as part of the definition of the potential and used for all tables. It is the one setting with respect to which the tables are not
converged in the mathematical sense; changing it changes the potential, not its accuracy.

**Numerics of the port.** The unmodified port (64 points in cos θ, 200-point spline) differs from the tables
here by 8e-6 … 1.1e-5 of the block maximum in 3S1-3D1 and 1S0 on meshes up to 48 fm⁻¹ and by 0.4 … 0.5 eV in the
deuteron energy (`logs/check_port_deuteron.log`, `logs/check_port_1s0.log`). Its projection fails at high
momenta (`logs/check_port_highp.log`): the diagonal long-range elements V(p, p) of 1S0, 3S1 and ⟨3S1|V|3D1⟩
deviate from the tables here by ≤ 3e-7 up to 6 fm⁻¹, 1e-4 at 10, 0.1 … 0.3 % at 15, 0.5 … 1.1 % at 20 and
4 … 8 % at 34.9 fm⁻¹ (1P1, Λ = 450: 2 % at 10 fm⁻¹, wrong sign and magnitude at 34.9 fm⁻¹), while
the tables here change by ≤ 1.4e-10 at the same points between the default settings and n_ang = 192 without spline.

## 8. Limitations and open points

- The 1S0 constants of pp and nn are refitted to numbers printed in the paper, not the authors' values
  (Sec. 6); at Λ = 500 there is no published pp phase-shift table to test them, and C̃_nn at Λ = 450 disagrees
  with the rounding of Table II.
- The spectral integration is the 128-point rule of the port, treated as part of the definition of the
  potential; it is not a converged integral (Sec. 7: 1.3 to 2.7 keV in the deuteron energy).
- The constants of the authors beyond the printed digits are unknown: B_d is reproduced to 0.03 (450) and
  0.08 keV (500), a(1S0 np) to 0.002 and 0.004 fm.
- The files contain the strong interaction only. The pp constants were determined with V_C1 = α'/r and the mass
  m_p, nn with m_n; a calculation with ħ²/m_N for all pairs and another Coulomb potential is not the calculation
  to which they were fitted.
- Only N4LO+, Λ = 450 and 500 MeV (np constants exist in the port for these two cutoffs only); j ≤ 6.
- Above about 10 fm⁻¹ the tables differ from the port's own projection (Sec. 7) and rest on the convergence
  tests made here; no independent table of the potential at such momenta was available, and whether the code
  of the authors shares the port's projection is not known.
- No three-nucleon calculation was done here.

## 9. Commands (all with `python3`, run in this folder)

Only `make_mesh.py` and `make_vnn.py` are still in the folder.

    check_port.py            > logs/check_port.log             port against smsnn: functions, kernels, matrix elements
    check_ope_projection.py  > logs/check_ope_projection.log   independent projection of the one-pion exchange
    check_port_deuteron.py   > logs/check_port_deuteron.log    deuteron with the port's own matrix elements
    check_port_1s0.py        > logs/check_port_1s0.log         np 1S0 effective range with the port's matrix elements
    check_port_highp.py      > logs/check_port_highp.log       the port's projection at momenta up to 34.9 fm^-1
    validate_np.py           > logs/validate_np.log            deuteron, effective range, np phase shifts
    fit_pp_nn.py             > logs/fit_pp_nn.log              pp/nn 1S0 constants -> ppnn_lecs.json
    validate_pp.py           > logs/validate_pp.log            pp phase shifts
    check_spectral.py        > logs/check_spectral.log         spectral integration
    check_convergence.py     > logs/check_convergence.log      angular integration, spline, symmetry, all blocks
    make_mesh.py 44 20 1 7 35 data/mesh_44_20_1_7_35.dat > logs/make_mesh.log
    make_vnn.py --mesh data/mesh_44_20_1_7_35.dat --lambda 450 --out data/vnn_sms_n4lop_lam450.bin --ppset default
                             > logs/make_vnn_lam450_default.log   (likewise 500 and lo, hi)
    read_vnn.py FILE data/mesh_44_20_1_7_35.dat.weights          > logs/read_vnn_py.log   (six files)
    sample_elements.py       > logs/sample_elements.log        a few elements of the files
    make read_vnn; ./read_vnn FILE 44 20 1 7 35                  > logs/read_vnn_f90.log  (six files)

The two readers print identical headers and checksums for all 252 blocks of the six files (sums of the elements
agree to 3e-15) and the same deuteron energy.

## Audit (2026-12-02)

Independent audit: `inductiveN/checks/audit_nn/`, summary in `../VALIDATION.md` (Independent cross-checks). No error found in the Λ = 450
table. It closes the item "Unresolved: C̃_nn" above: the nn row of Table II of arXiv:1711.08821 is a copy of the
pp row, so the printed 0.012 is not the value fitted to a_nn = −18.90 fm (0.0114). At Λ = 500 the downloaded data
file `port/sms_lecs_n4lop_lam500.yaml` has the ³F4 contact of Λ = 550 (0.4246742; Table II: 0.427), which changes
E(³He) by less than 0.02 keV. The factor (m_N/2)(1/E_p + 1/E_p′) on the long-range part is required by the
published potential (without it E_d = −2.687 MeV), with the average nucleon mass also for pp and nn.
