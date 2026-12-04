"""
fit_pp_nn.py -- 1S0 contact constants of pp and nn for the SMS N4LO+ potential.

The paper (arXiv:1711.08821, Table II) gives Ct_1S0^pp, Ct_1S0^nn and C_1S0^{pp,nn} to three decimals,
which is too coarse.  They are redetermined here from numbers printed in the paper:

  pp : Ct_1S0^pp, C_1S0^{pp,nn}   from the pp 1S0 phase shifts with respect to Coulomb functions of
       App. D (Lambda = 450 MeV only; printed to 0.01 deg), the Coulomb-modified scattering length and
       effective range of Table VI (printed to 0.001 fm) and the rounding intervals of Table II.
  nn : Ct_1S0^nn                  from a_nn = -18.90 fm (Sec. 6.3 of the paper), with C_1S0^nn = C_1S0^pp.

D_1S0 is the np value (common to np, pp, nn).  pp: one-pion exchange with the neutral pion only, mass
m_p in the scattering equation, V_C1 = alpha'/r treated by the method of Vincent and Phatak.
nn: neutral pion only, mass m_n, no electromagnetic interaction.

Every printed number has a rounding interval of half a unit of the last digit.  "Feasible" below means
compatible with all rounding intervals (linearised model, verified by exact evaluation).

Output: ppnn_lecs.json with the sets default / lo / hi for both cutoffs.
Run:  python3 fit_pp_nn.py > logs/fit_pp_nn.log
"""
import json
import time

import numpy as np
from scipy.optimize import linprog, brentq

import paper_tables as PT
from fast1s0 import Fast1S0
from nnscatt import k_of_elab
from smsnn import SMS, MN

print("fit_pp_nn.py", time.strftime("%Y-%m-%d %H:%M:%S"))
KS_PP = np.linspace(0.02, 0.10, 10)      # fm^-1, effective-range fit (cubic in k^2)
KS_NN = np.linspace(0.01, 0.12, 12)
PPKW = dict(R=20.0, npan=24)             # matching radius (fm) and Gauss points per panel of the pp solver
OUT = {}


def solver_checks(S, D, ct, c):
    """Stability of the pp solver with respect to its own settings."""
    kE = [k_of_elab(E, "pp") for E in (1, 10, 100, 300)]
    print("  pp solver, Table II constants: delta(1, 10, 100, 300 MeV) in degrees, a_pp, r_pp in fm")
    for tag, kw, ks, deg in (("R=20 fm, 24 pts/panel (used in the fit)", {}, KS_PP, 3),
                             ("R=12 fm", dict(R=12.0), KS_PP, 3), ("R=15 fm", dict(R=15.0), KS_PP, 3),
                             ("R=30 fm, 6000 r points", dict(R=30.0, nr=6000), KS_PP, 3),
                             ("12 pts/panel", dict(npan=12), KS_PP, 3),
                             ("ERE: quartic in k^2", {}, KS_PP, 4),
                             ("ERE: k = 0.03..0.15, quartic", {}, np.linspace(0.03, 0.15, 12), 4),
                             ("alpha' -> alpha", dict(energy_dep_alpha=False), KS_PP, 3)):
        kw = dict(PPKW, **kw)
        fe = Fast1S0(S, "pp", kE, **kw)
        fk = Fast1S0(S, "pp", ks, **kw)
        a, r = fk.ere(ct, c, D, deg=deg)
        print("    %-38s" % tag + " ".join("%9.5f" % fe.delta(i, ct, c, D) for i in range(4)) + "   %9.5f %8.5f" % (a, r))


for lam in (450, 500):
    t0 = time.time()
    print("\n" + "=" * 110)
    print("Lambda = %d MeV" % lam)
    S = SMS(lam)
    D = S.lecs["D_1S0"]
    t2 = PT.TABLE2_1S0[lam]
    ere_ref = PT.ERE[lam]
    print("  np constants (port yaml): Ct = %.8f, C = %.8f, D = %.8f   (Table II: %.3f, %.3f, %.3f)"
          % (S.lecs["Ct_1S0"], S.lecs["C_1S0"], D, t2["Ct_np"], t2["C_np"], t2["D"]))
    x0 = np.array([t2["Ct_pp"], t2["C_ppnn"]])
    solver_checks(S, D, *x0)

    kE = [k_of_elab(E, "pp") for E in PT.ELAB]
    fE = Fast1S0(S, "pp", kE, **PPKW)
    fK = Fast1S0(S, "pp", KS_PP, **PPKW)
    fN = Fast1S0(S, "nn", KS_NN)

    def phases(x):
        return np.array([fE.delta(i, x[0], x[1], D) for i in range(len(kE))])

    def obs(x, with_phases):
        a, r = fK.ere(x[0], x[1], D)
        return np.concatenate([phases(x), [a, r]]) if with_phases else np.array([a, r])

    use_ph = lam == 450
    if use_ph:
        data = np.array(PT.PP450["1S0"] + [ere_ref["a_pp"], ere_ref["r_pp"]])
        hw = np.array([0.005] * 10 + [0.0005, 0.0005])
        names = ["delta(%d)" % E for E in PT.ELAB] + ["a_pp", "r_pp"]
    else:
        data = np.array([ere_ref["a_pp"], ere_ref["r_pp"]])
        hw = np.array([0.0005, 0.0005])
        names = ["a_pp", "r_pp"]
    sig = hw / np.sqrt(3.0)            # standard deviation of a uniform rounding error

    def jac(x):
        h = np.array([2e-6, 2e-5])
        J = np.empty((data.size, 2))
        for i in range(2):
            xp, xm = x.copy(), x.copy()
            xp[i] += h[i]
            xm[i] -= h[i]
            J[:, i] = (obs(xp, use_ph) - obs(xm, use_ph)) / (2 * h[i])
        return J

    # ---- least squares (Gauss-Newton; 500 MeV: two equations for two unknowns)
    x = x0.copy()
    for it in range(4):
        J = jac(x)
        res = obs(x, use_ph) - data
        dx = np.linalg.lstsq(J / sig[:, None], -res / sig, rcond=None)[0]
        x = x + dx
    J = jac(x)
    res = obs(x, use_ph) - data
    cov = np.linalg.inv((J / sig[:, None]).T @ (J / sig[:, None]))
    xls = x.copy()
    print("\n  sensitivities at the solution (per unit of the constant):")
    for n, row in zip(names, J):
        print("    d %-10s / d Ct = %10.2f     / d C = %9.3f" % (n, row[0], row[1]))
    print("\n  least squares%s:" % ("" if use_ph else " (exact solution of a_pp, r_pp)"))
    print("    Ct_pp = %.7f +- %.7f    C_pp,nn = %.6f +- %.6f    correlation %.3f   (sigma: rounding errors only)"
          % (x[0], np.sqrt(cov[0, 0]), x[1], np.sqrt(cov[1, 1]), cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1])))
    print("    Table II: Ct_pp = %.3f, C_pp,nn = %.3f" % (t2["Ct_pp"], t2["C_ppnn"]))
    print("    residuals (this work - paper), rounding half-width:")
    for n, r_, h_ in zip(names, res, hw):
        print("      %-10s %+9.5f   %.4f %s" % (n, r_, h_, "" if abs(r_) <= h_ else "  outside"))
    if use_ph:
        print("    chi^2 = %.2f for %d data, 2 parameters" % (np.sum((res / sig)**2), data.size))

    # ---- feasible region: all rounding intervals (published observables and Table II)
    A = np.vstack([J, -J, np.eye(2), -np.eye(2)])
    b = np.concatenate([hw - res, hw + res, x0 + 0.0005 - x, -(x0 - 0.0005 - x)])
    ends = {}
    for tag, cvec in (("lo", [0.0, 1.0]), ("hi", [0.0, -1.0])):
        lp = linprog(cvec, A_ub=A, b_ub=b, bounds=[(None, None)] * 2, method="highs")
        ends[tag] = (x + lp.x) if lp.status == 0 else None
    if ends["lo"] is None:
        raise SystemExit("no point is compatible with all rounding intervals")
    # extremes of Ct as well, for the record
    ct_rng = []
    for cvec in ([1.0, 0.0], [-1.0, 0.0]):
        lp = linprog(cvec, A_ub=A, b_ub=b, bounds=[(None, None)] * 2, method="highs")
        ct_rng.append(x[0] + lp.x[0])
    print("\n  region compatible with all rounding intervals (observables above and Table II):")
    print("    C_pp,nn in [%.6f, %.6f],  Ct_pp in [%.7f, %.7f]" % (ends["lo"][1], ends["hi"][1], ct_rng[0], ct_rng[1]))
    # without the Table II box
    A2, b2 = A[:2 * data.size], b[:2 * data.size]
    rng2 = []
    for cvec in ([0.0, 1.0], [0.0, -1.0]):
        lp = linprog(cvec, A_ub=A2, b_ub=b2, bounds=[(None, None)] * 2, method="highs")
        rng2.append(x[1] + lp.x[1] if lp.status == 0 else np.nan)
    print("    from the observables alone (without Table II): C_pp,nn in [%.6f, %.6f]" % tuple(rng2))

    # ---- the three sets.  default: least squares (450) or the middle of the compatible interval of C
    #      with Ct_pp from a_pp (500).  lo / hi: ends of the compatible interval of C.
    def ct_for_a(c, target):
        return brentq(lambda ct: fK.ere(ct, c, D)[0] - target, x0[0] - 2e-3, x0[0] + 2e-3, xtol=1e-12)

    sets = {}
    if use_ph:
        sets["default"] = xls
    else:
        cmid = 0.5 * (ends["lo"][1] + ends["hi"][1])
        sets["default"] = np.array([ct_for_a(cmid, ere_ref["a_pp"]), cmid])
    # the ends are vertices of the linearised region; they are moved by 3 % towards the default set so
    # that they are inside the exact region
    for tag in ("lo", "hi"):
        sets[tag] = sets["default"] + 0.97 * (ends[tag] - sets["default"])

    def ct_nn_for(c):
        return brentq(lambda ct: fN.ere(ct, c, D)[0] - PT.A_NN, x0[0] - 3e-3, x0[0] + 3e-3, xtol=1e-12)

    print("\n  sets (units 10^4 GeV^-2 and 10^4 GeV^-4):")
    print("    %-8s %12s %11s %12s | %9s %8s | %9s %8s | compatible" % ("set", "Ct_pp", "C_pp,nn", "Ct_nn", "a_pp", "r_pp",
                                                                       "a_nn", "r_nn"))
    OUT[str(lam)] = {}
    table = {}
    for tag in ("default", "lo", "hi"):
        ct, c = sets[tag]
        ctn = ct_nn_for(c)
        o = obs(sets[tag], use_ph)
        ok = bool(np.all(np.abs(o - data) <= hw) and abs(ct - x0[0]) <= 0.0005 and abs(c - x0[1]) <= 0.0005)
        a, r = fK.ere(ct, c, D)
        an, rn = fN.ere(ctn, c, D)
        ph = phases(sets[tag])
        table[tag] = ph
        print("    %-8s %12.8f %11.7f %12.8f | %9.5f %8.5f | %9.5f %8.5f | %s" % (tag, ct, c, ctn, a, r, an, rn, "yes" if ok else "NO"))
        OUT[str(lam)][tag] = dict(Ct_pp=float(ct), C_ppnn=float(c), Ct_nn=float(ctn), D_1S0=float(D),
                                  a_pp=float(a), r_pp=float(r), a_nn=float(an), r_nn=float(rn))
    print("    paper    %12.3f %11.3f %12.3f | %9.3f %8.3f | %9.2f" % (t2["Ct_pp"], t2["C_ppnn"], t2["Ct_nn"], ere_ref["a_pp"],
                                                                       ere_ref["r_pp"], PT.A_NN))
    d = OUT[str(lam)]
    print("    spread lo..hi: C_pp,nn %.2e, Ct_pp %.2e, Ct_nn %.2e" % (d["hi"]["C_ppnn"] - d["lo"]["C_ppnn"],
                                                                      d["hi"]["Ct_pp"] - d["lo"]["Ct_pp"], d["hi"]["Ct_nn"] - d["lo"]["Ct_nn"]))
    # ---- nn: how the fitted Ct_nn compares with Table II
    dd = d["default"]
    fNavg = Fast1S0(S, "nn", KS_NN, mass=MN)
    fPn = Fast1S0(S, "pp", KS_NN, coulomb=False)
    h = 1e-6
    dadc = (fN.ere(dd["Ct_nn"] + h, dd["C_ppnn"], D)[0] - fN.ere(dd["Ct_nn"] - h, dd["C_ppnn"], D)[0]) / (2 * h)
    print("\n  nn (default set): d a_nn / d Ct_nn = %.0f fm per unit; Table II prints Ct_nn = %.3f, i.e. [%.4f, %.4f):"
          % (dadc, t2["Ct_nn"], t2["Ct_nn"] - 0.0005, t2["Ct_nn"] + 0.0005))
    for tag, ctn in (("fitted Ct_nn = %.7f" % dd["Ct_nn"], dd["Ct_nn"]), ("Ct_nn = Table II - 0.0005", t2["Ct_nn"] - 0.0005),
                     ("Ct_nn = Table II", t2["Ct_nn"]), ("Ct_nn = Table II + 0.0005", t2["Ct_nn"] + 0.0005),
                     ("Ct_nn = Ct_pp", dd["Ct_pp"])):
        print("    %-30s a_nn = %9.4f fm, r_nn = %.4f fm" % ((tag,) + fN.ere(ctn, dd["C_ppnn"], D)))
    print("    fitted Ct_nn, m_N instead of m_n in the scattering equation: a_nn = %.4f fm" % fNavg.ere(dd["Ct_nn"], dd["C_ppnn"], D)[0])
    print("    pp without Coulomb interaction (m_p, default set):            a = %.4f fm, r = %.4f fm" % fPn.ere(dd["Ct_pp"], dd["C_ppnn"], D))

    print("\n  pp 1S0 phase shifts with respect to Coulomb functions (degrees):")
    print("    %-9s" % "E_lab" + "".join("%9d" % E for E in PT.ELAB))
    for tag in ("default", "lo", "hi"):
        print("    %-9s" % tag + "".join("%9.4f" % v for v in table[tag]))
    if lam == 450:
        print("    %-9s" % "paper" + "".join("%9.2f" % v for v in PT.PP450["1S0"]))
    tb = phases(x0)
    print("    %-9s" % "Table II" + "".join("%9.4f" % v for v in tb) + "   (constants rounded to three decimals: a_pp = %.4f, r_pp = %.4f)"
          % fK.ere(x0[0], x0[1], D))
    print("  (time %.0f s)" % (time.time() - t0), flush=True)

OUT["comment"] = ("1S0 constants of pp and nn refitted in fit_pp_nn.py to numbers printed in arXiv:1711.08821; "
                  "not the authors' values. Units 10^4 GeV^-2 (Ct), 10^4 GeV^-4 (C), 10^4 GeV^-6 (D).")
with open("ppnn_lecs.json", "w") as f:
    json.dump(OUT, f, indent=1)
print("\nwrote ppnn_lecs.json")
print("done", time.strftime("%H:%M:%S"))
