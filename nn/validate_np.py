"""
validate_np.py -- np validation of the potential tables of smsnn.py against arXiv:1711.08821:
deuteron (Tables VII, VIII), effective-range parameters (Table VI), phase shifts and mixing angles
(App. D, Lambda = 450 MeV).

Run:  python3 validate_np.py > logs/validate_np.log
"""
import sys
import time

import numpy as np

import nnscatt
import paper_tables as PT
from nnscatt import Scatt, deuteron
from smsnn import SMS, HBARC, MN, HB2M, MP, MNEUT

print("validate_np.py", time.strftime("%Y-%m-%d %H:%M:%S"))
print("constants: hbar c = %.6f MeV fm, m_N = %.3f MeV, hbar^2/m_N = %.6f MeV fm^2" % (HBARC, MN, HB2M))

UNC = {"1S0": (0, 0, 1, 1, 0, -1), "3P0": (0, 1, 1, 1, 1, -1), "1P1": (1, 0, 0, 1, 1, -1), "3P1": (1, 1, 1, 1, 1, -1),
       "1D2": (2, 0, 1, 1, 2, -1), "3D2": (2, 1, 0, 1, 2, -1), "1F3": (3, 0, 0, 1, 3, -1), "3F3": (3, 1, 1, 1, 3, -1)}
COU = {("3S1", "3D1", "E1"): (1, 1, 0, 2, 0, 2), ("3P2", "3F2", "E2"): (2, 1, 1, 2, 1, 3),
       ("3D3", "3G3", "E3"): (3, 1, 0, 2, 2, 4), ("3F4", "3H4", "E4"): (4, 1, 1, 2, 3, 5)}

for lam in (450, 500):
    t0 = time.time()
    S = SMS(lam)
    print("\n" + "=" * 100)
    print("Lambda = %d MeV   (constants of the paper; n_ang=%d, n_spl=%d, spectral rule of the port)" % (lam, S.n_ang, S.n_spl))
    # ------------------------------------------------------------------ deuteron
    d = deuteron(S)
    ref = PT.DEUT[lam]
    print("\nDeuteron (3S1-3D1, np, (hbar^2/m_N) p^2 with hbar^2/m_N = %.4f MeV fm^2):" % HB2M)
    print("  nonrelativistic eigenvalue E            = %.6f MeV   (number of negative eigenvalues: %d)" % (d["E"], d["n_neg"]))
    print("  gamma = sqrt(m_N |E|)/hbar c            = %.6f fm^-1" % d["gamma"])
    print("  B = 2 m_N - 2 sqrt(m_N^2 - m_N |E|)     = %.6f MeV   (paper: fitted to %.6f)" % (d["B_rel"], ref["B"]))
    print("  B = mp + mn - sqrt(mp^2 - g^2) - sqrt(mn^2 - g^2), g^2 = m_N|E| = %.6f MeV" % d["B_rel_pn"])
    print("  %-22s %12s %10s" % ("", "this work", "paper"))
    for key, name, fmt in (("PD", "P_D (%)", "%.4f"), ("AS", "A_S (fm^-1/2)", "%.5f"), ("eta", "eta", "%.5f"),
                           ("rd", "r_d (fm)", "%.5f"), ("Q", "Q (fm^2)", "%.5f"), ("Tkin", "<T> (MeV)", "%.4f")):
        print("  %-22s %12s %10s" % (name, fmt % d[key], ref[key]))
    print("  checks: norm in r space %.8f, norm of the interpolated wave function %.10f," % (d["norm_r"], d["norm_dense"]))
    print("          variation of A_S, eta over r = 12..20 fm: %.1e, %.1e; u(r)/r at r->0: %.4f fm^-3/2"
          % (d["AS_spread"], d["eta_spread"], d["u_over_r_0"]))
    # ------------------------------------------------------------------ effective range
    sc = {n: Scatt(S, b, 0) for n, b in UNC.items()}
    cc = {n: Scatt(S, b, 0) for n, b in COU.items()}
    a1, r1, _ = sc["1S0"].ere()
    a3, r3, _ = cc[("3S1", "3D1", "E1")].ere()
    a1b, r1b, _ = sc["1S0"].ere(ks=np.linspace(0.005, 0.08, 10), deg=4)
    a3b, r3b, _ = cc[("3S1", "3D1", "E1")].ere(ks=np.linspace(0.005, 0.08, 10), deg=4)
    e = PT.ERE[lam]
    print("\nEffective-range parameters (fm), np: k cot(delta) (3S1: eigenphase) fitted by a cubic in k^2 for")
    print("k = 0.01..0.12 fm^-1 (in brackets: quartic, k = 0.005..0.08 fm^-1):")
    print("  a(1S0) = %9.4f (%9.4f)   paper %8.3f" % (a1, a1b, e["a_np"]))
    print("  r(1S0) = %9.4f (%9.4f)   paper %8.3f" % (r1, r1b, e["r_np"]))
    print("  a(3S1) = %9.4f (%9.4f)   paper %8.3f" % (a3, a3b, e["a_3S1"]))
    print("  r(3S1) = %9.4f (%9.4f)   paper %8.3f" % (r3, r3b, e["r_3S1"]))
    # ------------------------------------------------------------------ phase shifts
    res = {}
    for n, s_ in sc.items():
        res[n] = [s_.phases(E) for E in PT.ELAB]
    for (nm, npl, ne), s_ in cc.items():
        out = [s_.phases(E) for E in PT.ELAB]
        res[nm], res[npl], res[ne] = [o[0] for o in out], [o[1] for o in out], [o[2] for o in out]
    order = ["1S0", "3S1", "E1", "3D1", "3P0", "1P1", "3P1", "3P2", "E2", "3F2", "1D2", "3D2", "3D3", "E3", "3G3",
             "1F3", "3F3", "3F4", "E4", "3H4"]
    print("\nnp phase shifts and mixing angles (degrees), E_lab in MeV" + ("; second line: paper, App. D" if lam == 450 else
                                                                         "  (no table in the paper for this cutoff)"))
    print("  %-5s" % "" + "".join("%9d" % E for E in PT.ELAB))
    maxdev = {}
    for n in order:
        print("  %-5s" % n + "".join("%9.3f" % v for v in res[n]))
        if lam == 450 and n in PT.NP450:
            print("  %-5s" % "" + "".join("%9.2f" % v for v in PT.NP450[n]))
            dev = np.array(res[n]) - np.array(PT.NP450[n])
            maxdev[n] = (np.max(np.abs(dev[:8])), np.max(np.abs(dev)))
    if lam == 450:
        print("\n  largest |this work - paper| (degrees) up to 200 MeV / up to 300 MeV (paper values are rounded to 0.01):")
        for n in order:
            if n in maxdev:
                print("    %-4s %.4f / %.4f" % (n, *maxdev[n]))
        print("  overall: %.4f / %.4f" % (max(v[0] for v in maxdev.values()), max(v[1] for v in maxdev.values())))
    np.save("data/np_phases_lam%d.npy" % lam, np.array([res[n] for n in order]))
    print("  (time %.0f s)" % (time.time() - t0))
print("\ndone", time.strftime("%H:%M:%S"))
