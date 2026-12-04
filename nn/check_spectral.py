"""
check_spectral.py -- the spectral (two-pion-exchange mass) integration of the long-range part.

The port (and, since the port is a translation of it, the code with which the constants were fitted)
integrates over mu with a fixed rule of 128 Gauss-Legendre points (64 + 64, mapped with 0.2, 0.5, 2.5 GeV
above 2 M_pi).  This script shows that this rule is not converged (some spectral functions behave like
1/sqrt(mu - 2 M_pi) at threshold), and what the deuteron energy is for finer rules.  Because the
deuteron binding energy 2.224575 MeV used in the fit is reproduced only with the 128-point rule, that
rule is kept as part of the definition of the potential.

Run:  python3 check_spectral.py > logs/check_spectral.log
"""
import time
from math import sqrt

import numpy as np

from smsnn import SMS, LongRange, radial_mesh, HBARC, MN

print("check_spectral.py", time.strftime("%Y-%m-%d %H:%M:%S"))
p, w = radial_mesh(44, 20, 1.0, 7.0, 35.0)
HB2M = HBARC**2 / MN
NAMES = [["V_C", "W_C", "-"], ["V_S", "W_S", "OPE-cd S"], ["V_T", "W_T", "OPE-cd T"], ["V_LS", "W_LS", "-"]]


def deut(S):
    V = S.block((1, 1, 0, 2, 0, 2), 0, p)
    sw = np.concatenate([np.sqrt(w) * p] * 2)
    H = V * sw[:, None] * sw[None, :]
    H = 0.5 * (H + H.T)
    H[np.diag_indices(2 * p.size)] += HB2M * np.concatenate([p**2, p**2])
    return np.linalg.eigvalsh(H)[0]


for lam in (450, 500):
    print("\nLambda = %d MeV" % lam)
    L = LongRange(lam)
    mu = np.asarray(L.P.mass_nodes) - 2 * L.m.mass_pion
    sf = L.sf
    print("  spectral functions on the first nodes above threshold: f(mu_1)/f(mu_4) (1/sqrt(mu - 2 M_pi) would give %.2f,"
          " sqrt would give %.2f):" % (sqrt(mu[3] / mu[0]), sqrt(mu[0] / mu[3])))
    print("   " + " ".join("%8.3f" % (sf[i][0] / sf[i][3]) if sf[i][3] != 0 else "       -" for i in range(len(sf))))
    q = np.array([0.05, 0.2, 0.5])
    ns = [128, 256, 512, 1024, 2048, 4096]
    F = [LongRange(lam, n_mu=n).ops(q) for n in ns]
    print("  relative change of the long-range functions on doubling the number of points (largest over q = 0.05, 0.2, 0.5 GeV):")
    print("    %-10s" % "function" + "".join("%14s" % ("%d->%d" % (a, b)) for a, b in zip(ns[:-1], ns[1:])))
    for op in range(4):
        for iso in range(2):
            if not np.any(F[0][:, op, iso]):
                continue
            row = [np.max(np.abs(F[i + 1][:, op, iso] - F[i][:, op, iso]) / np.abs(F[-1][:, op, iso])) for i in range(len(ns) - 1)]
            print("    %-10s" % NAMES[op][iso] + "".join("%14.1e" % x for x in row))
    print("  deuteron (production mesh, (hbar^2/m_N) p^2):")
    E0 = None
    for n in (128, 256, 512, 1024):
        E = deut(SMS(lam, n_mu=n))
        E0 = E if E0 is None else E0
        B = 2 * MN - 2 * sqrt(MN**2 + MN * E)
        print("    n_mu = %4d: E = %.6f MeV, B (relativistic relation) = %.6f MeV, E - E(128) = %+.3f keV" % (n, E, B, (E - E0) * 1e3),
              flush=True)
    E = deut(SMS(lam, n_mu=128, mu_f=4.0))
    print("    n_mu =  128, upper limit 4 GeV instead of 2.5 GeV: E - E(128) = %+.4f keV" % ((E - E0) * 1e3))
print("\ndone", time.strftime("%H:%M:%S"))
