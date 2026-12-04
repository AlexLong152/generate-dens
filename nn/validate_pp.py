"""
validate_pp.py -- pp phase shifts with respect to Coulomb functions (V_C1 = alpha'/r, method of Vincent
and Phatak) for the default set of the refitted 1S0 constants, against App. D of arXiv:1711.08821
(Lambda = 450 MeV).  All waves other than 1S0 contain no refitted constant: they test the one-pion
exchange with the neutral pion only, the np contact constants and the Coulomb treatment.

Run:  python3 validate_pp.py > logs/validate_pp.log
"""
import json
import time

import numpy as np

import paper_tables as PT
from nnscatt import ScattCoulomb
from smsnn import SMS

print("validate_pp.py", time.strftime("%Y-%m-%d %H:%M:%S"))
LECS = json.load(open("ppnn_lecs.json"))
UNC = {"1S0": (0, 0, 1, 1, 0, -1), "3P0": (0, 1, 1, 1, 1, -1), "3P1": (1, 1, 1, 1, 1, -1), "1D2": (2, 0, 1, 1, 2, -1),
       "3F3": (3, 1, 1, 1, 3, -1)}
COU = {("3P2", "3F2", "E2"): (2, 1, 1, 2, 1, 3), ("3F4", "3H4", "E4"): (4, 1, 1, 2, 3, 5)}
ORDER = ["1S0", "3P0", "3P1", "3P2", "E2", "3F2", "1D2", "3F3", "3F4", "E4", "3H4"]
KW = dict(R=20.0, npan=16)

for lam in (450, 500):
    t0 = time.time()
    d = LECS[str(lam)]["default"]
    S = SMS(lam, iso1s0={"pp": (d["Ct_pp"], d["C_ppnn"]), "nn": (d["Ct_nn"], d["C_ppnn"])})
    print("\n" + "=" * 100)
    print("Lambda = %d MeV, pp, default set: Ct_pp = %.8f, C_pp,nn = %.7f; matching radius %.0f fm" % (lam, d["Ct_pp"], d["C_ppnn"], KW["R"]))
    res = {}
    for n, b in UNC.items():
        sc = ScattCoulomb(S, b, **KW)
        res[n] = [sc.phases(E) for E in PT.ELAB]
    for (nm, npl, ne), b in COU.items():
        sc = ScattCoulomb(S, b, **KW)
        out = [sc.phases(E) for E in PT.ELAB]
        res[nm], res[npl], res[ne] = [o[0] for o in out], [o[1] for o in out], [o[2] for o in out]
    # dependence on the matching radius for one P wave
    sc = ScattCoulomb(S, UNC["3P0"], R=12.0, npan=16)
    r12 = [sc.phases(E) for E in PT.ELAB]
    print("pp phase shifts and mixing angles (degrees), E_lab in MeV" + ("; second line: paper, App. D" if lam == 450 else
                                                                        "  (no table in the paper for this cutoff)"))
    print("  %-5s" % "" + "".join("%9d" % E for E in PT.ELAB))
    maxdev = {}
    for n in ORDER:
        print("  %-5s" % n + "".join("%9.3f" % v for v in res[n]))
        if lam == 450 and n in PT.PP450:
            print("  %-5s" % "" + "".join("%9.2f" % v for v in PT.PP450[n]))
            dev = np.array(res[n]) - np.array(PT.PP450[n])
            maxdev[n] = (np.max(np.abs(dev[:8])), np.max(np.abs(dev)))
    print("  3P0 with matching radius 12 fm: largest change %.1e deg" % np.max(np.abs(np.array(r12) - np.array(res["3P0"]))))
    if lam == 450:
        print("  largest |this work - paper| (degrees) up to 200 MeV / up to 300 MeV (paper values are rounded to 0.01):")
        for n in ORDER:
            if n in maxdev:
                print("    %-4s %.4f / %.4f" % (n, *maxdev[n]))
        print("  overall: %.4f / %.4f" % (max(v[0] for v in maxdev.values()), max(v[1] for v in maxdev.values())))
    print("  (time %.0f s)" % (time.time() - t0), flush=True)
print("\ndone", time.strftime("%H:%M:%S"))
