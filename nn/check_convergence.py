"""
check_convergence.py -- convergence of the potential tables with respect to the internal settings of
smsnn.SMS, on the production mesh radial_mesh(44, 20, 1, 7, 35) (64 points up to 35 fm^-1), all blocks
with j <= 6 (np for t = 0; np and pp for t = 1; nn has the long-range part of pp).

Settings varied: n_ang (Gauss-Legendre points of the integration over the momentum transfer),
n_spl (points of the spline of the long-range functions in q; 0 = functions evaluated directly),
n_j (inner integration of the port's spectral functions), n_mu / mu_f (spectral integration).

For every variant: largest difference to the default tables, relative to the largest element of the
block, (i) over the whole block and (ii) restricted to p, p' > 7 fm^-1 relative to the largest element
in that region; deuteron energy on the production mesh and on a dense mesh (0..48 fm^-1, 216 points).
Symmetry: tables computed without the mirror (both triangles independently).

Run:  python3 check_convergence.py > logs/check_convergence.log
"""
import json
import time

import numpy as np

import nnscatt
from smsnn import SMS, channel_list, block_name, radial_mesh, HBARC, MN, MT_NAME

print("check_convergence.py", time.strftime("%Y-%m-%d %H:%M:%S"))
p, w = radial_mesh(44, 20, 1.0, 7.0, 35.0)
N = p.size
hi = p > 7.0
HB2M = HBARC**2 / MN
LECS = json.load(open("ppnn_lecs.json"))
pd_, wd_ = nnscatt.panel_mesh(nnscatt.DEFAULT_EDGES, 24)


def deut(V, pp, ww):
    n = pp.size
    sw = np.concatenate([np.sqrt(ww) * pp] * 2)
    H = V * sw[:, None] * sw[None, :]
    H = 0.5 * (H + H.T)
    H[np.diag_indices(2 * n)] += HB2M * np.concatenate([pp**2, pp**2])
    return np.linalg.eigvalsh(H)[0]


def tables(S, mirror=True):
    pg = p * S.hbarc * 1e-3
    M = S.moments(pg) if mirror else S.moments(pg, pg.copy())
    out = {}
    for blk in channel_list(6):
        for mt in ((0,) if blk[2] == 0 else (0, 1)):
            out[blk + (mt,)] = S.block(blk, mt, p, M=M)
    return out


def compare(T, T0):
    worst = (0.0, None)
    worst_hi = (0.0, None)
    per_j = np.zeros(7)
    for key, V in T.items():
        V0 = T0[key]
        nc = key[3]
        d = np.abs(V - V0)
        r = d.max() / np.abs(V0).max()
        m = np.tile(hi, nc)
        sub = np.ix_(m, m)
        rh = d[sub].max() / np.abs(V0[sub]).max()
        per_j[key[0]] = max(per_j[key[0]], r)
        if r > worst[0]:
            worst = (r, key)
        if rh > worst_hi[0]:
            worst_hi = (rh, key)
    return worst, worst_hi, per_j


def name(key):
    return block_name(*key[:6]) + " " + MT_NAME[key[6]]


for lam in (450, 500):
    iso = {k: (LECS[str(lam)]["default"]["Ct_" + k], LECS[str(lam)]["default"]["C_ppnn"]) for k in ("pp", "nn")}
    print("\n" + "=" * 118)
    print("Lambda = %d MeV; mesh: %d points, %d of them above 7 fm^-1" % (lam, N, hi.sum()))
    t0 = time.time()
    S0 = SMS(lam, iso1s0=iso)
    T0 = tables(S0)
    E0 = deut(T0[(1, 1, 0, 2, 0, 2, 0)], p, w)
    E0d = deut(S0.block((1, 1, 0, 2, 0, 2), 0, pd_), pd_, wd_)
    print("default (n_ang=96, n_spl=12000, n_j=64, n_mu=128, mu_f=2.5): E_d = %.7f MeV on the production mesh, "
          "%.7f MeV on the dense mesh   (%.0f s)" % (E0, E0d, time.time() - t0))

    # symmetry
    Tn = tables(S0, mirror=False)
    asym = max(np.abs(V - V.T).max() / np.abs(V).max() for V in Tn.values())
    dm = max(np.abs(Tn[k] - T0[k]).max() / np.abs(T0[k]).max() for k in T0)
    print("symmetry: both triangles computed independently: max|V - V^T|/max|V| = %.1e over all blocks; "
          "difference to the mirrored tables %.1e" % (asym, dm))
    # smallest elements: relative accuracy where the potential is tiny is not claimed; show the scale
    print("\n%-34s %-26s %-26s %12s %12s   %s" % ("variant", "max rel. diff (block)", "p,p' > 7 fm^-1 (block)", "dE_d prod.",
                                                 "dE_d dense", "max rel. diff for j = 0..6"))
    variants = [("n_ang = 64", dict(n_ang=64)), ("n_ang = 128", dict(n_ang=128)), ("n_ang = 192", dict(n_ang=192)),
                ("n_spl = 6000", dict(n_spl=6000)), ("n_spl = 24000", dict(n_spl=24000)),
                ("n_spl = 0 (no spline)", dict(n_spl=0)),
                ("n_ang = 192, no spline", dict(n_ang=192, n_spl=0)),
                ("n_j = 128", dict(n_j=128)),
                ("n_mu = 256 (spectral)", dict(n_mu=256)), ("n_mu = 512 (spectral)", dict(n_mu=512)),
                ("mu_f = 4 (spectral)", dict(mu_f=4.0))]
    for tag, kw in variants:
        t0 = time.time()
        S = SMS(lam, iso1s0=iso, **kw)
        T = tables(S)
        worst, worst_hi, per_j = compare(T, T0)
        E = deut(T[(1, 1, 0, 2, 0, 2, 0)], p, w)
        Ed = deut(S.block((1, 1, 0, 2, 0, 2), 0, pd_), pd_, wd_)
        print("%-34s %8.1e %-17s %8.1e %-17s %+9.2f eV %+9.2f eV   %s   (%.0f s)" % (
            tag, worst[0], "(" + name(worst[1]) + ")", worst_hi[0], "(" + name(worst_hi[1]) + ")", (E - E0) * 1e6,
            (Ed - E0d) * 1e6, " ".join("%.0e" % x for x in per_j), time.time() - t0), flush=True)
print("\ndone", time.strftime("%H:%M:%S"))
