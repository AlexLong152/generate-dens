"""Are the K = 1 entries of the downloaded 4He one-nucleon densities fixed by the K = 0 entry (the form factor)?
For a spin-0 nucleus <p_3> = (-k/A - (A-1)/(2A) q) F: test rho(K=1, kappa)/rho(K=0) against this vector.
  python -I k1_check.py DIR"""
import os, re, sys
import numpy as np
d = sys.argv[1]; worst = 0.0; rows = []
for line in open(os.path.join(d, "files.txt")):
    lam, om, th, hn, name = line.split()
    txt = open(os.path.join(d, name)).read()
    n = int(re.search(r"maxrho1bindex\s*=\s*(\d+)", txt, re.I).group(1))
    body = txt[txt.lower().index("&book1ndata"):]
    ints, rest = body.split("/", 1)
    toks = []
    for t in re.split(r"[,\s]+", ints.split("=", 1)[1].strip()):
        if not t: continue
        if "*" in t:
            k, v = t.split("*"); toks += [int(v)] * int(k)
        else:
            toks.append(int(t))
    idx = np.array(toks).reshape(n, 8)
    vals = np.array([float(x) for x in rest.split()])
    omv, thv, qv, thq = vals[:4]; rho = vals[4:4 + n]
    f = rho[(idx[:, 0] == -1) & (idx[:, 3] == -1) & (idx[:, 1] == -1) & (idx[:, 4] == -1) & (idx[:, 7] == 0)][0]
    k = omv * np.array([0.0, 0.0, 1.0]); kp = omv * np.array([np.sin(thv), 0.0, np.cos(thv)]); q = k - kp
    p = -k / 4 - 3.0 / 8.0 * q
    sph = {0: p[2], 1: -p[0] / np.sqrt(2), -1: p[0] / np.sqrt(2)}
    dev = 0.0; offd = 0.0
    for i in range(n):
        ms, mt, bm, msp, mtp, bmp, kap, K = idx[i]
        exp = 0.0
        if ms == msp and mt == mtp:
            exp = f if K == 0 else f * sph[kap]
        dev = max(dev, abs(rho[i] - exp))
    rows.append((float(lam), float(om), float(th), qv, thq, abs(q[0]**2 + q[2]**2 - qv**2), dev / abs(rho).max()))
    worst = max(worst, dev / abs(rho).max())
print("files", len(rows), " largest deviation of an entry from the rule, relative to the largest entry: %.2e" % worst)
for r in rows[::9]: print("  lam %.2f  omega %7.2f  theta %6.1f  q %.6f  thetaq %.6f  |q^2 - (k-k')^2| %.1e  dev %.1e" % r)
