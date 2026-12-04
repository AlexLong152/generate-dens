"""Fit the K = 1 entries of the downloaded 4He one-nucleon densities: rho(K=1, kappa)/rho(K=0) = (a k + b q)_kappa ?
  python -I k1_fit.py DIR"""
import os, re, sys
import numpy as np
d = sys.argv[1]
for line in open(os.path.join(d, "files.txt")):
    lam, om, th, hn, name = line.split()
    if float(lam) == 0.0 and float(om) not in (50.0, 80.0): continue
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
    def e(ms, kap, K): return rho[(idx[:, 0] == ms) & (idx[:, 3] == ms) & (idx[:, 1] == -1) & (idx[:, 4] == -1) & (idx[:, 6] == kap) & (idx[:, 7] == K)][0]
    f = e(-1, 0, 0)
    vz = e(-1, 0, 1) / f; vp = e(-1, 1, 1) / f; vm = e(-1, -1, 1) / f
    flip = max(abs(rho[(idx[:, 0] != idx[:, 3]) | (idx[:, 1] != idx[:, 4])]))
    k = omv * np.array([0.0, 1.0]); kp = omv * np.array([np.sin(thv), np.cos(thv)]); q = k - kp     # (x, z)
    vx = (vm - vp) / np.sqrt(2)
    s = ""
    if abs(np.sin(thv)) > 1e-3:
        a, b = np.linalg.solve(np.array([[k[0], q[0]], [k[1], q[1]]]), np.array([vx, vz]))
        s = "a = %9.6f  b = %9.6f" % (a, b)
    print("lam %s om %6.1f th %6.1f  F/4 %.8f  v0/omega %9.6f  v+/omega %9.6f  v-/omega %9.6f  (v+ + v-) %.1e  up-down %.1e  flip %.1e  %s" % (lam, float(om), float(th), f, vz / omv, vp / omv, vm / omv, vp + vm, abs(e(1, 0, 1) - e(-1, 0, 1)), flip, s))
