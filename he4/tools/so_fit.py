"""Structure of the downloaded 4He one-nucleon densities (32 entries):
  K = 0:  delta delta F/4
  K = 1:  delta delta (F/4) v_kappa,  v = -k/4 - (3/8) q,  q = k - k'   (convective)
        + c (-i/8) St sum_{mu c nu} <a|sigma_mu|b> e_kappa(c) eps(mu c nu) qhat_nu   (spin-orbit), St = <(j_1(q r)/r) sigma.l>
Fit St for each file and both assignments (a, b) = (ms, ms') and (ms', ms); print residuals.
  python -I so_fit.py DIR  ->  DIR/so_download.dat"""
import os, re, sys
import numpy as np
d = sys.argv[1]
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
eps = np.zeros((3, 3, 3)); eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1; eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
ek = {0: np.array([0, 0, 1], complex), 1: -np.array([1, 1j, 0]) / np.sqrt(2), -1: np.array([1, -1j, 0]) / np.sqrt(2)}
out = []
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
    if qv < 1e-6: continue
    qh = q / np.linalg.norm(q); v = -k / 4 - 0.375 * q
    res = {}
    for order in (0, 1):
        conv = np.zeros(n); pat = np.zeros(n, complex)
        for i in range(n):
            ms, mt, bm, msp, mtp, bmp, kap, K = idx[i]
            if mt != mtp: continue
            if K == 0:
                conv[i] = f * (ms == msp)
            else:
                conv[i] = f * (ms == msp) * np.real(np.dot(ek[kap], v))
                a, b = ((ms, msp) if order == 0 else (msp, ms))
                ia = (1 - a) // 2; ib = (1 - b) // 2          # index 0: spin up
                s = 0
                for mu in range(3):
                    for c in range(3):
                        for nu in range(3):
                            s += sig[mu][ia, ib] * ek[kap][c] * eps[mu, c, nu] * qh[nu]
                pat[i] = -1j / 8 * s
        r = rho - conv
        st = np.real(np.vdot(pat, r) / np.vdot(pat, pat))
        res[order] = (st, abs(r - st * pat).max(), abs(pat.imag).max())
    out.append((float(lam), float(om), float(th), qv, f * 4) + res[0] + res[1])
with open(os.path.join(d, "so_download.dat"), "w") as fo:
    fo.write("# lambda omega theta q F  St(order 0) residual max|Im pattern|  St(order 1) residual max|Im pattern|\n")
    for o in out: fo.write("%5.2f %8.3f %7.2f %12.8f %13.10f  %13.6e %9.2e %8.1e  %13.6e %9.2e %8.1e\n" % o)
for o in out:
    if o[0] == 1.88 or o[1] in (50.0, 80.0): print("%5.2f %8.3f %7.2f %12.8f %13.10f  %13.6e %9.2e %8.1e  %13.6e %9.2e %8.1e" % o)
