"""Point form factor F(q) of 4He from the downloaded one-nucleon density files:
F_n = 4 rho(ms = ms' = -1/2, mt = -1/2, K = 0),  F_p likewise with mt = +1/2  (the files hold F/4 per spin and charge state).

  python -I ff_from_files.py DIR  ->  DIR/ff_download.dat :  lambda_SRG  omega(MeV)  theta(deg)  q(fm^-1)  F_n  F_p  max|other K=0 offdiag, K=1|
"""
import os, re, sys
import numpy as np
d = sys.argv[1]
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
            k, v = t.split("*"); toks += [int(v)] * int(k)       # Fortran repeat count
        else:
            toks.append(int(t))
    idx = np.array(toks).reshape(n, 8)
    vals = np.array([float(x) for x in rest.split()])
    omv, thv, qv, thq = vals[:4]; rho = vals[4:4 + n]
    def pick(mt):
        m = (idx[:, 0] == -1) & (idx[:, 3] == -1) & (idx[:, 1] == mt) & (idx[:, 4] == mt) & (idx[:, 7] == 0)
        assert m.sum() == 1; return rho[m][0]
    diag = (idx[:, 0] == idx[:, 3]) & (idx[:, 1] == idx[:, 4]) & (idx[:, 7] == 0)
    out.append((float(lam), omv * 197.327, np.degrees(thv), qv, 4 * pick(-1), 4 * pick(1), np.abs(rho[~diag]).max()))
out.sort()
with open(os.path.join(d, "ff_download.dat"), "w") as f:
    f.write("# lambda_SRG omega(MeV) theta(deg) q(fm^-1) F_n F_p max|other entries|\n")
    for o in out: f.write("%5.2f %9.3f %8.2f %14.10f %14.10f %14.10f %9.2e\n" % o)
print(len(out), "files; largest |F_p - F_n| %.2e, largest other entry %.2e" % (max(abs(o[4] - o[5]) for o in out), max(o[6] for o in out)))
