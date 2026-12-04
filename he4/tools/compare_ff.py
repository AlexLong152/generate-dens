"""Compare the output of he4_back with the functions F(q) and S(q) extracted from the downloaded 4He densities
(DIR/so_download.dat of so_fit.py).  Rows are matched by photon energy and angle.  n: file value divided by the F(q -> 0)
of the downloaded set (evolved 1.0000827, bare 0.9991472).
  python -I compare_ff.py BACKFILE DIR"""
import sys
back, d = sys.argv[1], sys.argv[2]
dl = {}; nrm = {}
for line in open(d + "/so_download.dat"):
    if line.startswith("#"): continue
    v = [float(x) for x in line.split()]
    dl[(v[0], round(v[1], 2), round(v[2], 1))] = (v[3], v[4], v[5])
for line in open(d + "/ff_download.dat"):
    if line.startswith("#"): continue
    v = [float(x) for x in line.split()]
    if v[3] < 0.01: nrm[v[0]] = max(nrm.get(v[0], 0.0), v[4]) if v[3] > 0 else v[4]
nb = nrm.get(0.0, 1.0); ns = nrm.get(1.88, 1.0)
print("norms of the downloaded sets: bare %.7f, evolved %.7f" % (nb, ns))
print("  E(MeV) theta     q     | evolved: F ours   F file     diff    diff n    S ours      S file      diff  |"
      " bare: F file   F back3N  diff     diff n   F back2N diff n    S file      S back3N    diff      S back2N")
for line in open(back):
    if line.startswith("#"): continue
    v = [float(x) for x in line.split()]
    q, fl, fb3, fb2, e, a, sl, sb3, sb2 = v[:9]
    if e < 0: continue
    s = dl.get((1.88, round(e, 2), round(a, 1))); b0 = dl.get((0.0, round(e, 2), round(a, 1)))
    t = "%8.2f %5.1f %8.5f |" % (e, a, q)
    t += (" %.7f %.7f %9.2e %9.2e %11.4e %11.4e %9.2e |" % (fl, s[1], fl - s[1], fl - s[1] / ns, sl, s[2], sl - s[2])) if s else " " * 73 + "|"
    if b0: t += " %.7f %.7f %9.2e %9.2e %.7f %9.2e %11.4e %11.4e %9.2e %11.4e" % (b0[1], fb3, fb3 - b0[1], fb3 - b0[1] / nb, fb2, fb2 - b0[1] / nb, b0[2], sb3, sb3 - b0[2], sb2)
    print(t)
