"""moments_size.py PHI.bin RHO.bin [LMAXQ]: size of the moments of rho_3(q) that rhoq_moments would allocate for the
Phi_3 file (pass 1 of src/rhoq.f90 repeated), from the sector labels and the channel table of OUT_rho.bin.
Only for a nucleus with J = 1 and three active of six nucleons (spectators = channels of the same level)."""
import sys
import numpy as np

with open(sys.argv[1], "rb") as f:
    n, ns = np.fromfile(f, "<i4", 2)
    lab = np.fromfile(f, "<i4", 7 * ns).reshape(ns, 7)
with open(sys.argv[2], "rb") as f:
    hd = np.fromfile(f, "<i4", 11); np.fromfile(f, "<f8", 3)
    ch = np.fromfile(f, "<i4", 4 * hd[9]).reshape(hd[9], 4)       # twoJ, par, twoT, d
twoJ = hd[4]; lmaxq = int(sys.argv[3]) if len(sys.argv) > 3 else 2 * hd[8]
tri = lambda a, b, c: abs(a - b) <= c <= a + b and (a + b + c) % 2 == 0
npx = {}
order = np.lexsort((np.arange(ns), lab[:, 1], lab[:, 0]))
groups = {}
for k in range(ns):
    groups.setdefault((lab[k, 0], lab[k, 1]), []).append(k)
for (cs, nsq), g in groups.items():
    its = ch[cs - 1, 2]
    # distinct (n_r, l_r, 2G, ca): N_a does not enter the block or the number of moments
    u = sorted({(lab[k, 2], lab[k, 3], lab[k, 4], lab[k, 5]) for k in g})
    for nrp, lrp, gp, cap in u:
        jap = ch[cap - 1, 0]
        for nr, lr, gg, ca in u:
            ja = ch[ca - 1, 0]
            for L in range(abs(lrp - lr), min(lrp + lr, lmaxq) + 1, 2):
                for kk in range(0, twoJ + 1):
                    if not tri(gp, gg, 2 * kk): continue
                    for K in range(abs(jap - ja) // 2, (jap + ja) // 2 + 1):
                        if not tri(2 * K, 2 * L, 2 * kk): continue
                        key = (int(cap), int(ca), K, L, kk, int(its))
                        v = int((lrp + lr - L) // 2 + nrp + nr + 1)
                        if npx.get(key, 0) < v: npx[key] = v
tot = sum(int(ch[c1 - 1, 3]) * int(ch[c2 - 1, 3]) * v for (c1, c2, K, L, kk, its), v in npx.items())
print(f"N <= {hd[8]}, L <= {lmaxq}: {len(npx)} blocks, {tot} numbers, {tot * 8 / 1e9:.2f} GB allocated (before zero moments are removed)")
byL = {}
for (c1, c2, K, L, kk, its), v in npx.items():
    byL[L] = byL.get(L, 0) + int(ch[c1 - 1, 3]) * int(ch[c2 - 1, 3]) * v
print("GB up to L:", ", ".join(f"{L}: {sum(v for l, v in byL.items() if l <= L) * 8 / 1e9:.1f}" for L in sorted(byL)))
