"""Exact relations between clusters of n and A - n nucleons: R_(A-n) - R = -(n/(A-n)) (R_n - R), so for the operator
   exp(i q.(R_c - R)) x 1 (identity on the internal state, K = 0) and every rank k:
     G_k^(A-n)(q) = (-1)^k G_k^(n)(n q/(A-n)),   G_k^(n)(q) = sum_a J_a^ sum_Ts R^{0 k k}_{Ts}(a, a; q).
   check_rhoq_pairs.py PREFIX   (files PREFIX_rhoq_n<n>.bin, n = 1 .. A-1)"""
import sys, glob
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from read_rhoq import read_rhoq, evaluate

pre = sys.argv[1]
fs = {int(f.split("_n")[-1][:-4]): read_rhoq(f) for f in glob.glob(pre + "_rhoq_n*.bin")}
A = next(iter(fs.values()))["A"]; twoJ = next(iter(fs.values()))["twoJ"]


def G(r, k, q):
    g = 0.0
    for key in r["blocks"]:
        cb, ck, K, L, kk, ts = key
        if cb == ck and K == 0 and L == k and kk == k:
            g += np.sqrt(r["chans"][cb - 1][0] + 1) * np.trace(evaluate(r, key, q))
    return g


worst = 0.0
for n in sorted(fs):
    m = A - n
    if m <= n or m not in fs: continue
    for k in range(0, twoJ + 1):
        for q in (0.3, 1.0, 2.0, 3.5):
            a, b = G(fs[m], k, q), (-1) ** k * G(fs[n], k, n * q / m)
            worst = max(worst, abs(a - b))
            print(f"n = {n}, A-n = {m}, k = {k}, q = {q}: G^(A-n) = {a: .12e}, (-1)^k G^(n)(n q/(A-n)) = {b: .12e}")
print(f"largest difference {worst:.1e}")
