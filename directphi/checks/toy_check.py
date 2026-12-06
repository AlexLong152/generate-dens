"""Toy check of the algebra behind 'solve for the amplitude Phi_3 instead of the wave function'.

Six fermions in d single-particle states, Hamiltonian H = sum over the 20 triples of a three-body operator h.
V  = (antisymmetric states of particles 1,2,3) x (antisymmetric states of particles 4,5,6)   [the basis of Phi_3]
X  = sum of the 9 transpositions that exchange a particle of the first triple with one of the second, on V
Claims tested:
  1. X has the eigenvalues -9, -3, 1, 3 only; the eigenspace -9 is the space of fully antisymmetric states.
  2. A = -(X+3)(X-1)(X-3)/720 is the projector on that space.
  3. The spectrum of 20 A (h x 1) A on that space is the spectrum of H in the six-fermion space.
"""
import itertools, sys
import numpy as np
import scipy.sparse as sp

d = int(sys.argv[1]) if len(sys.argv) > 1 else 7
rng = np.random.default_rng(1)

def sign(p):
    p = list(p); s = 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s

perms3 = [(p, sign(p)) for p in itertools.permutations(range(3))]
sub3 = list(itertools.combinations(range(d), 3)); n3 = len(sub3)
pw = d ** np.arange(5, -1, -1)                      # flat index of (i1..i6)

# embedding of V in the space of six distinguishable particles
rows, cols, vals = [], [], []
for ia, a in enumerate(sub3):
    for ib, b in enumerate(sub3):
        r = ia * n3 + ib
        for p, sp_ in perms3:
            for q, sq in perms3:
                idx = [a[p[0]], a[p[1]], a[p[2]], b[q[0]], b[q[1]], b[q[2]]]
                rows.append(r); cols.append(int(np.dot(idx, pw))); vals.append(sp_ * sq / 6.0)
M = sp.csr_matrix((vals, (rows, cols)), shape=(n3 * n3, d ** 6))

# transposition (3 4): swap tensor axes 2 and 3
allidx = np.arange(d ** 6).reshape((d,) * 6)
P34 = sp.csr_matrix((np.ones(d ** 6), (np.arange(d ** 6), allidx.swapaxes(2, 3).ravel())), shape=(d ** 6, d ** 6))
X = 9.0 * (M @ P34 @ M.T).toarray()
print("d =", d, " dim V =", n3 * n3, " |X - X^T| =", abs(X - X.T).max())
ev = np.linalg.eigvalsh(X)
vals_, counts = np.unique(np.round(ev, 8), return_counts=True)
print("eigenvalues of X:", dict(zip(vals_.tolist(), counts.tolist())))

I = np.eye(n3 * n3)
A = -(X + 3 * I) @ (X - I) @ (X - 3 * I) / 720.0
from math import comb
print("|A^2 - A| =", abs(A @ A - A).max(), " trace A =", round(np.trace(A), 8), " C(d,6) =", comb(d, 6))

# three-body operator on the antisymmetric three-particle states, and 20 A (h x 1) A
h = rng.standard_normal((n3, n3)); h = (h + h.T) / 2
w, U = np.linalg.eigh(A); U = U[:, w > 0.5]
Enew = np.linalg.eigvalsh(20.0 * U.T @ np.kron(h, np.eye(n3)) @ U)

# exact: H = sum over all 20 triples, in the six-fermion space
rows, cols, vals = [], [], []
for ia, a in enumerate(sub3):
    for p, sp_ in perms3:
        rows.append(ia); cols.append(a[p[0]] * d * d + a[p[1]] * d + a[p[2]]); vals.append(sp_ / np.sqrt(6.0))
M3 = sp.csr_matrix((vals, (rows, cols)), shape=(n3, d ** 3)).toarray()
h3 = (M3.T @ h @ M3).reshape((d,) * 6)               # h(i'j'k'; ijk)
sub6 = list(itertools.combinations(range(d), 6))
perms6 = [(p, sign(p)) for p in itertools.permutations(range(6))]
states = []
for s in sub6:
    t = np.zeros((d,) * 6)
    for p, sg in perms6:
        t[tuple(s[i] for i in p)] = sg / np.sqrt(720.0)
    states.append(t)
H = np.zeros((len(sub6), len(sub6)))
for T in itertools.combinations(range(6), 3):
    for j, t in enumerate(states):
        ht = np.tensordot(h3, t, axes=([3, 4, 5], list(T)))      # new axes first
        ht = np.moveaxis(ht, [0, 1, 2], list(T))
        for i, u in enumerate(states):
            H[i, j] += np.vdot(u, ht)
Eex = np.linalg.eigvalsh(H)
print("exact  :", np.round(Eex, 10))
print("new    :", np.round(Enew, 10))
print("largest difference:", abs(Eex - Enew).max())
