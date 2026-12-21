"""Jacobi oscillator states of clusters on a binary tree, and the operations that connect two trees.

A cluster of m nucleons is a set of orthonormal states, labelled by (2J, 2T, N) and an index; N is the number of
oscillator quanta of its internal motion, the parity is (-1)^N.  Two clusters x, y form the product states

    | (x y): [(J_x J_y) S, l] J, (T_x T_y) T, n >

with the oscillator state (n l) of the dimensionless momentum of x in the c.m. frame of x + y,

    pi_xy = (m_y k_x - m_x k_y) / (m_x + m_y) * b * sqrt((m_x + m_y) / (m_x m_y)),

in the functions of ../hobasis/src/ho_lib.f90 (Y_lm of the momentum direction, no factors i^l, R_nl positive at
small argument).  A tree is a nested product; a vector is a set of sectors, one array per set of labels.

Three operations change the tree and leave the state as it is:
    reassoc   ((x y) z) <-> (x (y z)): one rotation of two oscillators and a recoupling
    flip      (x y) -> (y x): a phase
    expand / contract   an antisymmetric cluster <-> the product of its two halves (its table B)
The exchange of nucleons between clusters is a relabelling of the leaves followed by these operations.

All angular momenta in the arguments and labels are twice their value.
"""
import math
from functools import lru_cache

import numpy as np
from scipy.linalg import expm

# --------------------------------------------------------------------------------------------- angular momentum
_LF = [0.0]


def lfac(n):
    """ln n!"""
    while len(_LF) <= n:
        _LF.append(_LF[-1] + math.log(len(_LF)))
    return _LF[n]


def tri(a, b, c):
    """triangle condition"""
    return abs(a - b) <= c <= a + b and (a + b + c) % 2 == 0


def phase(k):
    """(-1)^k"""
    return -1.0 if k & 1 else 1.0


def hat(a):
    """sqrt(2 j + 1)"""
    return math.sqrt(a + 1.0)


def _ldelta(a, b, c):
    """logarithm of the square of the triangle coefficient Delta(a b c)"""
    return lfac((a + b - c) // 2) + lfac((a - b + c) // 2) + lfac((-a + b + c) // 2) - lfac((a + b + c) // 2 + 1)


@lru_cache(maxsize=None)
def sixj(a, b, c, d, e, f):
    """6j symbol {a b c; d e f}"""
    if not (tri(a, b, c) and tri(a, e, f) and tri(d, b, f) and tri(d, e, c)):
        return 0.0
    pre = 0.5 * (_ldelta(a, b, c) + _ldelta(a, e, f) + _ldelta(d, b, f) + _ldelta(d, e, c))
    k1 = max(a + b + c, a + e + f, d + b + f, d + e + c) // 2
    k2 = min(a + b + d + e, b + c + e + f, a + c + d + f) // 2
    s = 0.0
    for k in range(k1, k2 + 1):
        s += phase(k) * math.exp(pre + lfac(k + 1) - lfac(k - (a + b + c) // 2) - lfac(k - (a + e + f) // 2)
                                 - lfac(k - (d + b + f) // 2) - lfac(k - (d + e + c) // 2)
                                 - lfac((a + b + d + e) // 2 - k) - lfac((b + c + e + f) // 2 - k)
                                 - lfac((a + c + d + f) // 2 - k))
    return s


def cgc(j1, m1, j2, m2, j, m):
    """Clebsch-Gordan coefficient <j1 m1 j2 m2 | j m> (used by the checks only)"""
    if m1 + m2 != m or not tri(j1, j2, j) or abs(m1) > j1 or abs(m2) > j2 or abs(m) > j:
        return 0.0
    if (j1 + m1) % 2 or (j2 + m2) % 2 or (j + m) % 2:
        return 0.0
    pre = 0.5 * (math.log(j + 1.0) + _ldelta(j1, j2, j) + lfac((j + m) // 2) + lfac((j - m) // 2)
                 + lfac((j1 - m1) // 2) + lfac((j1 + m1) // 2) + lfac((j2 - m2) // 2) + lfac((j2 + m2) // 2))
    k1 = max(0, (j2 - j - m1) // 2, (j1 - j + m2) // 2)
    k2 = min((j1 + j2 - j) // 2, (j1 - m1) // 2, (j2 + m2) // 2)
    s = 0.0
    for k in range(k1, k2 + 1):
        s += phase(k) * math.exp(pre - lfac(k) - lfac((j1 + j2 - j) // 2 - k) - lfac((j1 - m1) // 2 - k)
                                 - lfac((j2 + m2) // 2 - k) - lfac((j - j2 + m1) // 2 + k)
                                 - lfac((j - j1 - m2) // 2 + k))
    return s


def rec3(j1, j2, j12, j3, j, j23):
    """< (j1 j2) j12, j3; j | j1, (j2 j3) j23; j >"""
    return phase((j1 + j2 + j3 + j) // 2) * hat(j12) * hat(j23) * sixj(j1, j2, j12, j3, j, j23)


def rec_swap(a, b, e, c, f, g):
    """< (a b) e, c; f | (a c) g, b; f >"""
    return phase((b + c + e + g) // 2) * hat(e) * hat(g) * sixj(a, b, e, f, c, g)


# --------------------------------------------------------------------------------- rotation of two oscillators
@lru_cache(maxsize=None)
def twoblock(E, L):
    """states (n1, l1, n2, l2) with 2 n1 + l1 + 2 n2 + l2 = E, coupled (l1 l2) L"""
    st = []
    for l1 in range(E + 1):
        for l2 in range(abs(l1 - L), min(l1 + L, E - l1) + 1):
            if (E - l1 - l2) % 2:
                continue
            for n1 in range((E - l1 - l2) // 2 + 1):
                st.append((n1, l1, (E - l1 - l2) // 2 - n1, l2))
    return tuple(st)


def _redx(np_, lp, n, l):
    """< n' l' || x || n l > of the dimensionless momentum (ho_lib)"""
    if lp == l + 1:
        if np_ == n:
            return math.sqrt(l + 1.0) * math.sqrt(n + l + 1.5)
        if np_ == n - 1:
            return -math.sqrt(l + 1.0) * math.sqrt(float(n))
    elif lp == l - 1:
        if np_ == n:
            return -math.sqrt(float(l)) * math.sqrt(n + l + 0.5)
        if np_ == n + 1:
            return math.sqrt(float(l)) * math.sqrt(n + 1.0)
    return 0.0


@lru_cache(maxsize=None)
def generator(E, L):
    """G = pi_1.grad_2 - pi_2.grad_1 in the block (E, L): f(R(theta) pi) = exp(theta G) f(pi),
    R(theta) = ((cos, -sin), (sin, cos))"""
    st = twoblock(E, L)
    idx = {s: i for i, s in enumerate(st)}
    g = np.zeros((len(st), len(st)))
    for i, (n1, l1, n2, l2) in enumerate(st):
        for l1f in (l1 - 1, l1 + 1):
            e1 = 2 * n1 + l1 + 1 - l1f
            if l1f < 0 or e1 < 0 or e1 % 2:
                continue
            for l2f in (l2 - 1, l2 + 1):
                e2 = 2 * n2 + l2 - 1 - l2f
                if l2f < 0 or e2 < 0 or e2 % 2:
                    continue
                f = idx.get((e1 // 2, l1f, e2 // 2, l2f))
                if f is None:
                    continue
                g[f, i] = (2.0 * phase(l1 + l2f + L) * sixj(2 * l1f, 2 * l2f, 2 * L, 2 * l2, 2 * l1, 2)
                           * _redx(e1 // 2, l1f, n1, l1) * _redx(e2 // 2, l2f, n2, l2))
    return g - g.T


@lru_cache(maxsize=None)
def reassoc_orbital(E, L, masses):
    """Coefficients of ((x y) z) in (x (y z)) for the two oscillators, block (E, L): c' = M c.

    Old momenta pi_1 = pi_xy, pi_2 = pi_(xy)z; new pi_1' = pi_yz, pi_2' = pi_x(yz):
        pi_1' = -cos(b) pi_1 + sin(b) pi_2,   pi_2' = sin(b) pi_1 + cos(b) pi_2,
        cos(b) = sqrt(m_x m_z / ((m_x + m_y)(m_y + m_z))),  sin(b) = sqrt(m_y M / ((m_x + m_y)(m_y + m_z))),
    a rotation by -b after the reflection of pi_1, so that M = exp(b G) diag((-1)^l1)."""
    mx, my, mz = masses
    den = float((mx + my) * (my + mz))
    beta = math.atan2(math.sqrt(my * (mx + my + mz) / den), math.sqrt(mx * mz / den))
    st = twoblock(E, L)
    return expm(beta * generator(E, L)) * np.array([phase(s[1]) for s in st])[None, :]


# ------------------------------------------------------------------------------------------ recoupling blocks
@lru_cache(maxsize=None)
def so_block(jx, jy, jz, J, E, masses):
    """Spin-orbit part of the reassociation for clusters with the spins jx, jy, jz, total J, E quanta in the two
    relative motions.  -> (old, new, M) with the labels
        old (S_xy, n1, l1, J_xy, S, n2, l2):   { [ ((J_x J_y) S_xy, l1) J_xy, J_z ] S, l2 } J
        new (S_yz, n1, l1, J_yz, S, n2, l2):   { [ J_x, ((J_y J_z) S_yz, l1) J_yz ] S, l2 } J
    as dictionaries label -> index, and c_new = M c_old."""
    old, new, mid1, mid2 = {}, {}, {}, {}
    for sxy in range(abs(jx - jy), jx + jy + 1, 2):
        for sig in range(abs(sxy - jz), sxy + jz + 1, 2):
            for l1 in range(E + 1):
                for l2 in range((E - l1) % 2, E - l1 + 1, 2):
                    for lam in range(abs(l1 - l2), l1 + l2 + 1):
                        if not tri(sig, 2 * lam, J):
                            continue
                        for n1 in range((E - l1 - l2) // 2 + 1):
                            mid1[(sxy, sig, lam, n1, l1, (E - l1 - l2) // 2 - n1, l2)] = len(mid1)
        for l1 in range(E + 1):
            for jxy in range(abs(sxy - 2 * l1), sxy + 2 * l1 + 1, 2):
                for s in range(abs(jxy - jz), jxy + jz + 1, 2):
                    for l2 in range((E - l1) % 2, E - l1 + 1, 2):
                        if not tri(s, 2 * l2, J):
                            continue
                        for n1 in range((E - l1 - l2) // 2 + 1):
                            old[(sxy, n1, l1, jxy, s, (E - l1 - l2) // 2 - n1, l2)] = len(old)
    for syz in range(abs(jy - jz), jy + jz + 1, 2):
        for sig in range(abs(jx - syz), jx + syz + 1, 2):
            for l1 in range(E + 1):
                for l2 in range((E - l1) % 2, E - l1 + 1, 2):
                    for lam in range(abs(l1 - l2), l1 + l2 + 1):
                        if not tri(sig, 2 * lam, J):
                            continue
                        for n1 in range((E - l1 - l2) // 2 + 1):
                            mid2[(syz, sig, lam, n1, l1, (E - l1 - l2) // 2 - n1, l2)] = len(mid2)
        for l1 in range(E + 1):
            for jyz in range(abs(syz - 2 * l1), syz + 2 * l1 + 1, 2):
                for s in range(abs(jx - jyz), jx + jyz + 1, 2):
                    for l2 in range((E - l1) % 2, E - l1 + 1, 2):
                        if not tri(s, 2 * l2, J):
                            continue
                        for n1 in range((E - l1 - l2) // 2 + 1):
                            new[(syz, n1, l1, jyz, s, (E - l1 - l2) // 2 - n1, l2)] = len(new)
    a1 = np.zeros((len(mid1), len(old)))
    for (sxy, n1, l1, jxy, s, n2, l2), i in old.items():
        for sig in range(abs(sxy - jz), sxy + jz + 1, 2):
            c1 = rec_swap(sxy, 2 * l1, jxy, jz, s, sig)
            if c1 == 0.0:
                continue
            for lam in range(abs(l1 - l2), l1 + l2 + 1):
                k = mid1.get((sxy, sig, lam, n1, l1, n2, l2))
                if k is not None:
                    a1[k, i] = c1 * rec3(sig, 2 * l1, s, 2 * l2, J, 2 * lam)
    a3 = np.zeros((len(new), len(mid2)))
    for (syz, n1, l1, jyz, s, n2, l2), i in new.items():
        for sig in range(abs(jx - syz), jx + syz + 1, 2):
            c5 = rec3(jx, syz, sig, 2 * l1, s, jyz)
            if c5 == 0.0:
                continue
            for lam in range(abs(l1 - l2), l1 + l2 + 1):
                k = mid2.get((syz, sig, lam, n1, l1, n2, l2))
                if k is not None:
                    a3[i, k] = c5 * rec3(sig, 2 * l1, s, 2 * l2, J, 2 * lam)
    a2 = np.zeros((len(mid2), len(mid1)))
    by1, by2 = {}, {}
    for (sxy, sig, lam, n1, l1, n2, l2), k in mid1.items():
        by1.setdefault((sxy, sig, lam), {})[(n1, l1, n2, l2)] = k
    for (syz, sig, lam, n1, l1, n2, l2), k in mid2.items():
        by2.setdefault((syz, sig, lam), {})[(n1, l1, n2, l2)] = k
    for (sxy, sig, lam), d1 in by1.items():
        st = twoblock(E, lam)
        rot = reassoc_orbital(E, lam, masses)
        i1 = np.array([d1[s] for s in st])
        for (syz, sig2, lam2), d2 in by2.items():
            if sig2 != sig or lam2 != lam:
                continue
            c3 = rec3(jx, jy, sxy, jz, sig, syz)
            if c3 == 0.0:
                continue
            i2 = np.array([d2[s] for s in st])
            a2[np.ix_(i2, i1)] = c3 * rot
    return old, new, a3 @ a2 @ a1


@lru_cache(maxsize=None)
def iso_block(tx, ty, tz, T):
    """Isospin part: [(T_x T_y) T_xy, T_z] T -> [T_x, (T_y T_z) T_yz] T.  -> (old, new, M)"""
    old = {t: i for i, t in enumerate(t for t in range(abs(tx - ty), tx + ty + 1, 2) if tri(t, tz, T))}
    new = {t: i for i, t in enumerate(t for t in range(abs(ty - tz), ty + tz + 1, 2) if tri(tx, t, T))}
    m = np.zeros((len(new), len(old)))
    for a, i in old.items():
        for b, k in new.items():
            m[k, i] = rec3(tx, ty, a, tz, T, b)
    return old, new, m


# ------------------------------------------------------------------------------------------------- clusters
class Basis:
    """Orthonormal states of a cluster of m nucleons.

    dims[(2J, 2T, N)] = number of states.  For an antisymmetric cluster made of two halves (child = (c1, c2)):
    B[(2J, 2T, N)] = list of (row, b) with row = (k1, k2, 2S, n, l), k1 and k2 the labels (2J, 2T, N) of the halves,
    and b(i1, i2, i) the coefficient of the product state in state i."""

    def __init__(self, m, name):
        """cluster of m nucleons without states yet (set_block adds them)"""
        self.m, self.name = m, name
        self.dims, self.child, self.B, self.Bidx = {}, None, {}, {}

    def set_block(self, key, rows, mat):
        """states of the block key = (2J, 2T, N): columns of mat over the rows (product_rows)"""
        c1, c2 = self.child
        self.dims[key] = mat.shape[1]
        lst, off = [], 0
        for r in rows:
            d1, d2 = c1.dims[r[0]], c2.dims[r[1]]
            lst.append((r, mat[off:off + d1 * d2].reshape(d1, d2, -1)))
            off += d1 * d2
        self.B[key] = lst
        self.Bidx[key] = dict(lst)

    def offsets(self):
        """-> {(2J, 2T): (N values, {N: offset}, dimension)} for operators that mix N"""
        out = {}
        for (j, t, n) in sorted(self.dims):
            ns, off, d = out.setdefault((j, t), ([], {}, 0))
            ns.append(n)
            off[n] = d
            out[(j, t)] = (ns, off, d + self.dims[(j, t, n)])
        return out


def nucleon():
    """the cluster of one nucleon"""
    b = Basis(1, 'nucleon')
    b.dims[(1, 1, 0)] = 1
    return b


def product_rows(c1, c2, J, T, N):
    """rows (k1, k2, 2S, n, l) of the product (c1 c2) with (2J, 2T) and N quanta"""
    out = []
    for k1 in sorted(c1.dims):
        if k1[2] > N:
            continue
        for k2 in sorted(c2.dims):
            e = N - k1[2] - k2[2]
            if e < 0 or not tri(k1[1], k2[1], T):
                continue
            for s in range(abs(k1[0] - k2[0]), k1[0] + k2[0] + 1, 2):
                for l in range(e % 2, e + 1, 2):
                    if tri(s, 2 * l, J):
                        out.append((k1, k2, s, (e - l) // 2, l))
    return out


# ---------------------------------------------------------------------------------------- trees and vectors
# tree: ('L', basis) or ('N', left, right).  Label of a leaf: (2J, 2T, N); of a node: (left, right, 2S, n, l, 2J, 2T).
# A vector is a dictionary label of the root -> array with one axis per leaf (left to right) and any further axes.
def leaf(basis):
    """tree of one cluster with the states of basis"""
    return ('L', basis)


def node(left, right):
    """tree of the product (left right)"""
    return ('N', left, right)


def t_sub(tree, path):
    """subtree at path, a tuple of 0 (left) and 1 (right)"""
    for p in path:
        tree = tree[1 + p]
    return tree


def t_set(tree, path, new):
    """the tree with the subtree at path replaced by new"""
    if not path:
        return new
    lst = list(tree)
    lst[1 + path[0]] = t_set(tree[1 + path[0]], path[1:], new)
    return tuple(lst)


def t_leaves(tree):
    """number of leaves"""
    return 1 if tree[0] == 'L' else t_leaves(tree[1]) + t_leaves(tree[2])


def t_mass(tree):
    """number of nucleons"""
    return tree[1].m if tree[0] == 'L' else t_mass(tree[1]) + t_mass(tree[2])


def t_off(tree, path):
    """number of leaves to the left of the subtree at path"""
    off = 0
    for p in path:
        if p == 1:
            off += t_leaves(tree[1])
        tree = tree[1 + p]
    return off


def k_sub(key, path):
    """label of the subtree at path within the label of a sector"""
    for p in path:
        key = key[p]
    return key


def k_set(key, path, new):
    """the label with the part at path replaced by new"""
    if not path:
        return new
    lst = list(key)
    lst[path[0]] = k_set(key[path[0]], path[1:], new)
    return tuple(lst)


def k_jt(key):
    """(2J, 2T) of the label of a leaf or of a node"""
    return (key[0], key[1]) if len(key) == 3 else (key[5], key[6])


@lru_cache(maxsize=None)
def k_quanta(key):
    """all oscillator quanta of a label"""
    if len(key) == 3:
        return key[2]
    return k_quanta(key[0]) + k_quanta(key[1]) + 2 * key[3] + key[4]


def reassoc(tree, data, path, right=True):
    """((x y) z) -> (x (y z)) at the node path (right), or the inverse (right = False)"""
    nd = t_sub(tree, path)
    if right:
        x, y, z = nd[1][1], nd[1][2], nd[2]
        newtree = t_set(tree, path, node(x, node(y, z)))
    else:
        x, y, z = nd[1], nd[2][1], nd[2][2]
        newtree = t_set(tree, path, node(node(x, y), z))
    masses = (t_mass(x), t_mass(y), t_mass(z))
    groups = {}
    for key, arr in data.items():
        k = k_sub(key, path)
        if right:
            (kx, ky, s1, n1, l1, j1, t1), kz, s2, n2, l2, J, T = k
        else:
            kx, (ky, kz, s1, n1, l1, j1, t1), s2, n2, l2, J, T = k
        ctx = (k_set(key, path, None), kx, ky, kz, J, T, 2 * n1 + l1 + 2 * n2 + l2)
        groups.setdefault(ctx, []).append(((s1, n1, l1, j1, s2, n2, l2), t1, arr))
    out = {}
    for (outer, kx, ky, kz, J, T, E), items in groups.items():
        (jx, tx), (jy, ty), (jz, tz) = k_jt(kx), k_jt(ky), k_jt(kz)
        old, new, m = so_block(jx, jy, jz, J, E, masses)
        told, tnew, mi = iso_block(tx, ty, tz, T)
        if not right:
            old, new, m, told, tnew, mi = new, old, m.T, tnew, told, mi.T
        cols = np.array([old[lab] for lab, _, _ in items])
        tcols = np.array([told[t] for _, t, _ in items])
        c = m[:, cols][:, None, :] * mi[:, tcols][None, :, :]
        res = np.tensordot(c, np.stack([a for _, _, a in items]), axes=([2], [0]))
        keep = np.abs(c).max(axis=2) > 1e-14
        tl = list(tnew)
        for (s1, n1, l1, j1, s2, n2, l2), i in new.items():
            for it, t1 in enumerate(tl):
                if not keep[i, it]:
                    continue
                if right:
                    k = (kx, (ky, kz, s1, n1, l1, j1, t1), s2, n2, l2, J, T)
                else:
                    k = ((kx, ky, s1, n1, l1, j1, t1), kz, s2, n2, l2, J, T)
                out[k_set(outer, path, k)] = res[i, it]
    return newtree, out


def flip(tree, data, path):
    """(x y) -> (y x) at the node path"""
    nd = t_sub(tree, path)
    nx, ny, ax = t_leaves(nd[1]), t_leaves(nd[2]), t_off(tree, path)
    out = {}
    for key, arr in data.items():
        kx, ky, s, n, l, J, T = k_sub(key, path)
        (jx, tx), (jy, ty) = k_jt(kx), k_jt(ky)
        perm = list(range(arr.ndim))
        perm[ax:ax + nx + ny] = list(range(ax + nx, ax + nx + ny)) + list(range(ax, ax + nx))
        out[k_set(key, path, (ky, kx, s, n, l, J, T))] = \
            phase((jx + jy - s) // 2 + l + (tx + ty - T) // 2) * arr.transpose(perm)
    return t_set(tree, path, node(nd[2], nd[1])), out


def expand(tree, data, path):
    """the antisymmetric cluster at the leaf path -> the product of its halves"""
    b = t_sub(tree, path)[1]
    ax = t_off(tree, path)
    out = {}
    for key, arr in data.items():
        lk = k_sub(key, path)
        for row, blk in b.B[lk]:
            new = np.moveaxis(np.tensordot(arr, blk, axes=([ax], [2])), [-2, -1], [ax, ax + 1])
            k = k_set(key, path, row + (lk[0], lk[1]))
            if k in out:
                out[k] = out[k] + new
            else:
                out[k] = new
    return t_set(tree, path, node(leaf(b.child[0]), leaf(b.child[1]))), out


def contract(tree, data, path, basis):
    """the product of two halves at the node path -> the antisymmetric cluster basis (the projection on it)"""
    ax = t_off(tree, path)
    out = {}
    for key, arr in data.items():
        k1, k2, s, n, l, J, T = k_sub(key, path)
        lk = (J, T, k_quanta(k1) + k_quanta(k2) + 2 * n + l)
        blk = basis.Bidx.get(lk, {}).get((k1, k2, s, n, l))
        if blk is None:
            continue
        new = np.moveaxis(np.tensordot(arr, blk, axes=([ax, ax + 1], [0, 1])), -1, ax)
        k = k_set(key, path, lk)
        if k in out:
            out[k] = out[k] + new
        else:
            out[k] = new
    return t_set(tree, path, leaf(basis)), out


def apply_op(tree, data, path, op, ncut):
    """operator on the cluster at the leaf path: op[(2J, 2T)][(N', N)] = matrix; sectors above ncut quanta are
    dropped"""
    ax = t_off(tree, path)
    out = {}
    for key, arr in data.items():
        j, t, n = k_sub(key, path)
        rest = k_quanta(key) - n
        for (np_, n0), mat in op.get((j, t), {}).items():
            if n0 != n or rest + np_ > ncut:
                continue
            new = np.moveaxis(np.tensordot(mat, arr, axes=([1], [ax])), 0, ax)
            k = k_set(key, path, (j, t, np_))
            if k in out:
                out[k] = out[k] + new
            else:
                out[k] = new
    return tree, out


def exchange_middle(tree, data):
    """In ((q1 q2)(q3 q4)): the nucleons of q2 and q3 change places (clusters of equal size).

    The exchanged state has the same labels on the tree ((q1 q3)(q2 q4)); it is written on ((q1 q2)(q3 q4)) again:
    ((1 3)(2 4)) -> (1 (3 (2 4))) -> (1 ((3 2) 4)) -> (1 ((2 3) 4)) -> (1 (2 (3 4))) -> ((1 2)(3 4))."""
    t, d = reassoc(tree, data, (), True)
    t, d = reassoc(t, d, (1,), False)
    t, d = flip(t, d, (1, 0))
    t, d = reassoc(t, d, (1,), True)
    return reassoc(t, d, (), False)


def dot(a, b):
    """scalar product of two vectors without further axes"""
    return sum(float(np.vdot(v, b[k])) for k, v in a.items() if k in b)


def norm2(a):
    """squared norm of a vector"""
    return sum(float(np.sum(v * v)) for v in a.values())
