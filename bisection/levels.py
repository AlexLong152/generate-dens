"""Antisymmetric clusters by bisection, the cluster Hamiltonian passed up the tree, and the chain down.

    2 m nucleons = the states of [antisymmetric m] x [antisymmetric m] x [relative motion] on which the exchange
    of j = m / 2 nucleons between the halves (j = 1 for m = 1), projected on the antisymmetric halves, has the
    eigenvalue (-1)^j.

The exchange D is a function of X = sum of the transpositions across the bar alone; on the representation
[2^k 1^(2m-2k)] of S_2m its eigenvalue is omega(m, j, k), and k = 0 is the antisymmetric one.
"""
import re
from functools import lru_cache
from math import comb, sqrt

import numpy as np
from scipy.special import eval_genlaguerre, gammaln

from count_states import jt_dims
from jtree import Basis, product_rows, node, leaf, flip, expand, contract, reassoc, exchange_middle, apply_op


def omega(m, j, k):
    """eigenvalue of Pi sigma_j Pi on [2^k 1^(2m-2k)]: sigma_j exchanges j nucleons of one half with j of the other,
    Pi projects on the functions antisymmetric in each half (spherical function of the Johnson scheme J(2m, m),
    times the sign of sigma_j)"""
    return (-1) ** j * sum((-1) ** i * comb(k, i) * comb(2 * m + 1 - k, i) * comb(j, i) / comb(m, i) ** 2
                           for i in range(min(k, j) + 1))


def projector_roots(m):
    """-> (j, eigenvalue of the antisymmetric states, the other eigenvalues) for two halves of m nucleons"""
    j = 1 if m == 1 else m // 2
    lam = [omega(m, j, k) for k in range(m + 1)]
    rest = sorted({round(x, 12) for x in lam[1:]})
    if min(abs(lam[0] - x) for x in rest) < 1e-6:
        raise ValueError('the exchange of %d nucleons does not separate the antisymmetric states for m = %d' % (j, m))
    return j, lam[0], rest


def row_identity(c1, c2, J, T, N):
    """the unit vectors of the rows of (c1 c2) with (2J, 2T, N), as one vector with a further axis"""
    rows = product_rows(c1, c2, J, T, N)
    sizes = [c1.dims[r[0]] * c2.dims[r[1]] for r in rows]
    n = sum(sizes)
    data, off = {}, 0
    for r, s in zip(rows, sizes):
        a = np.zeros((s, n))
        a[np.arange(s), off + np.arange(s)] = 1.0
        data[r + (J, T)] = a.reshape(c1.dims[r[0]], c2.dims[r[1]], n)
        off += s
    return rows, n, data


def to_matrix(data, rows, c1, c2, J, T, ncol):
    """the vector with a further axis as a matrix (rows of (c1 c2), further axis)"""
    out = np.zeros((sum(c1.dims[r[0]] * c2.dims[r[1]] for r in rows), ncol))
    off = 0
    for r in rows:
        s = c1.dims[r[0]] * c2.dims[r[1]]
        a = data.get(r + (J, T))
        if a is not None:
            out[off:off + s] = a.reshape(s, ncol)
        off += s
    return out


def exchange(c, data):
    """D = Pi sigma Pi on a vector of (c c)"""
    tree = node(leaf(c), leaf(c))
    if c.m == 1:
        return flip(tree, data, ())[1]
    t, d = expand(tree, data, (0,))
    t, d = expand(t, d, (1,))
    t, d = exchange_middle(t, d)
    t, d = contract(t, d, (0,), c)
    return contract(t, d, (1,), c)[1]


def exchange_matrix(c, J, T, N):
    """-> rows, matrix of D on the rows of (c c) with (2J, 2T, N)"""
    rows, n, data = row_identity(c, c, J, T, N)
    if n == 0:
        return rows, np.zeros((0, 0))
    return rows, to_matrix(exchange(c, data), rows, c, c, J, T, n)


def from_matrix(rows, c1, c2, J, T, mat):
    """the inverse of to_matrix"""
    data, off = {}, 0
    for r in rows:
        d1, d2 = c1.dims[r[0]], c2.dims[r[1]]
        data[r + (J, T)] = mat[off:off + d1 * d2].reshape(d1, d2, -1)
        off += d1 * d2
    return data


def axpy(a, x, y):
    """a x + y for two vectors (dictionaries of sectors)"""
    out = dict(y)
    for k, v in x.items():
        out[k] = out[k] + a * v if k in out else a * v
    return out


def swap_halves(c, data):
    """W: the exchange of the two halves of (c c) as a whole, a phase and a transposition of the sectors.  On
    [2^k 1^(2m-2k)] it is (-1)^(m+k)."""
    return flip(node(leaf(c), leaf(c)), data, ())[1]


def project(c, data, swap=True):
    """The projector on the antisymmetric states of (c c).

    swap = False: the polynomial in D alone, P = prod over the other eigenvalues r of (D - r) / (target - r).
    swap = True:  (1 + (-1)^m W) / 2 first, which removes the representations with odd k at the cost of a phase;
                  the product then runs over the eigenvalues of even k >= 2 only."""
    j, target, rest = projector_roots(c.m)
    if swap:
        data = {k: 0.5 * v for k, v in axpy(float((-1) ** c.m), swap_halves(c, data), data).items()}
        rest = sorted({round(omega(c.m, j, k), 12) for k in range(2, c.m + 1, 2)})
    for r in rest:
        d = exchange(c, data)
        data = {k: v / (target - r) for k, v in axpy(-r, data, d).items()}
    return data


def antisym(c, ncut, name, jt=None, nmin=0, report=None, method='proj', counts=None, seed=1, nstep=1):
    """Antisymmetric states of 2 m nucleons with at most ncut quanta from the cluster c of m nucleons.

    method 'eig':  D as a matrix on all rows of a block (2J, 2T, N), all its eigenvalues; the states are the
                   eigenvectors with the eigenvalue (-1)^j.  Needs nothing else; used as the test of the other.
    method 'proj': the projector applied to as many random vectors as the block has states, plus two.  The number
                   of states is known beforehand (count_states, or counts[(N, 2J, 2T)]); the rank found must equal it.
    jt: only this (2J, 2T); nmin, nstep: N = nmin, nmin + nstep, ...
    report: dictionary that receives 'dev' (eig: largest distance of an eigenvalue of D from the predicted ones;
    proj: largest |D b - (-1)^j b|), 'rows', 'states' and 'blocks'."""
    b = Basis(2 * c.m, name)
    b.child = (c, c)
    _, target, rest = projector_roots(c.m)
    allowed = np.array([target] + rest)
    stat = {'dev': 0.0, 'rows': 0, 'states': 0, 'blocks': 0}
    if method == 'proj' and counts is None:
        counts = jt_dims(b.m, ncut)
    rng = np.random.default_rng(seed)
    chans = [jt] if jt else [(J, T) for T in range(0, 2 * b.m + 1, 2) for J in range(0, 2 * ncut + 2 * b.m + 1, 2)]
    for N in range(nmin, ncut + 1, nstep):
        for (J, T) in chans:
            if method == 'proj':
                nst = counts.get((N, J, T), 0)
                if nst == 0:
                    continue
                rows = product_rows(c, c, J, T, N)
                nrow = sum(c.dims[r[0]] * c.dims[r[1]] for r in rows)
                y = project(c, from_matrix(rows, c, c, J, T, rng.standard_normal((nrow, nst + 2))))
                u, s, _ = np.linalg.svd(to_matrix(y, rows, c, c, J, T, nst + 2), full_matrices=False)
                rank = int((s > 1e-8 * s[0]).sum())
                if rank != nst:
                    raise RuntimeError('block (2J, 2T, N) = %s: rank %d of the projector, %d states expected'
                                       % ((J, T, N), rank, nst))
                v = u[:, :nst]
                dv = to_matrix(exchange(c, from_matrix(rows, c, c, J, T, v)), rows, c, c, J, T, nst)
                stat['dev'] = max(stat['dev'], float(np.abs(dv - target * v).max()))
            else:
                rows, D = exchange_matrix(c, J, T, N)
                nrow = D.shape[0]
                if nrow == 0:
                    continue
                w, v = np.linalg.eigh(0.5 * (D + D.T))
                stat['dev'] = max(stat['dev'], float(np.abs(w[:, None] - allowed[None, :]).min(axis=1).max()),
                                  float(np.abs(D - D.T).max()))
                v = v[:, np.abs(w - target) < 1e-6]
                if v.shape[1] == 0:
                    continue
            stat['rows'] += nrow
            stat['states'] += v.shape[1]
            stat['blocks'] += 1
            b.set_block((J, T, N), rows, v)
    if report is not None:
        report.update(stat)
    return b


# ------------------------------------------------------------------------------------------------ operators
def radial_x2(nq):
    """x^2 of the dimensionless momentum in the oscillator functions: m[l][n', n]; rho^2 has the other sign off the
    diagonal"""
    out = {}
    for l in range(nq + 1):
        nm = (nq - l) // 2
        m = np.zeros((nm + 1, nm + 1))
        for n in range(nm + 1):
            m[n, n] = 2 * n + l + 1.5
            if n < nm:
                m[n + 1, n] = m[n, n + 1] = -sqrt((n + 1) * (n + l + 1.5))
        out[l] = m
    return out


def pair_operator(b2, fun):
    """Operator of the pair basis b2 from fun(n', l', n, l, 2S, 2J, 2T) = < n' (l' S) J T | O | n (l S) J T >"""
    out = {}
    for (J, T, N) in b2.dims:
        for (J2, T2, Np) in b2.dims:
            if (J2, T2) != (J, T):
                continue
            m = np.zeros((b2.dims[(J, T, Np)], b2.dims[(J, T, N)]))
            for (_, _, sp, np_, lp), bp in b2.B[(J, T, Np)]:
                for (_, _, s, n, l), bb in b2.B[(J, T, N)]:
                    if sp == s:
                        m += fun(np_, lp, n, l, s, J, T) * np.outer(bp[0, 0], bb[0, 0])
            out.setdefault((J, T), {})[(Np, N)] = m
    return out


def op_combine(*terms):
    """sum of fac * operator over the terms (fac, operator)"""
    out = {}
    for fac, op in terms:
        for jt, blocks in op.items():
            for k, m in blocks.items():
                d = out.setdefault(jt, {})
                d[k] = d[k] + fac * m if k in d else fac * m
    return out


def channel_vectors(b, J, T):
    """all states of the channel (2J, 2T) of the cluster b in the product basis of its halves, with the further axis
    numbering the states (ordered by N)  -> data, N values, offsets, dimension"""
    ns, off, d = b.offsets()[(J, T)]
    data = {}
    for N in ns:
        for row, blk in b.B[(J, T, N)]:
            a = np.zeros(blk.shape[:2] + (d,))
            a[:, :, off[N]:off[N] + blk.shape[2]] = blk
            data[row + (J, T)] = a
    return data, ns, off, d


def lift(b, opc, fac, only=None):
    """fac B^T (opc x 1) B: operator of the cluster b from the operator opc of its first half"""
    out = {}
    tree = node(leaf(b.child[0]), leaf(b.child[1]))
    for (J, T) in b.offsets():
        if only and (J, T) != only:
            continue
        data, ns, off, d = channel_vectors(b, J, T)
        _, res = apply_op(tree, data, (0,), opc, max(ns))
        m = np.zeros((d, d))
        for key, arr in res.items():
            if key in data:
                m += np.tensordot(data[key], arr, axes=([0, 1], [0, 1]))
        m = 0.5 * fac * (m + m.T)
        out[(J, T)] = {(np_, n): m[off[np_]:off[np_] + b.dims[(J, T, np_)], off[n]:off[n] + b.dims[(J, T, n)]]
                       for np_ in ns for n in ns}
    return out


def op_matrix(b, op, J, T):
    """the operator of the channel (2J, 2T) as one matrix over its states ordered by N"""
    _, off, d = b.offsets()[(J, T)]
    m = np.zeros((d, d))
    for (np_, n), blk in op[(J, T)].items():
        m[off[np_]:off[np_] + blk.shape[0], off[n]:off[n] + blk.shape[1]] = blk
    return m


def rel_x2(b, J, T):
    """B^T x_rel^2 B for the relative motion of the two halves, channel (2J, 2T): matrix over the states ordered by N"""
    data, _, _, d = channel_vectors(b, J, T)
    m = np.zeros((d, d))
    for key, arr in data.items():
        k1, k2, s, n, l, _, _ = key
        m += (2 * n + l + 1.5) * np.tensordot(arr, arr, axes=([0, 1], [0, 1]))
        up = data.get((k1, k2, s, n + 1, l, J, T))
        if up is not None:
            x = -sqrt((n + 1) * (n + l + 1.5)) * np.tensordot(up, arr, axes=([0, 1], [0, 1]))
            m += x + x.T
    return m


# -------------------------------------------------------------------------------------------- the chain down
def halve_active(tree, data):
    """(a | s) -> (a1 | (a2 s)): half of the active cluster joins the spectators, which stay a product"""
    t, d = expand(tree, data, (0,))
    return reassoc(t, d, (), True)


def expect_active(tree, data, op, ncut):
    """< Phi | op x 1 | Phi > for the operator op of the active cluster (the first leaf)"""
    _, res = apply_op(tree, data, (0,), op, ncut)
    return sum(float(np.vdot(v, res[k])) for k, v in data.items() if k in res)


def root_x2(data):
    """< x^2 > of the relative motion at the root"""
    tot = 0.0
    for key, arr in data.items():
        kx, ky, s, n, l, J, T = key
        tot += (2 * n + l + 1.5) * float(np.sum(arr * arr))
        up = data.get((kx, ky, s, n + 1, l, J, T))
        if up is not None:
            tot -= 2.0 * sqrt((n + 1) * (n + l + 1.5)) * float(np.vdot(arr, up))
    return tot


@lru_cache(maxsize=None)
def _gauss(n):
    """Gauss-Legendre nodes and weights on (-1, 1)"""
    return np.polynomial.legendre.leggauss(n)


@lru_cache(maxsize=None)
def radial_j0(nmax, l, s):
    """< n' l | j_0(s xi) | n l > for n, n' <= nmax: xi is the coordinate conjugate to the dimensionless momentum,
    whose oscillator functions are i^l (-1)^n R_nl(xi) Y_lm"""
    x, w = _gauss(400)
    xmax = sqrt(4.0 * nmax + 2.0 * l + 3.0) + 9.0
    x, w = 0.5 * xmax * (x + 1.0), 0.5 * xmax * w
    r = np.array([(-1) ** n * np.exp(0.5 * (np.log(2.0) + gammaln(n + 1.0) - gammaln(n + l + 1.5)) - 0.5 * x * x)
                  * x ** l * eval_genlaguerre(n, l + 0.5, x * x) for n in range(nmax + 1)])
    return (r * (w * x * x * np.sinc(s * x / np.pi))) @ r.T


def formfactor_root(data, svals):
    """F = < Phi | j_0(s xi) | Phi > for the relative motion at the root.  With n active nucleons and
    s = q b sqrt((A - n) / (A n)) this is the trace of rho_n(q), the form factor of the active cluster;
    F(0) = |Phi|^2"""
    groups = {}
    for key, arr in data.items():
        kx, ky, sp, n, l, J, T = key
        groups.setdefault((kx, ky, sp, l, J, T), {})[n] = arr
    out = np.zeros(len(svals))
    for (_, _, _, l, _, _), byn in groups.items():
        nmax = max(byn)
        ov = np.array([[float(np.vdot(byn[a], byn[b])) if a in byn and b in byn else 0.0
                        for b in range(nmax + 1)] for a in range(nmax + 1)])
        for i, s in enumerate(svals):
            out[i] += float(np.sum(ov * radial_j0(nmax, l, float(s))))
    return out


# ------------------------------------------------------------------- the nucleus without its antisymmetric states
def solve_direct(c, J, T, par, ncut, op, fac, tol=1e-10, maxit=60, seed=1, log=None, shift=0.0):
    """Lowest eigenvalue of fac P (op x 1) P in the space V of the amplitudes Phi_m(a | s, n l) of the nucleus of
    2 m nucleons, (2J, 2T), parity (-1)^par, at most ncut quanta: Lanczos iteration started from P r with full
    reorthogonalisation.  No state of the nucleus is built.  The part of V outside the nucleus has the eigenvalue 0:
    for a nucleus that is not bound, shift > E moves its levels below (the iteration runs with H - shift P).
    -> energy, Phi_m (dictionary of sectors), iterations, dimension of V"""
    tree = node(leaf(c), leaf(c))
    rng = np.random.default_rng(seed)
    blocks = [(N, product_rows(c, c, J, T, N)) for N in range(par, ncut + 1, 2)]
    sizes = [sum(c.dims[r[0]] * c.dims[r[1]] for r in rows) for _, rows in blocks]
    offs = np.concatenate([[0], np.cumsum(sizes)])

    def unpack(x):
        """flat vector -> sectors on the tree (c c)"""
        data = {}
        for (_, rows), o, s in zip(blocks, offs, sizes):
            if s:
                data.update({k: a[..., 0] for k, a in from_matrix(rows, c, c, J, T, x[o:o + s, None]).items()})
        return data

    def pack(data):
        """sectors -> flat vector"""
        x = np.zeros(offs[-1])
        for (_, rows), o, s in zip(blocks, offs, sizes):
            if s:
                x[o:o + s] = to_matrix({k: a[..., None] for k, a in data.items()}, rows, c, c, J, T, 1)[:, 0]
        return x

    def hmul(x):
        """(fac P (op x 1) P - shift P) x"""
        d = project(c, unpack(x))
        return pack(project(c, apply_op(tree, d, (0,), op, ncut)[1])) * fac - shift * pack(d)

    q = pack(project(c, unpack(rng.standard_normal(offs[-1]))))
    q /= np.linalg.norm(q)
    qs, al, be = [q], [], []
    for it in range(1, maxit + 1):
        w = hmul(qs[-1])
        al.append(float(qs[-1] @ w))
        for v in qs:
            w -= (v @ w) * v
        for v in qs:
            w -= (v @ w) * v
        be.append(float(np.linalg.norm(w)))
        tm = np.diag(al) + np.diag(be[:-1], 1) + np.diag(be[:-1], -1)
        ev, evec = np.linalg.eigh(tm)
        res = abs(be[-1] * evec[-1, 0])
        if log:
            log('   iteration %3d  E = %.10f  residual %.2e' % (it, ev[0], res))
        if res < tol or be[-1] < 1e-12:
            break
        qs.append(w / be[-1])
    x = sum(cf * v for cf, v in zip(evec[:, 0], qs))
    return float(ev[0]) + shift, unpack(x / np.linalg.norm(x)), it, int(offs[-1])


def load_pair_force(fn, hw):
    """File of pairdump (lines j s l' n' l n v vc) -> fun(n', l', n, l, 2S, 2J, 2T) for pair_operator, v + vc.

    hw: oscillator energy of the calculation in MeV.  The header of the file, '# omega = W MeV, 2 n + l <= NQ, ...',
    holds the oscillator energy (three decimals) and the cut of the pair states.  ValueError if the header is missing,
    if W is not hw, or if fun is called for a pair state above the cut.  An element inside the cut that is not in the
    file vanishes by the selection rules."""
    tab = {}
    with open(fn) as fh:
        head = re.match(r'#\s*omega\s*=\s*([\d.]+)\s*MeV,\s*2 n \+ l <=\s*(\d+)', fh.readline())
        if not head:
            raise ValueError("%s: no header line '# omega = ... MeV, 2 n + l <= ...' of pairdump" % fn)
        omega_file, nq = float(head.group(1)), int(head.group(2))
        if abs(omega_file - hw) > 5.1e-4:
            raise ValueError('%s: matrix elements for hbar omega = %.3f MeV, the calculation has %g MeV'
                             % (fn, omega_file, hw))
        for line in fh:
            if not line.startswith('#'):
                f = line.split()
                tab[tuple(int(x) for x in f[:6])] = float(f[6]) + float(f[7])

    def element(np_, lp, n, l, s, J, T):
        """v + vc between the pair states (n', l') and (n, l)"""
        quanta = max(2 * np_ + lp, 2 * n + l)
        if quanta > nq:
            raise ValueError('%s: pair states with 2 n + l <= %d, the model space needs %d or more' % (fn, nq, quanta))
        return tab.get((J // 2, s // 2, lp, np_, l, n), 0.0)
    return element
