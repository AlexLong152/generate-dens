#!/usr/bin/env python3
"""Checks of the bisection route (README.md).  Needs no input file; the comparison with the four-nucleon energies of
../directphi/README.md runs if output/pair_sms450_srg1.88_om24_nq10.dat exists (make, then the pairdump line of the
README).

    python3 run_checks.py [--full]

kinds of reference:
  exact      analytic value or a count from count_states.py
  identity   a relation that holds by construction
  reference  a number of another code of this repository
--full adds the eight-nucleon blocks with five quanta and other (J, T).  The exit status is the number of failures."""
import os
import sys
import time

import numpy as np

from count_states import jt_dims
from jtree import (cgc, rec3, rec_swap, tri, twoblock, reassoc_orbital, so_block, nucleon, node, leaf, expand,
                   exchange_middle, product_rows, norm2, dot)
from levels import (omega, projector_roots, antisym, from_matrix, project, swap_halves, radial_x2, pair_operator,
                    op_combine, lift, op_matrix, rel_x2, channel_vectors, halve_active, expect_active, root_x2,
                    formfactor_root, solve_direct, load_pair_force, axpy)

HERE = os.path.dirname(os.path.abspath(__file__))
FAILED = 0
T0 = time.time()


def check(name, value, ref, tol, kind):
    """one line of the report"""
    global FAILED
    ok = abs(value - ref) <= tol
    FAILED += not ok
    print('%-4s [%6.1f s] %-74s %18.12g  (%s %.12g, tolerance %.0e)'
          % ('ok' if ok else 'FAIL', time.time() - T0, name, value, kind, ref, tol), flush=True)


def recoupling():
    """recoupling coefficients against sums of Clebsch-Gordan coefficients"""
    err = 0.0
    for j1, j2, j3 in ((1, 1, 1), (2, 1, 3), (4, 2, 1), (3, 3, 2)):
        ms = [(a, b, c) for a in range(-j1, j1 + 1, 2) for b in range(-j2, j2 + 1, 2) for c in range(-j3, j3 + 1, 2)]
        for j12 in range(abs(j1 - j2), j1 + j2 + 1, 2):
            for J in range(abs(j12 - j3), j12 + j3 + 1, 2):
                left = {m: cgc(j1, m[0], j2, m[1], j12, m[0] + m[1]) * cgc(j12, m[0] + m[1], j3, m[2], J, J)
                        for m in ms}
                for j23 in range(abs(j2 - j3), j2 + j3 + 1, 2):
                    if tri(j1, j23, J):
                        ov = sum(left[m] * cgc(j2, m[1], j3, m[2], j23, m[1] + m[2])
                                 * cgc(j1, m[0], j23, m[1] + m[2], J, J) for m in ms)
                        err = max(err, abs(ov - rec3(j1, j2, j12, j3, J, j23)))
                for g in range(abs(j1 - j3), j1 + j3 + 1, 2):
                    if tri(g, j2, J):
                        ov = sum(left[m] * cgc(j1, m[0], j3, m[2], g, m[0] + m[2]) * cgc(g, m[0] + m[2], j2, m[1], J, J)
                                 for m in ms)
                        err = max(err, abs(ov - rec_swap(j1, j2, j12, j3, J, g)))
    check('recoupling coefficients against Clebsch-Gordan sums', err, 0.0, 1e-12, 'exact')
    err = 0.0
    for masses in ((1, 1, 1), (2, 1, 3), (4, 4, 8)):
        mx, my, mz = masses
        den = (mx + my) * (my + mz)
        c, s = np.sqrt(mx * mz / den), np.sqrt(my * (mx + my + mz) / den)
        assert twoblock(1, 1) == ((0, 0, 0, 1), (0, 1, 0, 0))
        err = max(err, np.abs(reassoc_orbital(1, 1, masses) - np.array([[c, s], [s, -c]])).max())
    check('reassociation of two oscillators with one quantum', err, 0.0, 1e-13, 'exact')
    err = 0.0
    for jx, jy, jz in ((1, 1, 1), (0, 2, 1), (2, 2, 2), (4, 0, 2)):
        for J in range((jx + jy + jz) % 2, 7, 2):
            for E in range(5):
                old, new, m = so_block(jx, jy, jz, J, E, (1, 2, 1))
                if old:
                    err = max(err, np.abs(m.T @ m - np.eye(len(old))).max(), abs(len(old) - len(new)))
    check('reassociation blocks orthogonal', err, 0.0, 1e-11, 'identity')


def count_check(name, b, nmax, jt=None, nmin=0):
    """states of the cluster b per block against the exact number"""
    ex = {k: v for k, v in jt_dims(b.m, nmax).items() if k[0] >= nmin and (jt is None or k[1:] == jt)}
    got = {(n, j, t): d for (j, t, n), d in b.dims.items()}
    check(name + ': blocks that differ from the exact number of states (%d states)' % sum(ex.values()),
          len([k for k in set(ex) | set(got) if ex.get(k, 0) != got.get(k, 0)]), 0, 0, 'exact')


def same_space(name, b1, b2):
    """the two tables span the same states"""
    err = 0.0
    for key in b1.dims:
        m1 = np.concatenate([blk.reshape(-1, blk.shape[2]) for _, blk in b1.B[key]])
        m2 = np.concatenate([blk.reshape(-1, blk.shape[2]) for _, blk in b2.B[key]])
        err = max(err, np.abs(m1 @ m1.T - m2 @ m2.T).max())
    check(name, err, 0.0, 1e-9, 'identity')


def main():
    """Runs all checks; returns the number of failures."""
    full = '--full' in sys.argv
    recoupling()
    for m in (1, 2, 4, 8):
        j = projector_roots(m)[0]
        print('     halves of %d: exchange of %d, eigenvalues on k = 0 .. %d: %s'
              % (m, j, m, ' '.join('%.6g' % (omega(m, j, k) + 0.0) for k in range(m + 1))))
    # ---- pairs and four nucleons
    n4 = 4
    nuc = nucleon()
    b2 = antisym(nuc, 8, 'pair')
    count_check('pairs, N <= 8', b2, 8)
    rep = {}
    b4e = antisym(b2, n4, 'four', method='eig', report=rep)
    check('four nucleons from (2|2), N <= 4: eigenvalues of D from {-1, 0, 1/2}', rep['dev'], 0.0, 1e-11, 'exact')
    count_check('four nucleons, all (J, T), N <= 4', b4e, n4)
    rep = {}
    b4 = antisym(b2, n4, 'four', report=rep)
    check('four nucleons by projection: |D b + b|', rep['dev'], 0.0, 1e-11, 'identity')
    same_space('four nucleons: projection and diagonalisation give the same states', b4, b4e)
    hw = 1.0
    x2 = radial_x2(8)
    K2 = pair_operator(b2, lambda np_, lp, n, l, s, J, T: hw * x2[l][np_, n] if lp == l else 0.0)
    R2 = pair_operator(b2, lambda np_, lp, n, l, s, J, T: hw * abs(x2[l][np_, n]) if lp == l else 0.0)
    X2 = pair_operator(b2, lambda np_, lp, n, l, s, J, T: (-1.0) ** l if (lp, np_) == (l, n) else 0.0)
    K4 = lift(b4, K2, 6.0)
    err = max(np.abs(op_matrix(b4, K4, J, T) / 6.0 - rel_x2(b4, J, T)).max() for (J, T) in b4.offsets())
    check('kinetic energy between the pairs = inside a pair (two trees)', err, 0.0, 1e-11, 'identity')
    # ---- 4He
    b4g = antisym(b2, 8, 'four', jt=(0, 0))
    count_check('four nucleons (0, 0), N <= 8', b4g, 8, jt=(0, 0))
    ns, off, d = b4g.offsets()[(0, 0)]

    def he4(h2, ncut):                                   # eigenvalues of 4He (0+, 0), N <= ncut, pair operator h2
        m = op_matrix(b4g, lift(b4g, h2, 6.0, only=(0, 0)), 0, 0)
        idx = np.concatenate([np.arange(off[n], off[n] + b4g.dims[(0, 0, n)]) for n in ns if n <= ncut and n % 2 == 0])
        return np.linalg.eigvalsh(m[np.ix_(idx, idx)])
    check('4He, oscillator force, N <= 8', he4(op_combine((0.25, K2), (0.25, R2)), 8)[0], 4.5, 1e-11, 'exact')
    check('4He, oscillator and space exchange c = 0.1', he4(op_combine((0.25, K2), (0.25, R2), (-0.1, X2)), 8)[0],
          4.5 - 0.6, 1e-11, 'exact')
    fn = os.path.join(HERE, 'output', 'pair_sms450_srg1.88_om24_nq10.dat')
    if os.path.isfile(fn):
        K24 = op_combine((24.0, K2))
        h2 = op_combine((0.25, K24), (1.0, pair_operator(b2, load_pair_force(fn))))
        for ncut, ref in ((0, -24.59975870), (4, -29.38932068), (8, -29.81935630)):
            check('4He, NN force of ../directphi, N <= %d (MeV)' % ncut, he4(h2, ncut)[0], ref, 2e-7, 'reference')
        e, _, it, dimv = solve_direct(b2, 0, 0, 0, 6, h2, 6.0, tol=1e-9)
        check('4He, Lanczos in V (dim %d, %d iterations, no state of 4He built), N <= 6' % (dimv, it), e, -29.73953447,
              2e-7, 'reference')
    else:
        print('     skipped: no file %s' % os.path.relpath(fn, HERE))
    # ---- eight nucleons from (4|4)
    rep = {}
    b8e = antisym(b4, 4, 'eight', jt=(0, 0), nmin=4, method='eig', report=rep)
    check('eight nucleons from (4|4), (0, 0), N = 4: eigenvalues of D from {1, 0, 1/6, -1/6} (%d rows)' % rep['rows'],
          rep['dev'], 0.0, 1e-10, 'exact')
    rep = {}
    b8 = antisym(b4, 4, 'eight', jt=(0, 0), nmin=4, report=rep)
    count_check('eight nucleons (0, 0), N = 4', b8, 4, jt=(0, 0), nmin=4)
    same_space('eight nucleons: projection and diagonalisation give the same states', b8, b8e)
    rows = product_rows(b4, b4, 0, 0, 4)
    nrow = sum(b4.dims[r[0]] * b4.dims[r[1]] for r in rows)
    x = from_matrix(rows, b4, b4, 0, 0, np.random.default_rng(5).standard_normal((nrow, 1)))
    x = {k: v[..., 0] for k, v in x.items()}
    err = max(np.abs(v).max() for v in axpy(-1.0, project(b4, x, swap=False), project(b4, x, swap=True)).values())
    check('projector: polynomial in D against (1 + W)/2 and a shorter polynomial', err, 0.0, 1e-10, 'identity')
    tree = node(leaf(b4), leaf(b4))
    t, y = expand(tree, x, (0,))
    t, y = expand(t, y, (1,))
    t, z = exchange_middle(t, y)
    t, z2 = exchange_middle(t, z)
    check('exchange of two pairs in ((2 2)(2 2)): applied twice, |x - s s x|',
          max(np.abs(v).max() for v in axpy(-1.0, y, z2).values()), 0.0, 1e-10, 'identity')
    check('exchange of two pairs: norm kept', norm2(z) / norm2(y), 1.0, 1e-11, 'identity')
    A = 8
    h2 = op_combine((1.0 / A, K2), (1.0 / A, R2), (-0.1, X2))
    G4 = lift(b4, h2, 6.0)
    T4 = lift(b4, op_combine((1.0 / A, K2)), 6.0)
    w, v = np.linalg.eigh(op_matrix(b8, lift(b8, G4, 28.0 / 6.0, only=(0, 0)), 0, 0))
    for i, x4 in enumerate((8, 4, 2, 2, 0)):
        check('8Be, oscillator and space exchange c = 0.1, state %d' % (i + 1), w[i], 14.5 - 0.1 * x4, 1e-10, 'exact')
    data, _, _, _ = channel_vectors(b8, 0, 0)
    phi4 = {k: a @ v[:, 0] for k, a in data.items()}
    check('8Be: exchange of the halves, <Phi_4| W |Phi_4>', dot(swap_halves(b4, phi4), phi4), 1.0, 1e-11, 'exact')
    t4 = 28.0 / 6.0 * expect_active(tree, phi4, T4, 4)
    check('8Be: <T> from Phi_4', t4, 0.5 * 14.5, 1e-10, 'exact')
    t2, phi2 = halve_active(tree, phi4)
    check('8Be chain 4|4 -> 2|6: norm of Phi_2', norm2(phi2), 1.0, 1e-11, 'identity')
    check('8Be: E = 28 <Phi_2| h_2 x 1 |Phi_2>', 28.0 * expect_active(t2, phi2, h2, 4), w[0], 1e-10, 'identity')
    check('8Be: <T> from Phi_2', 28.0 * expect_active(t2, phi2, op_combine((1.0 / A, K2)), 4), t4, 1e-10, 'identity')
    phi1 = halve_active(t2, phi2)[1]
    check('8Be chain 2|6 -> 1|7: norm of Phi_1', norm2(phi1), 1.0, 1e-11, 'identity')
    check('8Be: <T> from Phi_1', 3.5 * hw * root_x2(phi1), t4, 1e-10, 'identity')
    sv = np.array([0.5, 1.0, 2.0, 3.0])
    check('8Be: form factor of one nucleon from Phi_1 against (1 - 2 s^2/21) exp(-s^2/4)',
          np.abs(formfactor_root(phi1, sv) - (1.0 - 2.0 * sv ** 2 / 21.0) * np.exp(-sv ** 2 / 4.0)).max(), 0.0, 1e-10,
          'exact')
    e, _, it, dimv = solve_direct(b4, 0, 0, 0, 4, G4, 28.0 / 6.0, tol=1e-10, shift=50.0)
    check('8Be, Lanczos in V (dim %d, %d iterations, no state of 8Be built)' % (dimv, it), e, 13.7, 1e-8, 'exact')
    if full:
        b4f = antisym(b2, 5, 'four')
        count_check('four nucleons, all (J, T), N <= 5', b4f, 5)
        for jt in ((0, 0), (4, 0), (2, 2)):
            b8f = antisym(b4f, 5, 'eight', jt=jt, nmin=4)
            count_check('eight nucleons %s, N = 4, 5' % (jt,), b8f, 5, jt=jt, nmin=4)
    print('%d failed' % FAILED)
    return FAILED


if __name__ == '__main__':
    sys.exit(main())
