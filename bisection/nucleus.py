#!/usr/bin/env python3
"""A nucleus of A = 4 or 8 nucleons by bisection: the antisymmetric states of A/2 nucleons from those of A/4, ...,
the amplitude Phi_(A/2) with half of the nucleons active, and the chain down to one active nucleon.

    python3 nucleus.py --A 8 --N 4 --force oscillator:1:0.1
    python3 nucleus.py --A 4 --N 8 --force output/pair_sms450_srg1.88_om24_nq10.dat --hw 24

--N        largest number of oscillator quanta (all quanta: the lowest configuration of 8 nucleons has 4)
--J, --T   twice the spin and isospin of the nucleus (default 0 0); the parity is that of --N
--force    oscillator[:C[:c]]  pair force C hbar omega rho^2 / A - c hbar omega P_x (P_x: space exchange), for which
                               the lowest state has (N_0 + 3 (A - 1) / 2) sqrt(C) - c X in units of hbar omega at C = 1
                               or for N -> infinity; X = 6 for 4 nucleons, 8 for 8
           FILE                file of pairdump (make; README.md), --hw must be its oscillator energy
--direct   also the Lanczos iteration for Phi_(A/2) that builds no state of the nucleus
--states   number of energies printed
"""
import argparse
import time
from math import comb

import numpy as np

from jtree import nucleon, node, leaf, norm2
from levels import (antisym, radial_x2, pair_operator, op_combine, lift, op_matrix, channel_vectors, halve_active,
                    expect_active, root_x2, formfactor_root, solve_direct, load_pair_force)


def lowest_quanta(m):
    """quanta of the lowest configuration of m nucleons"""
    n, e = 0, 0
    while m > 0:
        k = min(m, 2 * (e + 1) * (e + 2))
        n, m, e = n + k * e, m - k, e + 1
    return n


def main():
    """Levels, states of the nucleus, energies, chain down; see the text at the top."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--A', type=int, default=8)
    ap.add_argument('--N', type=int, default=4)
    ap.add_argument('--J', type=int, default=0)
    ap.add_argument('--T', type=int, default=0)
    ap.add_argument('--force', default='oscillator')
    ap.add_argument('--hw', type=float, default=1.0)
    ap.add_argument('--direct', action='store_true')
    ap.add_argument('--states', type=int, default=5)
    a = ap.parse_args()
    A, ncut, par = a.A, a.N, a.N % 2
    if A not in (4, 8):
        raise SystemExit('A = 4 or 8 (README.md has the sizes for 16 nucleons)')
    t0 = time.time()

    def tick(what):                                      # time since the start and what was done
        print('  [%7.1f s] %s' % (time.time() - t0, what), flush=True)

    # clusters of 1, 2, ..., A/2 nucleons.  A half of a cluster with at most n quanta has at most n - N_0(other half)
    cut, m = {A: ncut}, A
    while m > 1:
        cut[m // 2] = cut[m] - lowest_quanta(m // 2)
        m //= 2
    levels, m = [nucleon()], 1
    while 2 * m <= A // 2:
        rep = {}
        levels.append(antisym(levels[-1], cut[2 * m], '%d nucleons' % (2 * m), report=rep))
        m *= 2
        tick('%d nucleons: %d states (multiplets) in %d blocks from %d product states, |D b - b| <= %.1e'
             % (m, rep['states'], rep['blocks'], rep['rows'], rep['dev']))
    rep = {}
    top = antisym(levels[-1], ncut, 'nucleus', jt=(a.J, a.T), nmin=par, nstep=2, report=rep)
    if not top.dims:
        raise SystemExit('no state with these quantum numbers')
    tick('nucleus (2J, 2T) = (%d, %d): %d states from %d product states of (%d|%d), |D b - b| <= %.1e'
         % (a.J, a.T, sum(top.dims.values()), rep['rows'], A // 2, A // 2, rep['dev']))
    # pair operators: kinetic energy hbar omega x^2 (T = sum over pairs / A) and the force
    b2, nq = levels[1], ncut
    x2 = radial_x2(nq)
    K2 = pair_operator(b2, lambda np_, lp, n, l, s, J, T: a.hw * x2[l][np_, n] if lp == l else 0.0)
    if a.force.startswith('oscillator'):
        f = (a.force.split(':') + ['1', '0'])[1:3]
        cosc, cex = float(f[0]), float(f[1])
        V2 = op_combine(
            (cosc / A, pair_operator(b2, lambda np_, lp, n, l, s, J, T: a.hw * abs(x2[l][np_, n]) if lp == l else 0.0)),
            (-cex * a.hw,
             pair_operator(b2, lambda np_, lp, n, l, s, J, T: (-1.0) ** l if (lp, np_) == (l, n) else 0.0)))
    else:
        V2 = pair_operator(b2, load_pair_force(a.force))
    ops = [None, {'h': op_combine((1.0 / A, K2), (1.0, V2)), 't': op_combine((1.0 / A, K2))}]
    for lev in levels[2:]:
        fac = comb(lev.m, 2) / comb(lev.m // 2, 2) if lev.m > 2 else 1.0
        ops.append({k: lift(lev, o, fac) for k, o in ops[-1].items()})
    mh = A // 2
    fac = comb(A, 2) / comb(mh, 2) if mh > 1 else 1.0
    H = op_matrix(top, lift(top, ops[-1]['h'], fac, only=(a.J, a.T)), a.J, a.T)
    w, v = np.linalg.eigh(H)
    tick('Hamiltonian of %d states' % len(w))
    print('  energies:', ' '.join('%.8f' % x for x in w[:a.states]))
    # the amplitudes of the lowest state and the chain down
    data, _, _, _ = channel_vectors(top, a.J, a.T)
    phi = {k: arr @ v[:, 0] for k, arr in data.items()}
    tree = node(leaf(levels[-1]), leaf(levels[-1]))
    n, lev = mh, len(levels) - 1
    svals = np.array([0.5, 1.0, 2.0])
    while True:
        line = '  Phi_%d: %7d sectors, norm - 1 = %9.1e' % (n, len(phi), norm2(phi) - 1.0)
        if n >= 2:
            f = comb(A, 2) / comb(n, 2)
            line += ', E = %.8f, <T> = %.8f' % (f * expect_active(tree, phi, ops[lev]['h'], ncut),
                                                 f * expect_active(tree, phi, ops[lev]['t'], ncut))
        else:
            line += ', <T> = %.8f' % ((A - 1) * 0.5 * a.hw * root_x2(phi))
        ff = formfactor_root(phi, svals * np.sqrt((A - n) / (A * n) * A / (A - 1.0)))
        print(line + ', F_%d at q b sqrt((A-1)/A) = 0.5, 1, 2: %s' % (n, ' '.join('%.6f' % x for x in ff)))
        if n == 1:
            break
        tree, phi = halve_active(tree, phi)
        n, lev = n // 2, lev - 1
    tick('chain down')
    if a.direct:
        e, _, it, dimv = solve_direct(levels[-1], a.J, a.T, par, ncut, ops[-1]['h'], fac,
                                      tol=1e-9 * max(1.0, abs(w[0])), shift=max(0.0, 2.0 * w[0] + 1.0))
        tick('Lanczos iteration in V (dimension %d): E = %.8f after %d iterations' % (dimv, e, it))


if __name__ == '__main__':
    main()
