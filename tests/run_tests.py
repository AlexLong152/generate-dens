#!/usr/bin/env python3
"""Regression tests that need no input files.

    python3 tests/run_tests.py [--threads N] [--only NAME ...]

Run after `generateDens.py build`.  Every test runs one of the compiled programs in tests/output/ and compares
numbers of its log (or of its output file) with a reference:

  reference   the value of this code (gfortran 13.3, 8 Dec 2026); the tolerance is the number of digits that a
              change of compiler, library or thread number may move
  literature  a published value; the tolerance is the accuracy of the meshes of the test (faddeev/README.md)
  identity    a relation that holds by construction (<H> = E, two routes to one matrix)
  exact       the analytic value for nucleons bound by an oscillator force (tests 'osc...')
  rule        a property of the sources, which the test 'sources' reads instead of running a program: no construct
              of fixed-form Fortran, no line over 132 columns, a comment for every procedure and function

The exit status is the number of failed comparisons.  VALIDATION.md has the comparisons with the downloaded
densities, which need those files."""
import argparse
import ast
import contextlib
import glob
import io
import os
import re
import shutil
import struct
import subprocess
import sys
import time
import zlib

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'tests', 'output')
FLOAT = r'([-+]?\d+\.\d+(?:[eE][-+]?\d+)?)'


def read_text(path):
    """content of a text file"""
    with open(path) as f:
        return f.read()


def run(name, cmd, cwd, threads):
    """run a program, log in tests/output/<name>.log; -> text of the log"""
    log = os.path.join(OUT, name + '.log')
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    if not os.path.isfile(cmd[0]):
        raise RuntimeError('%s is missing: run `generateDens.py build`' % os.path.relpath(cmd[0], ROOT))
    with open(log, 'w') as f:
        rc = subprocess.run(cmd, cwd=cwd, env=env, stdout=f, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        raise RuntimeError('%s ended with status %d, see %s' % (os.path.basename(cmd[0]), rc, os.path.relpath(log, ROOT)))
    return read_text(log)


def number(text, pattern, which=0, form=FLOAT):
    """the number that follows `pattern` (a regular expression) in the log; `which` selects the occurrence"""
    found = re.findall(pattern + r'\s*' + form, text)
    if len(found) <= which:
        raise RuntimeError('no line "%s" in the log' % pattern)
    return float(found[which])


def faddeev(name, namelist, threads):
    """Runs the Faddeev solver with these namelist entries and returns its output."""
    nml = os.path.join(OUT, name + '.nml')
    with open(nml, 'w') as f:
        f.write("&input %s, prefix = '%s' /\n" % (namelist, os.path.join(OUT, name)))
    return run(name, [os.path.join(ROOT, 'faddeev', 'fad3n_tnf'), nml], OUT, threads)


# Each test returns rows (quantity, value, expected, tolerance, kind of the expected value).

def test_mt13(threads):
    """Triton with the Malfliet-Tjon I-III potential, s waves, hbar^2/m = 41.47 MeV fm^2"""
    t = faddeev('mt13', "nucleus = '3H', pot = 'MT13', j12max = 1, l12max = 0, hb2m_in = 41.47, check_h = .true., "
                        "full_wf = .false., write_files = .false.", threads)
    e = number(t, r'\n E =')
    return [('E (MeV)', e, -8.5348850, 5e-6, 'reference'),
            # 8.5358: Papp, Plessas, arXiv:nucl-th/9604027; the meshes of the test give 0.9 keV less binding
            ('E (MeV)', e, -8.5358, 1.5e-3, 'literature'),
            ('<H> - E (keV)', number(t, r'<H> - E'), 0.0, 1e-3, 'identity'),
            ('<H> - E, second discretisation of P (keV)', number(t, r'<H> - E', 1), 0.0, 0.1, 'identity')]


def test_mtv(threads):
    """Triton with the Malfliet-Tjon V potential, s waves"""
    t = faddeev('mtv', "nucleus = '3H', pot = 'MTV', hb2m_in = 41.47, check_h = .true., full_wf = .false., "
                       "write_files = .false.", threads)
    e = number(t, r'\n E =')
    return [('E (MeV)', e, -7.5389798, 5e-6, 'reference'),
            # Elster, Schadow, Nogga, Gloeckle, Few-Body Syst. 27, 83 (1999), Tables I, III
            ('E (MeV)', e, -7.53975, 1.5e-3, 'literature'),
            ('two-body bound state (MeV)', number(t, r'bound state np block j s t = 1 1 0 l = 0:  E ='), -0.3500, 2e-4,
             'literature'),
            ('<H> - E (keV)', number(t, r'<H> - E'), 0.0, 1e-3, 'identity')]


def test_rsc(threads):
    """3He with the Reid soft-core potential, j <= 2, Coulomb force, tensor force, wave function on the output meshes"""
    t = faddeev('rsc', "nucleus = '3He', pot = 'RSC', j12max = 2, e1 = -8.0, e2 = -6.0, interp_mode = 4, "
                       "smooth_interp = .false., check_h = .true., check_p = .true., check3d = 5", threads)
    return [('E (MeV)', number(t, r'\n E ='), -6.4062330, 5e-6, 'reference'),
            ('deuteron (MeV)', number(t, r'bound state np block j s t = 1 1 0 l = 0:  E ='), -2.224042, 2e-6, 'reference'),
            ('P_D (%)', number(t, r'P_D  \(L=2\)'), 9.04353, 2e-5, 'reference'),
            ('point proton radius (fm)', number(t, r'point proton radius'), 1.94302, 2e-5, 'reference')]


def read_matrix(path):
    """Reads a square matrix stored as its dimension (int32) and its elements (float64)."""
    with open(path, 'rb') as f:
        d = int(np.fromfile(f, np.int32, 1)[0])
        return np.fromfile(f, np.float64, d * d).reshape(d, d)


def test_tnf(threads):
    """N2LO three-nucleon force between the antisymmetric oscillator states (N <= 6, J = 1/2+): two routes"""
    exe = os.path.join(ROOT, 'hobasis', 'a3_tnf')
    cfp = os.path.join(OUT, 'cfp')            # the states are computed here, not in the folders of the calculations
    w = {}
    for mode in ('table', 'direct'):
        out = os.path.join(OUT, 'tnf_%s.bin' % mode)
        run('tnf_' + mode, [exe, '24', '6', '1', '0', out, '-0.38595', '5', '64', mode, cfp], OUT, threads)
        w[mode] = read_matrix(out)
    a = w['table']
    # The antisymmetric states of one N are fixed up to a rotation, which depends on compiler and library: only
    # quantities that do not depend on the basis are compared (the state with N = 0 is unique, hence W(1,1)).
    e = np.linalg.eigvalsh(0.5 * (a + a.T))
    return [('dimension', a.shape[0], 34, 0, 'reference'),
            ('W(1,1) (MeV)', a[0, 0], 1.1895434609, 1e-9, 'reference'),
            ('trace of W (MeV)', np.trace(a), 8.4284856282, 1e-9, 'reference'),
            ('Frobenius norm of W (MeV)', np.linalg.norm(a), 10.9366514713, 1e-9, 'reference'),
            ('lowest eigenvalue of W (MeV)', e[0], -2.7069989182, 1e-9, 'reference'),
            ('largest eigenvalue of W (MeV)', e[-1], 10.1975608064, 1e-9, 'reference'),
            ('asymmetry of W (MeV)', np.abs(a - a.T).max(), 0.0, 1e-12, 'identity'),
            ('table route - direct route (MeV)', np.abs(a - w['direct']).max(), 0.0, 1e-11, 'identity')]


HB2M = 197.327**2 / 938.918       # hbar^2/m in MeV fm^2 (faddeev/src/kinds.f90)
OMEGA = 20.0                      # oscillator energy of the tests 'osc...' in MeV


def phi3(name, threads, A, twoJ, twoT, twoMT, N, strength=1.0, v0=0.0, mode="mode='dense'"):
    """Phi_3 of A nucleons bound by the oscillator force (fpot = 'oscillator', directphi/src/h3mod.f90), then Phi_2,
    Phi_1 and the densities: logs of phi3_solve and phi3_dens.  The pair force strength * hbar omega rho^2 / A - v0
    gives the energy (N_0 + 3 (A - 1) / 2) hbar omega sqrt(strength) - v0 A (A - 1) / 2 and, for a ground state
    without quanta (N_0 = 0), the form factors <exp(i q.(R_n - R))> = exp(-(A - n) q^2 b^2 / (4 A n)),
    b^2 = hbar^2 / (m omega sqrt(strength))."""
    d, pre = os.path.join(ROOT, 'directphi'), os.path.join(OUT, name)
    common = ("ma=%d, twoJ=%d, par=%d, twoT=%d, ntot=%d, omega=%.1f, wcoul=0.0, fpot='oscillator:%r:%r', srg1='none',\n"
              " srg3='none', cfpdir='%s', towerdir='%s'"
              % (A, twoJ, N % 2, twoT, N, OMEGA, strength, v0, os.path.join(OUT, 'cfp'), os.path.join(OUT, 'tower')))
    with open(pre + '_solve.nml', 'w') as f:
        f.write("&run %s,\n out='%s', %s /\n" % (common, pre, mode))
    with open(pre + '_dens.nml', 'w') as f:
        f.write("&run %s,\n twoMT=%d, phi='%s_phi.bin', out='%s', qmom=.true., pair=.true., single=.true. /\n"
                % (common, twoMT, pre, pre))
    return (run(name + '_solve', [os.path.join(d, 'phi3_solve'), pre + '_solve.nml'], d, threads),
            run(name + '_dens', [os.path.join(d, 'phi3_dens'), pre + '_dens.nml'], d, threads))


def form_factors(text, A, strength, tol):
    """rows for <exp(i q.(R_n - R))> at q = 0.5, 1, 2, 3 fm^-1 of every n in the log of phi3_dens"""
    rows = []
    b2 = HB2M / (OMEGA * strength**0.5)
    for n, values in re.findall(r'<exp\(i q\.\(R_(\d) - R\)\)> at q = 0, 0\.5, 1, 2, 3 fm\^-1:((?:\s+[-+]?\d+\.\d+){5})', text):
        n = int(n)
        for q, v in zip((0.5, 1.0, 2.0, 3.0), values.split()[1:]):
            rows.append(('<exp(i q.(R_%d - R))>, q = %.1f fm^-1' % (n, q), float(v),
                         float(np.exp(-(A - n) * q * q * b2 / (4.0 * A * n))), tol, 'exact'))
    if len(rows) != 4 * min(3, A - 1):
        raise RuntimeError('form factors of %d clusters in the log, expected %d' % (len(rows) // 4, min(3, A - 1)))
    return rows


def consistency(t):
    """rows for the relations between Phi_3, Phi_2 and Phi_1 in the log of phi3_dens"""
    return [('largest |S Phi_2 - Phi_3|', number(t, r'largest \|S Phi_2 - Phi_3\| ='), 0.0, 1e-12, 'identity'),
            ('largest |S Phi_1 - Phi_2|', number(t, r'largest \|S Phi_1 - Phi_2\|'), 0.0, 1e-12, 'identity'),
            ('<T> from rho_2 - <T> from rho_3 (MeV)', number(t, r'<T> from rho_2:.*difference to rho_3'), 0.0, 1e-9, 'identity'),
            ('<T> from Phi_1 - <T> from rho_3 (MeV)', number(t, r'<T> from Phi_1:.*difference to rho_3'), 0.0, 1e-9, 'identity')]


def test_osc3(threads):
    """Three nucleons (J = 1/2+, T = 1/2) with the oscillator force, N <= 4: Phi_3 is the wave function, P = 1"""
    s, t = phi3('osc3', threads, 3, 1, 1, -1, 4)
    return ([('E (MeV)', number(s, r'H = h3 on V \(dimension\s+\d+\): lowest'), 3.0 * OMEGA, 1e-9, 'exact'),
             ('<T> from rho_3 (MeV)', number(t, r'<T> from rho_3:'), 1.5 * OMEGA, 1e-6, 'exact')]
            + consistency(t) + form_factors(t, 3, 1.0, 1e-9))


def test_osc4(threads):
    """Four nucleons (J = 0+, T = 0) with the oscillator force: N <= 4 by matrices; strength 1.44, N <= 8 by Lanczos"""
    s, t = phi3('osc4', threads, 4, 0, 0, 0, 4)
    rows = [('E (MeV)', number(s, r'H on the space Q = 1 \(dimension\s+\d+\): lowest'), 4.5 * OMEGA, 1e-9, 'exact'),
            # number of antisymmetric states of four nucleons with N <= 4
            ('dimension of the space Q = 1', number(s, r'H on the space Q = 1 \(dimension', 0, r'(\d+)'), 20, 0, 'reference'),
            ('eigenvalues of Q: distance to 0 and 1', number(s, r'largest distance to these values'), 0.0, 1e-12, 'identity'),
            ('|P^2 - P|', number(s, r'\|P\^2 - P\|'), 0.0, 1e-12, 'identity')]
    rows += consistency(t) + form_factors(t, 4, 1.0, 1e-9)
    # strength 1.44: the ground state has components in every N.  The Lanczos iteration needs a bound state:
    # v0 = 30 MeV, E -> 4.5 * 20 * 1.2 - 6 * 30 = -72 MeV
    s, t = phi3('osc4c', threads, 4, 0, 0, 0, 8, 1.44, 30.0, "mode='lanczos', nlanc=200, tol=1.0e-9")
    e = number(s, r'E after\s+\d+ iterations:')
    return rows + [('strength 1.44, N <= 8, Lanczos: E (MeV)', e, -71.99999925, 2e-8, 'reference'),
                   ('strength 1.44, N <= 8, Lanczos: E (MeV)', e, 4.5 * OMEGA * 1.2 - 180.0, 2e-6, 'exact'),
                   ('strength 1.44: E from rho_3 - E (MeV)', number(t, r'E from rho_3:') - e, 0.0, 1e-7, 'identity')
                   ] + consistency(t) + form_factors(t, 4, 1.44, 2e-5)


def test_osc6(threads):
    """Six nucleons (J = 1+, T = 0) with the oscillator force, N <= 2: eigenvalues of Q, projector, energy"""
    s, t = phi3('osc6', threads, 6, 2, 0, 0, 2)
    return [('E (MeV)', number(s, r'H on the space Q = 1 \(dimension\s+\d+\): lowest'), 9.5 * OMEGA, 1e-9, 'exact'),
            # number of antisymmetric states of six nucleons with J = 1+, T = 0 and N = 2
            ('dimension of the space Q = 1', number(s, r'H on the space Q = 1 \(dimension', 0, r'(\d+)'), 3, 0, 'reference'),
            ('eigenvalues of Q: distance to the q_m', number(s, r'largest distance to these values'), 0.0, 1e-12, 'identity'),
            ('|P^2 - P|', number(s, r'\|P\^2 - P\|'), 0.0, 1e-12, 'identity'),
            ('<T> from rho_3 (MeV)', number(t, r'<T> from rho_3:'), 4.75 * OMEGA, 1e-6, 'exact')] + consistency(t)


def phin(name, threads, A, nact, twoJ, twoT, N, strength=1.0, v0=0.0, mode="mode='dense'"):
    """phi3_solve for A nucleons bound by the oscillator force, split into nact active nucleons and A - nact
    spectators -> text of the log"""
    d, pre = os.path.join(ROOT, 'directphi'), os.path.join(OUT, name)
    with open(pre + '_solve.nml', 'w') as f:
        f.write("&run ma=%d, nact=%d, twoJ=%d, par=%d, twoT=%d, ntot=%d, omega=%.1f, wcoul=0.0, fpot='oscillator:%r:%r',\n"
                " srg1='none', srg3='none', cfpdir='%s', towerdir='%s',\n out='%s', %s /\n"
                % (A, nact, twoJ, N % 2, twoT, N, OMEGA, strength, v0, os.path.join(OUT, 'cfp'),
                   os.path.join(OUT, 'tower'), pre, mode))
    return run(name + '_solve', [os.path.join(d, 'phi3_solve'), pre + '_solve.nml'], d, threads)


def test_oscn(threads):
    """Other splits n | A - n with the oscillator force: 8 nucleons as 4 | 4, 6 as 4 | 2 against 3 | 3, 10 as 5 | 5"""
    lanczos = "mode='lanczos', nlanc=200, tol=1.0e-9"
    s = phin('osc8', threads, 8, 4, 0, 0, 4)
    rows = [('4 | 4, N <= 4: E (MeV)', number(s, r'H on the space Q = 1 \(dimension\s+\d+\): lowest'), 14.5 * OMEGA, 1e-9, 'exact'),
            # number of antisymmetric states of eight nucleons with J = 0+, T = 0 and N = 4
            ('4 | 4: dimension of the space Q = 1', number(s, r'H on the space Q = 1 \(dimension', 0, r'(\d+)'), 5, 0, 'reference'),
            ('4 | 4: eigenvalues of Q: distance to the Q_k', number(s, r'largest distance to these values'), 0.0, 1e-12, 'identity'),
            ('4 | 4: |P^2 - P|', number(s, r'\|P\^2 - P\|'), 0.0, 1e-12, 'identity'),
            ('4 | 4: projector with the exchange W - P', number(s, r'against P: largest difference'), 0.0, 1e-12, 'identity')]
    # strength 1.44 mixes the shells, so that the cluster Hamiltonian of four nucleons is tested between them
    e33 = number(phin('osc6_33', threads, 6, 3, 2, 0, 4, 1.44, 30.0, lanczos), r'E after\s+\d+ iterations:')
    e42 = number(phin('osc6_42', threads, 6, 4, 2, 0, 4, 1.44, 30.0, lanczos), r'E after\s+\d+ iterations:')
    rows.append(('6 nucleons, N <= 4: E of 4 | 2 - E of 3 | 3 (MeV)', e42 - e33, 0.0, 1e-7, 'identity'))
    # ten nucleons, lowest shell only: tables of five nucleons with N <= 5, v0 = 15 MeV, E = 19.5 * 20 - 45 * 15
    s = phin('osc10', threads, 10, 5, 6, 0, 6, 1.0, 15.0, lanczos)
    rows += [('5 | 5, N <= 6: E (MeV)', number(s, r'E after\s+\d+ iterations:'), 19.5 * OMEGA - 675.0, 1e-8, 'exact'),
             ('5 | 5: |Q phi - phi|', number(s, r'\|Q phi - phi\|:'), 0.0, 1e-11, 'identity')]
    return rows


def ends(name, cmd, cwd, threads):
    """Runs a program that may stop with an error; -> (exit status, text of the log with the standard error)."""
    log = os.path.join(OUT, name + '.log')
    with open(log, 'w') as f:
        rc = subprocess.run(cmd, cwd=cwd, env=dict(os.environ, OMP_NUM_THREADS=str(threads)), stdout=f,
                            stderr=subprocess.STDOUT).returncode
    return rc, read_text(log)


def test_checks(threads):
    """Solver and density programs: warning without convergence, stop without a state, tables and files that do not fit"""
    d = os.path.join(ROOT, 'directphi')
    solve, dens, export = (os.path.join(d, x) for x in ('phi3_solve', 'phi3_dens', 'rho3_export'))
    few = "mode='lanczos', nlanc=2, tol=1.0e-9"
    t = phin('chk_few', threads, 6, 3, 2, 0, 4, 1.44, 30.0, few)
    rows = [('nlanc reached: lines WARNING: not converged', len(re.findall('^ WARNING: not converged:', t, re.M)), 1, 0, 'rule')]
    # eight nucleons need four quanta
    try:
        phin('chk_none', threads, 8, 4, 0, 0, 2, 1.44, 30.0, few)
        stopped = 0
    except RuntimeError:
        stopped = int('no antisymmetric state' in read_text(os.path.join(OUT, 'chk_none_solve.log')))
    rows.append(('model space without a state: stops', stopped, 1, 0, 'rule'))
    # seven nucleons: phi3_dens numbers the channels of the four spectators in another way than phi3_solve
    s, t = phi3('chk_a7', threads, 7, 3, 1, 1, 5, 1.44, 30.0, "mode='lanczos', nlanc=200, tol=1.0e-9")
    rows.append(('7 nucleons, N <= 5: E from rho_3 - E (MeV)', number(t, r'E from rho_3:') - number(s, r'E after\s+\d+ iterations:'),
                 0.0, 1e-7, 'identity'))
    # tables of four nucleons made with other three-nucleon states (here: another sign of some) are made again
    e = number(phin('chk_t1', threads, 6, 4, 2, 0, 4, 1.44, 30.0, few.replace('=2,', '=200,')), r'E after\s+\d+ iterations:')
    cfp = os.path.join(OUT, 'cfp_sign')
    shutil.rmtree(cfp, ignore_errors=True)
    shutil.copytree(os.path.join(OUT, 'cfp'), cfp)
    for f in glob.glob(os.path.join(cfp, 'cfp_T1_N[234]_*.bin')):
        a = np.fromfile(f, np.uint8)
        rows_, states = np.frombuffer(a[:8].tobytes(), np.int32)
        m = np.frombuffer(a[8:].tobytes(), np.float64).reshape(states, rows_).copy()
        m[:1] *= -1.0
        with open(f, 'wb') as out:
            out.write(a[:8].tobytes() + m.tobytes())
    text = read_text(os.path.join(OUT, 'chk_t1_solve.nml')).replace(os.path.join(OUT, 'cfp') + "'", cfp + "'")
    nml = os.path.join(OUT, 'chk_t2_solve.nml')
    with open(nml, 'w') as f:
        f.write(text.replace('chk_t1', 'chk_t2'))
    t = run('chk_t2_solve', [solve, nml], d, threads)
    shutil.rmtree(os.path.join(OUT, 'tower'), ignore_errors=True)       # it now belongs to the states of cfp_sign
    rows += [('other three-nucleon states: tables made again', int('were made again' in t), 1, 0, 'rule'),
             ('other three-nucleon states: change of E (MeV)', number(t, r'E after\s+\d+ iterations:') - e, 0.0, 1e-8, 'identity')]
    # moments of rho_3(q) without blocks, as an interrupted run of an older version left them, are refused
    pre = os.path.join(OUT, 'chk_q')
    phi3('chk_q', threads, 4, 0, 0, 0, 4, 1.44, 30.0, few.replace('=2,', '=200,'))
    text = read_text(pre + '_dens.nml').replace('pair=.true., single=.true.', 'stream=.true.')
    with open(pre + '3.nml', 'w') as f:
        f.write(text)
    run('chk_q3', [dens, pre + '3.nml'], d, threads)
    cmd = [export, pre + '_rho.bin', 'none', 'none', pre + '_nat', 'nat', '1e-12', os.path.join(OUT, 'cfp'), pre + '_rhoq_n3.bin']
    good = ends('chk_export', cmd, d, threads)[0]
    with open(pre + '_rhoq_n3.bin', 'r+b') as f:
        f.seek(40)
        f.write(bytes(4))
    bad, t = ends('chk_export0', cmd, d, threads)
    rows += [('rho3_export: exit status', good, 0, 0, 'rule'),
             ('rho3_export without blocks: stops', int(bad != 0 and 'no blocks' in t), 1, 0, 'rule')]
    return rows


def test_driver(threads):
    """generateDens.py without programs: when a step is repeated, names of potentials, warnings, list of the programs"""
    sys.path.insert(0, ROOT)
    import generateDens as g
    top = os.path.join(OUT, 'driver')
    shutil.rmtree(top, ignore_errors=True)
    os.makedirs(top)
    out, log, link = (os.path.join(top, x) for x in ('out', 'log', 'link'))

    def runs(key, cmd='echo run >> count; echo %s > out', force=False):
        """Number of runs of the step so far after one more call with this key."""
        with contextlib.redirect_stdout(io.StringIO()):
            try:
                g.step('test', ['sh', '-c', cmd.replace('%s', str(key))], top, log, [out], dict(os.environ), force, dict(k=key))
            except SystemExit:
                pass
        return len(read_text(os.path.join(top, 'count')).split())
    rows = [('step: first call', runs(1), 1, 0, 'rule'), ('step: same key', runs(1), 1, 0, 'rule')]
    os.link(out, link)
    rows += [('step: other key', runs(2), 2, 0, 'rule'),
             ('step: published file unchanged', int(read_text(link)), 1, 0, 'rule'),
             ('step: --force', runs(2, force=True), 3, 0, 'rule')]
    runs(3, 'echo run >> count; echo part > out; exit 1')
    rows += [('step: failed run leaves no output', int(os.path.exists(out)), 0, 0, 'rule')]
    runs(3)
    os.remove(log + '.key')
    rows += [('step: output of unknown origin', runs(3), 6, 0, 'rule')]
    tags = []
    for name in 'ab':
        os.makedirs(os.path.join(top, name))
        g.write_text(os.path.join(top, name, 'v.bin'), name)
        tags.append(g.potential_tag('v', os.path.join(top, name, 'v.bin'), True))
    par = dict(Lambda_MeV=None, nn_potential_label='my lambda', nn_potential_sha256='0123456789abcdef')
    make = read_text(os.path.join(ROOT, 'directphi', 'Makefile'))
    rows += [('two potentials with one file name: names', len(set(tags)), 2, 0, 'rule'),
             ('potential in the name of a density file', int(g.forces_name(par) == 'potential-0123456789+3nfN2LO-lambda450'), 1, 0, 'rule'),
             ('warnings of a log', len(g.warnings_of(' x\n WARNING: not converged: y\n WARNING: not converged: y\n')), 1, 0, 'rule'),
             ('programs of directphi/Makefile not checked by build', len(set(re.search(r'^all: (.*)', make, re.M).group(1).split())
              ^ set([b[2] for b in g.BUILD if b[0] == 'directphi'][0])), 0, 0, 'rule')]
    # settings that do not fit are refused before anything else is done
    wrong = ('density 3He --Nmax 4 --energy 60 --angles 90', 'density 6Li --n 2', 'density 6Li --set pub', 'phi 6Li --omega -16',
             'density 6Li --angles 40.5', 'density 4He --energy 133', 'density 6Li --phi x.h5 --Nmax 6',
             'phi 6Li --srg-direct --srg-omega 32', 'phi 4He --threads 0')
    done = [subprocess.run([sys.executable, os.path.join(ROOT, 'generateDens.py'), *x.split()], capture_output=True, text=True,
                           stdin=subprocess.DEVNULL) for x in wrong]
    rows.append(('settings that do not fit: refused', sum(r.returncode != 0 and 'generateDens.py ' in r.stderr for r in done), len(wrong),
                 0, 'rule'))
    return rows


def test_construct(threads):
    """construct: a density of the store is used only for the same kinematics and the same wave-function file"""
    exe = os.path.join(ROOT, 'construct', 'construct')
    if not os.path.isfile(exe):
        print('  construct/construct is not built (it needs the folder DensityScattering): no comparison')
        return []
    wfdir, store = os.path.join(OUT, 'construct_wf'), os.path.join(OUT, 'construct_store')
    for d in (wfdir, store):
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
    # 3He with the Reid soft-core potential on small meshes, pair states with j <= 1
    faddeev('construct_3He', "nucleus = '3He', pot = 'RSC', j12max = 1, e1 = -8.0, e2 = -6.0, np1 = 24, np2 = 8, nq1 = 20, "
                             "nq2 = 6, nx = 12, npo1 = 12, npo2 = 4, nqo1 = 14, nqo2 = 4, nxo = 12, jout = 1, "
                             "full_wf = .true., write_files = .true.", threads)
    wf = os.path.join(OUT, 'construct_3He_full.wf')
    link = os.path.join(wfdir, 'sms450_3He_fit_full.wf')
    os.symlink(wf, link)

    def rho1(name, energy, *options):
        """log of a run of construct for rho_1 at this energy (text of the option) and 59.98 degrees"""
        return run('construct_' + name, ['/usr/bin/env', 'GENDENS_WFDIR=' + wfdir, exe, '--energy', energy, '--angle', '59.98',
                                         '--Z', '2', '--N', '1', '--n', '1', '--leb', '50', '--store', store, *options],
                   OUT, threads)

    def f1bp(text):
        """sum of the diagonal elements of rho_1 for the proton"""
        return number(text, r'proton f1bp =')

    # The names in the store have the energy with three decimals: the density saved at the first energy is found at the
    # second one, does not belong to it and must not enter the result.
    saved = rho1('save', '131.8570188509', '--save-rho')
    again = rho1('again', '131.8570188509')
    rounded = rho1('rounded', '131.857')
    fresh = rho1('fresh', '131.857', '--fresh')
    # another wave function under the same label: all amplitudes times 1/2, rho_1 times 1/4
    os.remove(link)
    with open(wf, 'rb') as f:
        head = f.read(16)
        nmesh, nq, nch = np.frombuffer(head, np.int32)[1:]
        rest = f.read()
    psi = 8 * nmesh * nq * nch                                   # bytes of psi, the last record of the file
    with open(link, 'wb') as f:
        f.write(head + rest[:-psi] + (0.5 * np.frombuffer(rest[-psi:], np.float64)).tobytes())
    changed = rho1('changed', '131.8570188509')
    read, rejected = 'constructRho: read', 'constructRho: not usable'
    return [('same energy: densities read from the store', again.count(read), 1, 0, 'identity'),
            ('same energy: f1bp - f1bp of the first run', f1bp(again) - f1bp(saved), 0.0, 1e-8, 'identity'),
            ('rounded energy: stored densities rejected', rounded.count(rejected), 1, 0, 'identity'),
            ('rounded energy: f1bp - f1bp with --fresh', f1bp(rounded) - f1bp(fresh), 0.0, 2e-8, 'identity'),
            ('wave function / 2: densities read', changed.count(read), 0, 0, 'identity'),
            ('wave function / 2: f1bp - f1bp / 4', f1bp(changed) - 0.25 * f1bp(saved), 0.0, 2e-8, 'identity')]


def test_convergence(threads):
    """fad3n: a solve that has not converged ends with status 0, files and warnings; wrong input is an error"""
    small = ("np1 = 16, np2 = 8, nq1 = 16, nq2 = 6, nx = 10, npo1 = 12, npo2 = 6, nqo1 = 12, nqo2 = 6, nxo = 10, "
             "interp_mode = 4, nucleus = '3H'")

    def warned(text, kind):
        """number of warnings of this kind: after the energy search, at the end of the output and on standard error"""
        return len(re.findall('^ WARNING: %s:' % kind, text, re.M))

    def refused(name, namelist, reason):
        """1 if the solver stops at this input with this text"""
        nml = os.path.join(OUT, name + '.nml')
        with open(nml, 'w') as f:
            f.write('&input %s, %s /\n' % (small, namelist))
        rc, text = ends(name, [os.path.join(ROOT, 'faddeev', 'fad3n_tnf'), nml], OUT, threads)
        return int(rc != 0 and reason in text)

    files = [os.path.join(OUT, 'conv_rsc_' + x) for x in ('faddeev.wf', 'full.wf', 'channels.txt')]
    for f in files:
        if os.path.exists(f):
            os.remove(f)
    # faddeev() raises an error if the exit status is not 0
    t = faddeev('conv_rsc', small + ", pot = 'RSC', itmax = 1", threads)
    rows = [('itmax = 1: warnings, not converged', warned(t, 'not converged'), 3, 0, 'rule'),
            ('itmax = 1: warnings, not a bound state', warned(t, 'not a bound state'), 0, 0, 'rule'),
            ('itmax = 1: files written', sum(os.path.exists(f) for f in files), 3, 0, 'rule'),
            ('itmax = 1: unfinished files', len(glob.glob(os.path.join(OUT, 'conv_rsc_*.part*'))), 0, 0, 'rule')]
    s = small + ", l12max = 0, full_wf = .false."
    t = faddeev('conv_kmax', s + ", pot = 'MT13', kmax = 2, itmax = 3", threads)
    rows.append(('kmax = 2: warnings, energy search and Arnoldi', warned(t, 'not converged'), 6, 0, 'rule'))
    # no force: the kernel is zero, and the Krylov space is closed after one step
    t = faddeev('conv_zero', s + ", pot = 'ZERO'", threads)
    rows += [('no force: warnings, not converged', warned(t, 'not converged'), 3, 0, 'rule'),
             ('no force: numbers that are not finite', len(re.findall('nan|infinity', t.lower())), 0, 0, 'rule')]
    # between the two-body bound state and zero
    t = faddeev('conv_unbound', s + ", pot = 'MT13', e1 = -1.5, e2 = -1.0, itmax = 2", threads)
    rows.append(('E above the deuteron: warnings, not a bound state', warned(t, 'not a bound state'), 3, 0, 'rule'))
    t = faddeev('conv_good', s + ", pot = 'MT13'", threads)
    rows += [('converged: warnings', len(re.findall('WARNING', t)), 0, 0, 'rule'),
             ('three-nucleon force named in the log', int('force linked: N2LO (tnf_mod.f90), not used' in t), 1, 0, 'rule'),
             ('interp_mode = 5: stops', refused('conv_mode', 'interp_mode = 5', 'interp_mode must be'), 1, 0, 'rule'),
             ('mesh_only without meshfile: stops', refused('conv_mesh', 'mesh_only = .true.', 'meshfile'), 1, 0, 'rule')]
    return rows


def write_potential(path, mesh, charges=(-1, 0, 1)):
    """Potential file of SPEC.md Sec. 3 on radial_mesh(*mesh) with a separable attraction in 1S0 (charge states 'charges',
    5 % weaker for np) and in 3S1-3D1."""
    np1, np2, p1, p2, p3 = mesh
    x, y = np.polynomial.legendre.leggauss(np1)[0], np.polynomial.legendre.leggauss(np2)[0]
    p = np.append((1.0 + x) / (1.0 / p1 - (1.0 / p1 - 2.0 / p2) * x), 0.5 * (p3 + p2) + 0.5 * (p3 - p2) * y)
    s = np.exp(-(p / 1.5)**2)
    sd = np.append(s, 0.1 * p**2 * s)
    with open(path, 'wb') as f:
        f.write(struct.pack('<i', len(p)) + p.tobytes() + struct.pack('<i', len(charges) + 1))
        for mt in charges:
            f.write(struct.pack('<7i', 0, 0, 1, mt, 1, 0, -1) + (-(60.0 if mt else 57.0) * np.outer(s, s)).tobytes())
        f.write(struct.pack('<7i', 1, 1, 0, 0, 2, 0, 2) + (-90.0 * np.outer(sd, sd)).tobytes())


def rotate_states(path):
    """Other three-nucleon states for a block of the folder cfp: a rotation of its columns, which no label shows."""
    head = np.fromfile(path, np.int32, 2)
    c = np.fromfile(path, np.float64, offset=8).reshape(head[1], head[0])
    q = np.linalg.qr(np.random.default_rng(1).normal(size=(head[1], head[1])))[0]
    with open(path, 'wb') as f:
        f.write(head.tobytes() + (q @ c).tobytes())


def test_srg(threads):
    """SRG chain with a separable force, N <= 6: trailers, charge states, evolution, conversion, three-nucleon states"""
    hob, d = os.path.join(ROOT, 'hobasis'), os.path.join(ROOT, 'directphi')
    top = os.path.join(OUT, 'srg')
    shutil.rmtree(top, ignore_errors=True)
    os.makedirs(top)
    cfp, cfp2 = os.path.join(top, 'cfp'), os.path.join(top, 'cfp2')

    def at(name):
        """path of a file of this test"""
        return os.path.join(top, name + '.bin')

    def stops(name, cmd, reason, out):
        """1 if the program ends with an error and this text and leaves no file 'out'"""
        rc, text = ends('srg_' + name, cmd, OUT, threads)
        return int(rc != 0 and reason in text and not os.path.exists(out))

    # NN force: charge average, evolution on a small mesh with the trailer behind the blocks
    fine, third = (200, 48, 5.0, 10.0, 36.0), '0.3333333333333333'
    write_potential(at('bare'), fine)
    write_potential(at('nonn'), fine, (0, 1))
    write_potential(at('small'), (16, 6, 1.0, 5.0, 18.0))
    avg = os.path.join(hob, 'vnn_avg')
    run('srg_avg', [avg, at('bare'), at('avg'), third, third, third], OUT, threads)
    rows = [('charge average without nn blocks: stops',
             stops('avg0', [avg, at('nonn'), at('avg0'), third, third, third], 'mt = -1, 0 and 1', at('avg0')), 1, 0, 'rule')]
    run('srg_nn', [os.path.join(ROOT, 'srg', 'srg_nn'), at('small'), '2.5', at('evolved'), at('u'), '16', '6', '1', '5', '18'],
        OUT, threads)
    with open(at('evolved'), 'rb') as f:
        tail = f.read()[os.path.getsize(at('small')):]
    crc = zlib.crc32(np.fromfile(at('small'), np.uint8))
    rows += [('evolved potential: trailer', int(tail == struct.pack('<8sq8sd', b'SRG-src1', crc, b'SRG-lam1', 2.5)), 1, 0, 'rule')]

    # force matrix with its trailer; evolution with the matrix, without the trailer, and at another omega
    run('srg_tnf', [os.path.join(hob, 'a3_tnf'), '24', '6', '1', '0', at('tnf'), '-0.3', '5', '48', 'table', cfp], OUT, threads)
    n = read_matrix(at('tnf')).shape[0]
    with open(at('tnf'), 'rb') as f:
        whole = f.read()
    trailer = struct.unpack('<8s4i4d', whole[4 + 8 * n * n:])
    with open(at('tnf_old'), 'wb') as f:
        f.write(whole[:4 + 8 * n * n])
    rows.append(('force matrix: trailer', int(trailer == (b'TNF-par1', 6, 1, 0, 0, 24.0, -0.3, 0.8918, 450.0)), 1, 0, 'rule'))

    def evolve(name, omega, nlow, tnf):
        """command of a3_srg_t for J = 1/2+, T = 1/2, N <= 6"""
        return [os.path.join(d, 'a3_srg_t'), omega, '6', '1', '0', '1', '1.88', at('avg'), nlow, at(name), tnf, '1e-9', 'dp5', cfp]
    t = run('srg_a3', evolve('full', '24', '6', at('tnf')), OUT, threads)
    old = run('srg_a3_old', evolve('low', '24', '4', at('tnf_old')), OUT, threads)
    rows += [('evolved - bare lowest eigenvalue (MeV)', number(t, r'evolved Hamiltonian: lowest eigenvalue')
              - number(t, r'bare Hamiltonian: lowest eigenvalue'), 0.0, 1e-7, 'identity'),
             ('force matrix without trailer: noted', old.count('has no trailer'), 1, 0, 'rule'),
             ('force matrix of another omega: stops',
              stops('a3_omega', evolve('other', '25', '6', at('tnf')), 'made for another', at('other')), 1, 0, 'rule')]

    # conversion: to the same omega it changes nothing; the states are compared for all stored rows, here N = 5, 6 > NV.
    # The same potential stands in for the evolved one: with its trailer, with another lambda, with another bare potential
    with open(at('avg'), 'rb') as f:
        whole = f.read()
    crc = zlib.crc32(whole)
    for name, source, lam in (('evo', crc, 1.88), ('evo_lam', crc, 2.0), ('evo_src', crc + 1, 1.88)):
        with open(at(name), 'wb') as f:
            f.write(whole + struct.pack('<8sq8sd', b'SRG-src1', source, b'SRG-lam1', lam))

    def convert(name, source, omega, nlow, folder, pot='evo'):
        """command of a3_freqconv with NV = 4"""
        return [os.path.join(d, 'a3_freqconv'), at(source), omega, at(pot), at(name), nlow, '4', folder]
    t = run('srg_conv', convert('same', 'full', '24', '4', cfp), OUT, threads)
    pair = re.search(r'converted\s+(\S+), source\s+(\S+) MeV', t)
    run('srg_conv20', convert('conv', 'full', '20', '4', cfp), OUT, threads)
    shutil.copytree(cfp, cfp2)
    rotate_states(os.path.join(cfp2, 'cfp_T1_N6_L0_S1.bin'))
    rows += [('converted to the same omega: change of E (MeV)', float(pair.group(1)) - float(pair.group(2)), 0.0, 2e-8, 'identity'),
             ('states compared up to N', number(t, r'block folder up to N =', 0, r'(\d+)'), 6, 0, 'rule'),
             ('states of N = 6 rotated: stops',
              stops('conv_rot', convert('rot', 'full', '20', '4', cfp2), 'three-nucleon states', at('rot')), 1, 0, 'rule'),
             ('NLOW above the stored rows: stops',
              stops('conv_low', convert('high', 'low', '20', '6', cfp), 'NLOW above', at('high')), 1, 0, 'rule')]
    rows += [('evolved potential with another %s: conversion stops' % what,
              stops('conv_' + pot, convert(pot + '_conv', 'full', '20', '4', cfp, pot), reason, at(pot + '_conv')), 1, 0, 'rule')
             for what, pot, reason in (('lambda', 'evo_lam', 'lambda of the NN'), ('bare one', 'evo_src', 'another NN potential'))]
    # the bare potential of a file: by its checksum, and for a file without one by the lowest bare eigenvalue
    with open(at('full'), 'rb') as f:
        whole = f.read()
    with open(at('full_old'), 'wb') as f:
        f.write(whole[:-24])
    folder = os.path.join(top, 'set')
    os.makedirs(folder)
    shutil.copy(at('full'), os.path.join(folder, 'srg3_T1_J1p.bin'))
    check = [sys.executable, os.path.join(d, 'tools', 'check_srg3.py')]
    for pot, status in (('avg', 0), ('bare', 1)):
        for name in ('full', 'full_old'):
            rc = ends('srg_check_pot', [os.path.join(d, 'a3_srg_t'), 'check', at(name), '1', at(pot), at('tnf'), cfp], OUT, threads)[0]
            rows.append(('a3_srg_t check, %s with %s: refused' % (name, pot), int(rc != 0), status, 0, 'rule'))
        rc = ends('srg_check_folder', check + ['potential', folder, at(pot)], OUT, threads)[0]
        rows.append(('check_srg3.py potential with %s: refused' % pot, int(rc != 0), status, 0, 'rule'))
    # the files of the programs pass the check of the run scripts
    for what, args in (('a3_tnf', ['force', at('tnf'), '1', '0', '6', '24', '-0.3']),
                       ('a3_srg_t', ['srg', at('full'), '1', '0', '6', '6', '24', '1.88', '1']),
                       ('a3_freqconv', ['conv', at('conv'), at('full'), '4', '20'])):
        rows.append(('check_srg3.py, file of %s: status' % what, ends('srg_check', check + args, OUT, threads)[0], 0, 0, 'rule'))
    return rows + [('unfinished files', len(glob.glob(os.path.join(top, '**', '*.part*'), recursive=True)), 0, 0, 'rule')]


STUB = '''#!%s
"""Stands in for a3_tnf, a3_srg_t and a3_freqconv in the test of the run scripts: a file with 3 states and zeros."""
import os, struct, sys
name, a = os.path.basename(sys.argv[0]), sys.argv[1:]
if os.environ.get('FAIL') == name:
    sys.exit(1)
if name == 'a3_tnf':
    out, data = a[4], struct.pack('<i', 3) + bytes(72) + b'TNF-par1' + struct.pack(
        '<4i4d', int(a[1]), int(a[2]), int(a[3]), 0, float(a[0]), float(a[5]), 0.8918, 450.0)
elif name == 'a3_srg_t':
    out, data = a[8], struct.pack('<6i4d', int(a[2]), int(a[3]), int(a[1]), int(a[7]), 3, 3, float(a[0]), float(a[5]),
                                  -1.0, -1.0) + bytes(48 + 8 * 27)
else:
    with open(a[0], 'rb') as f:
        twoj, par, nmax, _, _, _, omega, lam, e0, _ = struct.unpack('<6i4d', f.read(56))
    out, data = a[3], struct.pack('<7i5di', -2, twoj, par, nmax, int(a[4]), 3, 3, float(a[1]), lam, e0, -1.0, omega,
                                  1) + bytes(48 + 8 * 27)
with open(out, 'wb') as f:
    f.write(data)
print(' flow; summary:')
'''


def test_scripts(threads):
    """run_srg_om.sh, run_freqconv.sh, check_srg3.py with stand-ins for the programs: which files are made again, failures"""
    top = os.path.join(OUT, 'scripts')
    d, src, conv = (os.path.join(top, x) for x in ('directphi', 'om24', 'om20'))
    shutil.rmtree(top, ignore_errors=True)
    os.makedirs(os.path.join(d, 'tools'))
    os.makedirs(os.path.join(top, 'hobasis'))
    for f in ('run_srg_om.sh', 'run_freqconv.sh', os.path.join('tools', 'check_srg3.py')):
        shutil.copy(os.path.join(ROOT, 'directphi', f), os.path.join(d, f))
    for f in (os.path.join(d, 'a3_srg_t'), os.path.join(d, 'a3_freqconv'), os.path.join(top, 'hobasis', 'a3_tnf')):
        with open(f, 'w') as out:
            out.write(STUB % sys.executable)
        os.chmod(f, 0o755)
    with open(os.path.join(top, 'local.env'), 'w') as f:
        f.write('PYTHON=%s\n' % sys.executable)
    evolve = ['/usr/bin/env', 'SRG_CUTS=stock', 'sh', os.path.join(d, 'run_srg_om.sh'), '24', '1', '', src]
    convert = ['sh', os.path.join(d, 'run_freqconv.sh'), src, '20', conv, '1']

    def script(cmd):
        """(exit status, number of files made again) of a run of a script"""
        rc, text = ends('scripts_run', cmd, OUT, threads)
        return rc, text.count('is made again: ')

    def accepted(*args):
        """1 if check_srg3.py accepts the file"""
        rc, text = ends('scripts_check', [sys.executable, os.path.join(d, 'tools', 'check_srg3.py'), *args], OUT, threads)
        if rc != 0 and (rc != 1 or not text or 'Traceback' in text):
            raise RuntimeError('check_srg3.py failed: %s' % text)
        return int(rc == 0)

    def count(folder):
        """number of SRG files in the folder"""
        return len(glob.glob(os.path.join(folder, 'srg3_T[13]_J*.bin')))

    rows = [('run_srg_om.sh: status', script(evolve)[0], 0, 0, 'rule'), ('run_srg_om.sh: files', count(src), 20, 0, 'rule'),
            ('complete set: files made again', script(evolve)[1], 0, 0, 'rule')]
    good, force = os.path.join(src, 'srg3_T1_J1p.bin'), os.path.join(src, 'tnf_N36_J1p.bin')
    wanted = ['1', '0', '36', '20', '24', '1.88']
    rows.append(('check: the file wanted', accepted('srg', good, *wanted), 1, 0, 'rule'))
    for what, i, value in (('channel', 0, '3'), ('parity', 1, '1'), ('N cut', 2, '44'), ('stored rows', 3, '36'),
                           ('omega', 4, '32'), ('lambda', 5, '2')):
        rows.append(('check: other ' + what, accepted('srg', good, *wanted[:i], value, *wanted[i + 1:]), 0, 0, 'rule'))
    rows += [('check: force matrix', accepted('force', force, '1', '0', '36', '24', '-0.38595'), 1, 0, 'rule'),
             ('check: force matrix of another omega', accepted('force', force, '1', '0', '36', '32'), 0, 0, 'rule')]
    os.truncate(force, os.path.getsize(force) - 56)
    rows.append(('check: force matrix without trailer', accepted('force', force, '1', '0', '36', '24'), 1, 0, 'rule'))
    os.truncate(force, os.path.getsize(force) - 8)
    rows.append(('check: force matrix cut off', accepted('force', force, '1', '0', '36', '24'), 0, 0, 'rule'))
    # a file cut off, an empty one, and one of another omega under the name of the third; the damaged force matrix
    # belongs to the first one
    os.truncate(good, os.path.getsize(good) - 8)
    empty = os.path.join(src, 'srg3_T3_J5m.bin')
    os.truncate(empty, 0)
    with open(os.path.join(src, 'srg3_T1_J9p.bin'), 'r+b') as f:
        f.seek(24)
        f.write(struct.pack('<d', 25.0))
    rows += [('check: file cut off', accepted('srg', good, *wanted), 0, 0, 'rule'),
             ('check: empty file', accepted('srg', empty, '5', '1', '25', '20', '24', '1.88'), 0, 0, 'rule')]
    rc, again = script(evolve)
    rows += [('four bad files: status', rc, 0, 0, 'rule'), ('four bad files: files made again', again, 4, 0, 'rule'),
             ('afterwards: files made again', script(evolve)[1], 0, 0, 'rule')]
    os.remove(empty)
    rows += [('a3_srg_t fails: script fails', int(script(['/usr/bin/env', 'FAIL=a3_srg_t'] + evolve[1:])[0] != 0), 1, 0, 'rule'),
             ('source set incomplete: converted files', script(convert)[0] + count(conv), 19, 0, 'rule')]
    script(evolve)
    rows += [('run_freqconv.sh: status', script(convert)[0], 0, 0, 'rule'), ('run_freqconv.sh: files', count(conv), 20, 0, 'rule'),
             ('converted set: files made again', script(convert)[1], 0, 0, 'rule')]
    first = os.path.join(conv, 'srg3_T1_J1p.bin')
    rows.append(('check: converted file as one of a3_srg_t', accepted('srg', first, '1', '0', '36', '20', '20', '1.88'), 0, 0, 'rule'))
    os.truncate(first, 100)
    rows += [('converted file cut off: files made again', script(convert)[1], 1, 0, 'rule')]
    os.remove(first)
    return rows + [('a3_freqconv fails: script fails', int(script(['/usr/bin/env', 'FAIL=a3_freqconv'] + convert)[0] != 0), 1, 0,
                    'rule')]


OLD_FORTRAN = {      # construct of older Fortran -> regular expression for a statement in lower case, without strings
    'goto': r'\bgo *to\b', 'common block': r'^\s*common\b', 'equivalence': r'^\s*equivalence\b',
    'statement label': r'^\s*\d+\s+\w', 'implicit typing': r'^\s*implicit +(?!none)', 'data statement': r'^\s*data +\w',
    'entry, pause, assign': r'^\s*(entry|pause|assign)\b', 'include': r'^\s*include\b', 'external': r'\bexternal\b',
    'real*8 or double precision': r'\b(real|integer|complex|logical|character)\*\d|\bdouble +(precision|complex)\b',
    'kind as a literal number': r'\b(real|integer|complex)\s*\(\s*(kind\s*=\s*)?\d\s*\)|\d_[48]\b',
    'exponent d0': r'\d\.?\d*d[+-]?\d', '.eq. operators': r'\.(eq|ne|lt|le|gt|ge)\.',
    'unit number 5 or 6': r'\b(write|read|flush)\s*\(\s*[56]\s*[,)]', 'stop after an error': r'(?<!error )\bstop +\d'}
PROCEDURE = re.compile(r'^\s*((pure|impure|elemental|recursive|module)\s+)*'
                       r'(subroutine|((integer|real|logical|complex|character|type)\s*(\([^)]*\))?\s*)?function)\s+\w+')


def tracked(*patterns):
    """the tracked files that match the patterns"""
    out = subprocess.run(['git', '-C', ROOT, 'ls-files', *patterns], capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError('git ls-files failed: the test reads the tracked sources')
    return [os.path.join(ROOT, f) for f in out.stdout.split()]


def test_sources(threads):
    """Sources: free-form Fortran without constructs of older Fortran, lines of at most 132 columns, comments"""
    old, long_lines, bare, found = 0, 0, 0, []
    for path in tracked('*.f90'):
        lines = read_text(path).split('\n')
        level = 0                                        # > 0 inside an interface block, whose procedures are declarations
        for i, line in enumerate(lines):
            code = re.sub(r"'[^']*'|\"[^\"]*\"", "''", line).split('!')[0].lower()
            long_lines += len(line) > 132
            for name, pattern in OLD_FORTRAN.items():
                if re.search(pattern, code):
                    old += 1
                    found.append('%s:%d %s' % (os.path.relpath(path, ROOT), i + 1, name))
            level += bool(re.match(r'\s*(abstract\s+)?interface\b', code)) - bool(re.match(r'\s*end\s+interface\b', code))
            if level == 0 and PROCEDURE.match(code):
                last = i                                 # last line of the statement
                while lines[last].split('!')[0].rstrip().endswith('&'):
                    last += 1
                if not (lines[i - 1].lstrip().startswith('!') or '!' in line or lines[last + 1].lstrip().startswith('!')):
                    bare += 1
                    found.append('%s:%d no comment' % (os.path.relpath(path, ROOT), i + 1))
    for path in tracked('*.py'):
        if os.sep + 'port' + os.sep in path:             # nn/port is the code of its authors, kept unchanged
            continue
        src = read_text(path)
        lines = src.split('\n')
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and not node.name.startswith('__'):
                near = lines[node.lineno - 2].strip().startswith('#') or '#' in lines[node.lineno - 1] \
                    or lines[node.body[0].lineno - 2].strip().startswith('#')
                if not (ast.get_docstring(node) or near):
                    bare += 1
                    found.append('%s:%d no docstring' % (os.path.relpath(path, ROOT), node.lineno))
    with open(os.path.join(OUT, 'sources.log'), 'w') as f:
        f.write('\n'.join(found) + '\n')
    return [('statements of older Fortran', old, 0, 0, 'rule'), ('lines over 132 columns', long_lines, 0, 0, 'rule'),
            ('procedures without a comment', bare, 0, 0, 'rule')]


TESTS = {'mt13': test_mt13, 'mtv': test_mtv, 'rsc': test_rsc, 'tnf': test_tnf,
         'osc3': test_osc3, 'osc4': test_osc4, 'osc6': test_osc6, 'oscn': test_oscn, 'checks': test_checks,
         'driver': test_driver, 'construct': test_construct, 'convergence': test_convergence, 'srg': test_srg,
         'scripts': test_scripts, 'sources': test_sources}


def main():
    """Runs the tests chosen on the command line (default: all) and reports the failures."""
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--threads', type=int, default=min(os.cpu_count() or 1, 8))
    ap.add_argument('--only', nargs='+', choices=sorted(TESTS), help='tests to run (default: all)')
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    failed = 0
    for name in a.only or TESTS:
        t0 = time.time()
        print('%s: %s' % (name, TESTS[name].__doc__))
        try:
            rows = TESTS[name](a.threads)
        except RuntimeError as err:
            print('  FAILED  %s' % err)
            failed += 1
            continue
        for what, value, expected, tol, kind in rows:
            ok = abs(value - expected) <= tol
            failed += not ok
            print('  %-6s  %-42s %15.8g   %-10s %13.8g   |difference| %8.1e   tolerance %7.1e'
                  % ('ok' if ok else 'FAILED', what, value, kind, expected, abs(value - expected), tol))
        print('  %.1f s' % (time.time() - t0))
    print('%d comparison(s) failed' % failed if failed else 'all tests passed')
    return failed


if __name__ == '__main__':
    sys.exit(main())
