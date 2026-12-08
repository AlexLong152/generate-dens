#!/usr/bin/env python3
"""Regression tests that need no input files.

    python3 tests/run_tests.py [--threads N] [--only NAME ...]

Run after `generateDens.py build`.  Every test runs one of the compiled programs in tests/output/ and compares
numbers of its log (or of its output file) with a reference:

  reference   the value of this code (gfortran 13.3, 8 Dec 2026); the tolerance is the number of digits that a
              change of compiler, library or thread number may move
  literature  a published value; the tolerance is the accuracy of the meshes of the test (faddeev/README.md)
  identity    a relation that holds by construction (<H> = E, two routes to one matrix)

The exit status is the number of failed comparisons.  VALIDATION.md has the comparisons with the downloaded
densities, which need those files."""
import argparse
import os
import re
import subprocess
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'tests', 'output')
FLOAT = r'([-+]?\d+\.\d+(?:[eE][-+]?\d+)?)'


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
    return open(log).read()


def number(text, pattern, which=0):
    """the number that follows `pattern` (a regular expression) in the log; `which` selects the occurrence"""
    found = re.findall(pattern + r'\s*' + FLOAT, text)
    if len(found) <= which:
        raise RuntimeError('no line "%s" in the log' % pattern)
    return float(found[which])


def faddeev(name, namelist, threads):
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


TESTS = {'mt13': test_mt13, 'mtv': test_mtv, 'rsc': test_rsc, 'tnf': test_tnf}


def main():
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
