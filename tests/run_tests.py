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
import os
import re
import subprocess
import sys
import time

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
         'osc3': test_osc3, 'osc4': test_osc4, 'osc6': test_osc6, 'oscn': test_oscn, 'sources': test_sources}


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
