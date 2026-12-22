#!/usr/bin/env python3
"""
generateDens.py -- set-up, build and runs of the codes of this repository.

    python3 generateDens.py                    set-up on first use, then this text and the state of the repository
    python3 generateDens.py setup [--yes]      (re)do the set-up of this computer; --yes takes every proposed value
    python3 generateDens.py status             settings, programs and input files that exist
    python3 generateDens.py build [--clean] [FOLDER ...]         compile the programs (all folders by default)
    python3 generateDens.py phi NUCLEUS [options]                amplitudes Phi of a nucleus, stored once
    python3 generateDens.py density NUCLEUS [options]            densities from the stored Phi
    python3 generateDens.py list [NUCLEUS]                       stored Phi with their parameters and energies
    python3 generateDens.py show FILE                            every parameter stored with a Phi or a density file

The set-up runs by itself the first time the script is started on a computer.  It looks for the compiler, the
libraries and the Python modules, asks where the amplitudes Phi and the densities are to be written and how many
threads to use, and writes the answers to the file local.env in this folder.  The Makefiles and the run scripts read
that file; git ignores it.  This script needs only the standard library of Python until it reads or writes HDF5
files; for that it restarts itself with the interpreter PYTHON of the settings.

Phi is the state of the nucleus and does not depend on the probe or its kinematics.  It is calculated once per
nucleus, model space and interaction ('phi') and stored; every density at every energy and angle is made from the
stored Phi ('density').  Without --Nmax, 'density' takes the stored Phi with the largest N_max among those of its
set-up (below: the default set-up of the nucleus if no option names another).  If there is none, it proposes the
largest N_max that fits into the free memory of this computer and asks before it starts.

Target folders.  '{nucName}' stands for the nucleus (3H, 3He, 4He, 6Li); a relative path starts at this folder.
    PHI_DIR      default ./{nucName}-output
                 6Li-output/phi-N_max=8-omegaH=16-lambdaSRG=1.880-LambdaCut=450-srg3=from32-large.h5
    DENSITY_DIR  default ./{nucName}-output/densities
                 6Li-output/densities/twobody-6Li.060MeV-125deg. ... omegaH16-srg3=from32-large-phi3-qrev-back3N.h5
Namelists, logs and the files of the programs are in PHI_DIR/work/<parameters>/ (a cache: a step is
repeated when its output is missing or was made from another Phi or other settings, LOG.key).  Tables that are reused between runs (antisymmetric states, SRG files,
potentials) stay in the output/ folders of the codes.

A stored Phi is one HDF5 file (h5dump -A, h5py, or 'show'):
    /parameters   nucleus, quantum numbers, model space, interaction (files with their sha256), SRG, tables used
    /result       energy, binding energy, kinetic energy, residual, dimensions, memory, time; warnings of the solver (no
                  convergence, no bound state), if any
    /provenance   date, computer, threads, compiler, revision of this repository, command
    /files        the amplitudes exactly as the programs wrote them (4He, 6Li: phi3.bin, phi2.bin, phi1.bin; 3He,
                  3H: wavefunction.wf, next to the arrays psi, p12, p3, ... of phi/phi_io.py)
    /text         inputs and logs of the programs
A density file carries the parameters of its Phi and its own kinematics: as the attribute 'generateDens' of an HDF5
file, as FILE.json next to a file in another format.

One method for every nucleus: Phi_3 is solved for, Phi_2 and Phi_1 follow from it, and each density from its Phi.
The table NUCLEI of this script says how Phi_3 is obtained and, with that, whether the forces are evolved by the SRG:
    3He, 3H   three nucleons: Phi_3 is the wave function, from the Faddeev equation in momentum space with the bare
              forces (faddeev/, construct/).  No SRG is needed.
    4He, 6Li  lowest eigenvector of C(A,3) P (h_3 x 1) P in the Jacobi oscillator basis (directphi/), with the forces
              evolved by the SRG to lambda = 1.88 fm^-1; the transformation is undone in the density files.

Set-up of 4He and 6Li: the oscillator energy hbar omega of the basis and the three-nucleon SRG.  NUCLEI holds the
default of each nucleus; docs/fc-srg/fc-srg.pdf gives the reasons.
    6Li   hbar omega = 16 MeV with the frequency-converted SRG, written FC-SRG 32->16: the three-nucleon SRG is
          evolved once at 32 MeV with the 'large' cuts for its whole space, and its three-nucleon part and its
          transformation are converted to the working hbar omega.  An SRG evolved at 16 MeV itself runs in too small
          an oscillator space, and at 24 MeV 6Li converges slowly in N_max (N_max 12: -29.20 MeV, against -31.12 MeV
          with FC-SRG 32->16).  The set at 32 MeV is made on first use, after a question: 55 min with 16 threads,
          6.1 GB on disk, kept in directphi/output/.  A conversion to another hbar omega takes below 1 min.
    4He   hbar omega = 24 MeV with the three-nucleon SRG evolved at 24 MeV itself.
    --omega W       another working hbar omega; the SRG stays that of the nucleus (6Li: FC-SRG 32->W).
    --srg-omega W   FC-SRG from the set evolved at W MeV (4He: --srg-omega 32).
    --srg-direct    no FC-SRG: the SRG is evolved at the working hbar omega itself, 24 MeV if --omega is not given.
                    'phi 6Li --srg-direct' is the set-up of 6Li before FC-SRG.
    --srg-cuts C    N cuts of the space of the SRG: large (default with FC-SRG) or stock (default without).
The file names carry the set-up (omegaH=16 and srg3=from32-large for FC-SRG 32->16; omegaH=24 alone for the SRG
evolved at 24 MeV with the stock cuts), and 'list' shows it for each stored Phi.

phi NUCLEUS
    4He, 6Li [--Nmax N] [--omega W] [--srg-omega W | --srg-direct] [--srg-cuts large|stock]; Phi_2 and Phi_1 follow
             from Phi_3.  lambda_SRG = 1.88 fm^-1 and the N2LO three-nucleon force (Lambda = 450 MeV) are fixed by
             the codes.
    3He, 3H  [--set fit|pub] (constant c_E of the three-nucleon force).
    --potential FILE [--label NAME]   NN potential to use instead of the SMS N4LO+ (450 MeV) table made by nn/:
             a file in the format of SPEC.md Sec. 3, for 4He and 6Li on the mesh radial_mesh(200, 48, 5, 10, 36),
             for 3He and 3H on nn/data/mesh_44_20_1_7_35.dat.  Everything derived from it is kept apart (folder
             named by the sha256 of the file).  'potential=NAME-' and ten digits of the sha256 replace 'LambdaCut=450' in
             the file names (default of NAME: name of FILE).  'density' without it takes the standard potential.  The same can be set for good in local.env: NN_POTENTIAL_FINE=..., NN_POTENTIAL_FADDEEV=...
density NUCLEUS
    4He, 6Li moments of rho_1(q) and rho_2(q) (they hold every momentum transfer); --rho3: moments of rho_3(q)
             (6Li: 29 GB at N_max 10; 4He: 11 GB at N_max 14); --angles TH ...: two-nucleon density file at
             --energy (6Li: default 60 MeV) and each angle in the layout of the downloaded files (needs the
             downloaded file of the nucleus at that energy and angle as a template).
    3He, 3H  --energy E --angles TH ... [--n 1 2]: rho_1 (and rho_2) of construct/ in its own format.
    [--Nmax N] [--omega W] [--srg-omega W | --srg-direct] [--srg-cuts C] [--set S] choose the stored Phi: the one of
             that set-up (4He, 6Li) or set (3He, 3H) with the largest N_max.  --phi FILE names it instead.
Common: --threads N, --yes (no questions), --force (repeat steps although their output exists).
"""
import argparse
import glob
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
ENV = os.path.join(ROOT, 'local.env')
VENV = os.path.join(ROOT, '.venv')
# The nuclei: ground state and the way Phi_3 is obtained ('solver').  Phi_2, Phi_1 and the densities follow from
# Phi_3 for every nucleus.
#   faddeev     A = 3.  Phi_3 is the wave function of the Faddeev equation in momentum space (faddeev/); construct/
#               makes Phi_2, Phi_1 and the densities.  The bare forces are used: no SRG is needed.
#   oscillator  A >= 4.  Phi_3 is the lowest eigenvector of C(A,3) P (h_3 x 1) P in the Jacobi oscillator basis
#               (directphi/), with the forces evolved by the SRG (SRG_LAMBDA); the transformation is undone in the
#               density files.  The chain averages the charge dependence of the forces over the pairs, which is exact
#               for T = 0.  phi3_solve takes any A >= 3 and phi3_dens makes Phi_2 and Phi_1 for A <= 6: a further
#               nucleus with T = 0 within these limits is a further entry.
# Entries of an oscillator nucleus: prefix of the work files; 'omega' and 'srg_omega': its set-up if no option names
# one (srg_setup): the oscillator energy in MeV, and the oscillator energy at which the three-nucleon SRG is evolved
# before it is converted to that of the run (None: evolved at the energy of the run itself, with the stock cuts); a
# nucleus with A >= 6 takes FC_SRG for the two; 'template' and 'qdir': the downloaded two-nucleon
# density file whose layout a density file takes and the direction of q in those files (directphi/run_rho2.sh);
# 'energy': photon energy in MeV if --energy is not given; 'cost': peak memory in GB and wall time of Phi_3 with its
# tables for N_max (16 threads, measured up to 'measured', directphi/README.md; beyond it an extrapolation); 'rho3':
# size in GB of the moments of rho_3(q) for N_max (--rho3); a density file needs them between the natural states
# only, a tenth of it on disk during the run; 'suggest': the largest N_max that is proposed.
SRG_LAMBDA = 1.88
# Three-nucleon SRG (directphi/run_srg_om.sh, SRG_CUTS): N cuts for J = 1/2+, 1/2-, 3/2-, 3/2+, 5/2+, 5/2-, 7/2-, 7/2+,
# 9/2+, 9/2-, the oscillator energy in MeV they were chosen at, and the cost of a set stored for its whole space
# (source of directphi/run_freqconv.sh).  The stock cuts were chosen at SRG_OMEGA; below it their space is too small
# (docs/fc-srg/fc-srg.pdf).
SRG_OMEGA = 24.0
SRG_CUTS = {'stock': dict(N='36 33 27 26 26 25 25 24 24 23', omega=SRG_OMEGA,
                          cost='23 min with 8 threads, 2.5 GB on disk at 24 MeV'),
            'large': dict(N='44 37 35 34 30 33 25 24 24 23', omega=32.0,
                          cost='55 min with 16 threads, 8.9 GB of memory, 6.1 GB on disk at 32 MeV')}
# Frequency-converted SRG (FC-SRG, docs/fc-srg/fc-srg.pdf): the three-nucleon SRG is evolved once at the oscillator energy
# 'srg_omega' with the large cuts for its whole space (directphi/run_srg_om.sh ... full), and its three-nucleon part
# and its transformation are converted to the oscillator energy of the run (directphi/run_freqconv.sh).  FC_SRG is
# the set-up of the nuclei with A >= 6, written FC-SRG 32->16: the nucleus is solved at 16 MeV, where its energy is
# lowest from N_max 10 on and where an SRG evolved at that energy itself would run in too small a space.
FC_SRG = dict(omega=16.0, srg_omega=32.0)
NUCLEI = {
    '3H': dict(A=3, Z=1, twoJ=1, parity=0, twoT=1, solver='faddeev'),
    '3He': dict(A=3, Z=2, twoJ=1, parity=0, twoT=1, solver='faddeev'),
    '4He': dict(A=4, Z=2, twoJ=0, parity=0, twoT=0, solver='oscillator', prefix='he4', omega=SRG_OMEGA, srg_omega=None,
                template='chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG0.000setNtotmax00omegaH00', qdir=1, energy=None,
                cost={8: (0.1, '1 s'), 10: (0.1, '1 s'), 12: (0.1, '2 s'), 14: (0.2, '4 s'), 16: (0.5, '10 s'),
                      18: (1.1, '25 s'), 20: (2.4, '1 min')}, measured=20,
                rho3={8: 0.06, 10: 0.45, 12: 2.5, 14: 11.1}, suggest=14),
    '6Li': dict(A=6, Z=3, twoJ=2, parity=0, twoT=0, solver='oscillator', prefix='li6', **FC_SRG,
                template='chiralsmsN4LO+3nfN2LO-lambda450-lambdaSRG1.880setNtotmax14omegaH18', qdir=-1, energy=60,
                cost={2: (0.1, '1 s'), 4: (0.1, '1 s'), 6: (0.1, '2 s'), 8: (0.4, '5 s'), 10: (1.4, '15 s'),
                      12: (3.7, '1 min'), 14: (9.6, '5 min')}, measured=14,
                rho3={6: 0.7, 8: 5.1, 10: 29.3, 12: 131.0}, suggest=12),
}


def oscillator(nuc):
    """True for a nucleus whose Phi_3 is solved for in the oscillator basis with evolved forces."""
    return NUCLEI[nuc]['solver'] == 'oscillator'


TARGETS = {'PHI_DIR': './{nucName}-output', 'DENSITY_DIR': './{nucName}-output/densities'}
MODULES = ('numpy', 'scipy', 'sympy', 'h5py', 'hdf5plugin', 'f90nml')
MANTLE_FILES = ('common-densities/density-modules/clebsch.F', 'common-densities/LebedevLaikov.f')
# folder, make targets (one list per call of make), programs that prove the build
BUILD = (
    # A = 3: Faddeev equation with the three-nucleon force of tnf/; densities (construct compiles ../dens with it)
    ('faddeev', [['OBJ_DIR=build_tnf', 'SUFFIX=_tnf', 'TNF_SRC=../tnf/src/tnf_mod.f90', 'fad3n_tnf']], ['fad3n_tnf']),
    ('construct', [[]], ['construct']),
    # A >= 4: SRG of the NN potential, oscillator basis and three-nucleon force, solution for Phi_3
    ('srg', [[]], ['srg_nn']),
    ('hobasis', [[]], ['a3_tnf', 'vnn_avg', 'rho2_table']),
    ('directphi', [[]], ['phi3_solve', 'phi3_dens', 'rho3_export', 'rho2_from3', 'a3_srg_t', 'a3_freqconv']),
)
NEEDS_MANTLE = ('construct',)


# ---------------------------------------------------------------------------------------------------- settings
def read_env():
    """The settings of local.env as a dictionary; empty if there is no such file."""
    s = {}
    if os.path.isfile(ENV):
        with open(ENV) as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith('#') and '=' in line:
                    k, v = line.split('=', 1)
                    s[k.strip()] = v.strip()
    return s


def read_text(path, **kw):
    """Content of a text file (kw: as for open)."""
    with open(path, **kw) as f:
        return f.read()


def write_text(path, text):
    """Writes a text file; an existing one is replaced."""
    with open(path, 'w') as f:
        f.write(text)


def print_tail(log, n):
    """Prints the last n lines of a log, indented."""
    with open(log) as f:
        print(''.join('    ' + x for x in f.readlines()[-n:]), end='')


def write_env(s):
    """Writes the settings to local.env, the known keys in a fixed order."""
    order = ('SETUP_HOST', 'FC', 'PYTHON', 'OBDIR', 'OBLIB', 'LAPACK_LIB', 'BLAS_LIB', 'MANTLE', 'DENSITIES_ROOT',
             'PHI_DIR', 'DENSITY_DIR', 'THREADS', 'NN_POTENTIAL_FINE', 'NN_POTENTIAL_FADDEEV')
    keys = [k for k in order if k in s] + sorted(k for k in s if k not in order)
    with open(ENV, 'w') as f:
        f.write('# Settings of this computer, written by generateDens.py setup on %s.\n' % time.strftime('%Y-%m-%d'))
        f.write('# Read by the Makefiles and the run scripts: one KEY=value per line, no blanks, no quotes.\n')
        for k in keys:
            f.write('%s=%s\n' % (k, s[k]))


def have_setup(s):
    """True if local.env was written on this computer."""
    return s.get('SETUP_HOST') == platform.node()


def target(s, key, nuc):
    """Folder of the setting key (PHI_DIR, DENSITY_DIR) for the nucleus, as an absolute path."""
    p = s.get(key, TARGETS[key]).replace('{nucName}', nuc)
    return os.path.normpath(p if os.path.isabs(p) else os.path.join(ROOT, p))


def run_env(s):
    """Environment of the programs: number of threads and the paths of the settings."""
    e = dict(os.environ)
    e['OMP_NUM_THREADS'] = str(s.get('THREADS', '1'))
    for k in ('MANTLE', 'DENSITIES_ROOT', 'PYTHON'):
        if s.get(k):
            e[k] = s[k]
    return e


# ---------------------------------------------------------------------------------------------------- detection
def out_of(cmd, **kw):
    """Exit status and output (standard output, then errors) of a command; status 1 if it cannot run or takes over 2 min."""
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=120, **kw)
        return r.returncode, (r.stdout + r.stderr).strip()
    except (OSError, subprocess.TimeoutExpired) as e:
        return 1, str(e)


def links(fc, source, libs, flags=()):
    """Compile, link and run a small Fortran program; True if it prints 'ok'."""
    with tempfile.TemporaryDirectory() as d:
        write_text(os.path.join(d, 't.f90'), source)
        rc, _ = out_of([fc, *flags, 't.f90', '-o', 't', *libs], cwd=d)
        if rc:
            return False
        rc, o = out_of([os.path.join(d, 't')], cwd=d)
        return rc == 0 and 'ok' in o


OMP_TEST = """program t
  use omp_lib
  integer :: n
  n = 0
  !$omp parallel reduction(+:n)
  n = n + 1
  !$omp end parallel
  if (n >= 1) print *, 'ok'
end program t
"""
LAPACK_TEST = """program t
  double precision :: a(2,2), w(2), work(64)
  integer :: info
  a = reshape([2d0, 1d0, 1d0, 2d0], [2, 2])
  call dsyev('V', 'U', 2, a, 2, w, work, 64, info)
  if (info == 0 .and. abs(w(1) - 1d0) < 1d-12) print *, 'ok'
end program t
"""
OPENBLAS64_TEST = """program t
  integer, parameter :: i8 = selected_int_kind(18)
  double precision :: a(2,2), b(2,2), c(2,2)
  a = 1d0; b = 2d0; c = 0d0
  call scipy_dgemm_64('N', 'N', 2_i8, 2_i8, 2_i8, 1d0, a, 2_i8, b, 2_i8, 0d0, c, 2_i8)
  if (abs(c(1,1) - 4d0) < 1d-12) print *, 'ok'
end program t
"""


def find_compiler(prefer):
    """The gfortran compilers that compile with OpenMP, as (command, version); the preferred one and $FC first."""
    found = []
    for c in [prefer, os.environ.get('FC'), 'gfortran'] + ['gfortran-%d' % v for v in range(15, 9, -1)]:
        if c and c not in [f[0] for f in found] and shutil.which(c):
            rc, o = out_of([c, '-dumpfullversion'])
            if rc:
                rc, o = out_of([c, '-dumpversion'])
            if links(c, OMP_TEST, [], ['-fopenmp']):
                found.append((c, o.splitlines()[0] if o else '?'))
    return found


def python_modules(py):
    """Which of the Python modules needed can be imported by the interpreter py; None if py does not run."""
    code = ('import importlib, sys\nfor m in %r:\n    try:\n        importlib.import_module(m); print(m, "ok")\n'
            '    except Exception as e:\n        print(m, "MISSING")\n' % (MODULES,))
    rc, o = out_of([py, '-c', code])
    if rc:
        return None
    return {line.split()[0]: line.split()[1] == 'ok' for line in o.splitlines() if len(line.split()) == 2}


def hdf5_state(py):
    """HDF5 and the ZFP filter as the Python modules provide them (no compiled program here links them)."""
    # as in the writers of the density files: only the filters of hdf5plugin, not those of a system HDF5
    code = ('import os\nos.environ["HDF5_PLUGIN_PATH"] = os.devnull\nimport hdf5plugin, h5py\n'
            'from importlib.metadata import version\n'
            'print(h5py.version.hdf5_version, h5py.__version__, version("hdf5plugin"), '
            'int(h5py.h5z.filter_avail(32013)), os.path.dirname(h5py.__file__), hdf5plugin.PLUGIN_PATH)')
    rc, o = out_of([py, '-c', code])
    f = o.split() if rc == 0 else []
    if len(f) != 6:
        return None
    return dict(hdf5=f[0], h5py=f[1], hdf5plugin=f[2], zfp=f[3] == '1', h5py_dir=f[4], plugin_dir=f[5])


def openblas64(py):
    """Folder and file of the 64-bit OpenBLAS that numpy brings along; (None, None) if there is none."""
    rc, o = out_of([py, '-c', 'import numpy, os, glob; d = os.path.dirname(numpy.__file__) + ".libs"; '
                    'l = sorted(glob.glob(os.path.join(d, "libscipy_openblas64_*.so"))); print(d); print(l[0] if l else "")'])
    lines = o.splitlines() if rc == 0 else []
    return (lines[0], lines[1]) if len(lines) == 2 and lines[1] else (None, None)


def find_lapack(fc):
    """Link flags of a LAPACK and BLAS that the compiler fc can link; (None, None) if none is found."""
    for lap, blas in (('-llapack', '-lblas'), ('-lopenblas', ''), ('-lflexiblas', '')):
        if links(fc, LAPACK_TEST, [x for x in (lap, blas) if x]):
            return lap, blas
    return None, None


def is_mantle(p):
    """True if p is a DensityScattering folder."""
    return bool(p) and all(os.path.isfile(os.path.join(p, f)) for f in MANTLE_FILES)


def find_mantle(prefer):
    """Folder of DensityScattering: the preferred one, $MANTLE, next to this repository, or in the home folder."""
    for p in (prefer, os.environ.get('MANTLE'), os.path.join(ROOT, '..', 'DensityScattering'),
              os.path.expanduser('~/DensityScattering')):
        if is_mantle(p):
            return os.path.abspath(p)
    return ''


def find_densities(prefer):
    """Folder that holds the downloaded densities-<nucleus> folders."""
    for p in (prefer, os.environ.get('DENSITIES_ROOT'), os.path.dirname(ROOT)):
        if p and any(os.path.isdir(os.path.join(p, 'densities-' + n)) for n in NUCLEI):
            return os.path.abspath(p)
    return ''


def cores():
    """Number of physical cores."""
    rc, o = out_of(['lscpu', '-p=Core,Socket'])
    phys = len({line for line in o.splitlines() if line and not line.startswith('#')}) if rc == 0 else 0
    return phys or os.cpu_count() or 1


# ---------------------------------------------------------------------------------------------------- set-up
def complete(py):
    """True if the interpreter py has every Python module that is needed."""
    m = python_modules(py) or {}
    return all(m.get(x) for x in MODULES)


def make_venv():
    """Virtual environment ./.venv with the modules of requirements.txt; returns its interpreter or None."""
    py = os.path.join(VENV, 'bin', 'python')
    if not os.path.exists(py):
        print('  %s -m venv .venv' % sys.executable)
        if subprocess.run([sys.executable, '-m', 'venv', VENV]).returncode:
            print('  FAILED.  Debian/Ubuntu: apt install python3-venv')
            return None
    print('  .venv/bin/python -m pip install -r requirements.txt')
    if subprocess.run([py, '-m', 'pip', 'install', '--quiet', '-r', os.path.join(ROOT, 'requirements.txt')]).returncode:
        print('  FAILED: see the messages of pip above.')
        return None
    return py


def ask(question, default, yes, check=None):
    """Asks for a setting (Enter or yes takes the default) until check accepts the answer; '' if none is usable."""
    while True:
        if yes:
            ans = ''
            print('  %s: %s' % (question, default or '(none)'))
        else:
            try:
                ans = input('  %s [%s]: ' % (question, default)).strip()
            except EOFError:
                ans = ''
        val = ans or default
        if ' ' in val:
            print('    A value with blanks cannot be used (the Makefiles read it).')
        elif check and val and not check(val):
            print('    Not usable: %s' % val)
        else:
            return val
        if yes or not ans:
            return ''


def setup(yes=False):
    """Looks for compiler, libraries, Python modules and folders, asks where there is a choice, writes local.env."""
    old = read_env()
    s = dict(old)
    yes = yes or not sys.stdin.isatty()
    print('Set-up of %s (%s).%s' % (platform.node(), ENV, '' if yes else '  Enter takes the value in brackets.'))

    print('\nCompiler')
    comps = find_compiler(old.get('FC'))
    if not comps:
        sys.exit('  No gfortran with OpenMP found.  Install it (Debian/Ubuntu: apt install gfortran) and start again.')
    for c, v in comps:
        print('  %s %s, OpenMP works' % (c, v))
    s['FC'] = ask('Fortran compiler', comps[0][0], yes, lambda c: links(c, OMP_TEST, [], ['-fopenmp']))

    print('\nPython')
    active = os.environ.get('VIRTUAL_ENV')
    cands = [p for p in (old.get('PYTHON'), os.path.join(VENV, 'bin', 'python'),
                         os.path.join(active, 'bin', 'python') if active else None, sys.executable) if p and os.path.exists(p)]
    default = next((p for p in cands if complete(p)), cands[0])       # the first one that has every module
    s['PYTHON'] = ask('Interpreter for the scripts of the codes', default, yes, lambda p: python_modules(p) is not None) or default

    def check():
        """Reports the Python modules and the 64-bit OpenBLAS of the chosen interpreter."""
        mods = python_modules(s['PYTHON']) or {}
        missing = [m for m in MODULES if not mods.get(m)]
        print('  modules: %s' % ('all found (%s)' % ', '.join(MODULES) if not missing else 'MISSING ' + ', '.join(missing)))
        obdir, oblib = openblas64(s['PYTHON'])
        if not (oblib and links(s['FC'], OPENBLAS64_TEST, [oblib, '-Wl,-rpath,' + obdir])):
            obdir = oblib = None
            print('  OpenBLAS with 64-bit integers: NOT FOUND.  It ships inside the numpy wheel (numpy.libs/')
            print('  libscipy_openblas64_*.so); a numpy from pip has it, one from a system package may not.')
        return missing, obdir, oblib
    missing, obdir, oblib = check()
    # A separate environment is never made unasked: only after this check failed, and only after a typed y.
    if (missing or not oblib) and not yes and confirm(
            '  This interpreter cannot be used as it is.  Create a Python environment with the modules of requirements.txt\n'
            '  in %s (pip downloads them; nothing outside this folder is changed)?' % VENV, False):
        py = make_venv()
        if py:
            s['PYTHON'] = py
            print('  Interpreter for the scripts of the codes: %s' % py)
            missing, obdir, oblib = check()
    if missing or not oblib:
        pkgs = ' '.join(missing) or 'numpy'
        print('  -> %s -m pip install %s        and then: python3 generateDens.py setup' % (s['PYTHON'], pkgs))
        print('  -> or give the interpreter of an environment that has them (python3 generateDens.py setup)')

    print('\nLibraries')
    lap, blas = find_lapack(s['FC'])
    if lap:
        s['LAPACK_LIB'], s['BLAS_LIB'] = lap, blas
        print('  LAPACK and BLAS (faddeev, srg, nn): %s' % ' '.join(x for x in (lap, blas) if x))
    else:
        print('  LAPACK and BLAS: NOT FOUND (tried -llapack -lblas, -lopenblas, -lflexiblas).')
        print('  -> Debian/Ubuntu: apt install liblapack-dev libblas-dev; or set LAPACK_LIB and BLAS_LIB in local.env')
    if oblib:
        s['OBDIR'], s['OBLIB'] = obdir, oblib
        print('  OpenBLAS with 64-bit integers (hobasis, directphi): %s' % oblib)
    else:
        s.pop('OBDIR', None), s.pop('OBLIB', None)
        print('  OpenBLAS with 64-bit integers: not found (see Python above); hobasis and directphi cannot be built.')
    h = hdf5_state(s['PYTHON'])
    if h:
        print('  HDF5 %s through h5py %s (%s)' % (h['hdf5'], h['h5py'], h['h5py_dir']))
        print('  H5Z-ZFP filter through hdf5plugin %s: %s (%s)' % (h['hdf5plugin'], 'available' if h['zfp'] else 'NOT AVAILABLE',
                                                             h['plugin_dir']))
    else:
        print('  HDF5 and the H5Z-ZFP filter: h5py or hdf5plugin cannot be imported.')
    print('  No Fortran program of this repository links HDF5 or H5Z-ZFP: the density files are written from Python,')
    print('  so nothing is passed to the Makefiles for them.')

    print('\nDensityScattering (two files of it are compiled into construct/)')
    m = find_mantle(old.get('MANTLE'))
    m = ask('Checkout of DensityScattering' + ('' if m else ' (empty: skip construct/)'), m, yes, is_mantle)
    if m:
        s['MANTLE'] = os.path.abspath(os.path.expanduser(m))
    else:
        s.pop('MANTLE', None)
        print('  not set: construct/ is left out of the build (the 3He and 3H densities need it).')

    print('\nDownloaded densities (templates of the density files in their layout, comparisons)')
    d = find_densities(old.get('DENSITIES_ROOT'))
    d = ask('Folder that holds densities-<nucleus>/' + ('' if d else ' (empty: none)'), d, yes, os.path.isdir)
    if d:
        s['DENSITIES_ROOT'] = os.path.abspath(os.path.expanduser(d))
    else:
        s.pop('DENSITIES_ROOT', None)

    print('\nTarget folders ({nucName} = %s; a relative path starts at this folder)' % ', '.join(NUCLEI))
    for key, text in (('PHI_DIR', 'Amplitudes Phi'), ('DENSITY_DIR', 'Densities')):
        default = TARGETS[key]
        v = ask(text, old.get(key, default), yes) or default
        if '{nucName}' not in v:
            v = v.rstrip('/') + '/{nucName}' + ('/densities' if key == 'DENSITY_DIR' else '')
            print('    {nucName} added, the file names do not carry the nucleus: %s' % v)
        s[key] = v

    print('\nThreads')
    n = cores()
    t = ask('Threads of a run (this computer has %d cores)' % n, old.get('THREADS', str(min(n, 16))), yes,
            lambda x: x.isdigit() and int(x) >= 1)
    s['THREADS'] = t or str(min(n, 16))

    rebuild = bool(old.get('SETUP_HOST')) and old.get('SETUP_HOST') != platform.node()
    s['SETUP_HOST'] = platform.node()
    write_env(s)
    print('\nWritten: %s' % ENV)
    for nuc in NUCLEI:
        for key in ('PHI_DIR', 'DENSITY_DIR'):
            p = target(s, key, nuc)
            if p.startswith(ROOT + os.sep) and out_of(['git', '-C', ROOT, 'check-ignore', '-q', p + '/'])[0] == 1:
                print('  Note: %s is inside the repository and not in .gitignore.' % os.path.relpath(p, ROOT))
    if rebuild:
        print('  The programs were built on another computer (-march=native): python3 generateDens.py build --clean')
    print('Next: python3 generateDens.py build')
    return s


# ---------------------------------------------------------------------------------------------------- build
def build(s, folders, clean):
    """Command build: make in the folders given (all without a name), output in FOLDER/logs/build.log; stops with the
    list of the folders that failed."""
    known = [b[0] for b in BUILD]
    for f in folders:
        if f not in known:
            sys.exit('Unknown folder %s (known: %s)' % (f, ', '.join(known)))
    env = run_env(s)
    failed = []
    for folder, calls, progs in BUILD:
        if folders and folder not in folders:
            continue
        if folder in NEEDS_MANTLE and not s.get('MANTLE'):
            print('%-11s skipped: no checkout of DensityScattering in the settings' % folder)
            continue
        d = os.path.join(ROOT, folder)
        os.makedirs(os.path.join(d, 'logs'), exist_ok=True)
        log = os.path.join(d, 'logs', 'build.log')
        t0 = time.time()
        ok = True
        with open(log, 'w') as lf:
            for extra in calls:
                if clean:
                    subprocess.run(['make', *[x for x in extra if '=' in x], 'clean'], cwd=d, env=env, stdout=lf,
                                   stderr=subprocess.STDOUT)
                ok = ok and subprocess.run(['make', *extra], cwd=d, env=env, stdout=lf, stderr=subprocess.STDOUT).returncode == 0
        ok = ok and all(os.access(os.path.join(d, p), os.X_OK) for p in progs)
        print('%-11s %s  (%.0f s, log %s)' % (folder, 'ok' if ok else 'FAILED', time.time() - t0, os.path.relpath(log, ROOT)))
        if not ok:
            failed.append(folder)
            print_tail(log, 8)
    if failed:
        sys.exit('Build failed in: ' + ', '.join(failed))


def built(folder):
    """True if every program of the folder exists."""
    progs = [b[2] for b in BUILD if b[0] == folder][0]
    return all(os.access(os.path.join(ROOT, folder, p), os.X_OK) for p in progs)


def need_built(*folders):
    """Stops with the build command if a folder is not built."""
    miss = [f for f in folders if not built(f)]
    if miss:
        sys.exit('Not built: %s.  Run: python3 generateDens.py build %s' % (', '.join(miss), ' '.join(miss)))


# ---------------------------------------------------------------------------------------------------- helpers
def same_key(old, new):
    """True if two keys of step agree.  Of the three-nucleon blocks ('cfp') those of the old key must be there
    unchanged; further ones do not matter."""
    if not isinstance(old, dict) or set(old) != set(new):
        return False
    return all(all(new[k].get(f) == v for f, v in old[k].items()) if k == 'cfp' else old[k] == new[k] for k in new)


def current(outputs, log, key):
    """True if the outputs of a step exist and were made from the inputs described by key (file LOG.key of step)."""
    if not all(os.path.exists(o) for o in outputs) or not os.path.isfile(log + '.key'):
        return False
    try:
        return same_key(json.loads(read_text(log + '.key')), json.loads(json.dumps(key)))
    except ValueError:
        return False


def step(name, cmd, cwd, log, outputs, env, force=False, key=None):
    """Runs cmd in cwd unless its outputs exist; standard output and errors go to log.  key describes what the outputs
    are made from (checksums, namelists): they are used again only if they were made with the same key, which is kept in
    LOG.key.  Outputs with a key are removed before the run and after a failure, so that no old or incomplete file is
    left, and the files of the target folders, which are links to them, keep their contents.  Without a key the
    existence decides: tables shared by all runs, which the programs write under their name only when they are complete."""
    if outputs and all(os.path.exists(o) for o in outputs) and not force and (key is None or current(outputs, log, key)):
        print('  %-18s exists' % name)
        return
    os.makedirs(os.path.dirname(log), exist_ok=True)

    def clear():
        """Removes the outputs and the key of a step with a key."""
        for o in list(outputs) + [log + '.key'] if key is not None else []:
            if os.path.lexists(o):
                os.remove(o)
    clear()
    for o in outputs:
        os.makedirs(os.path.dirname(o), exist_ok=True)
    print('  %-18s ...' % name, end='', flush=True)
    t0 = time.time()
    with open(log, 'w') as lf:
        rc = subprocess.run(cmd, cwd=cwd, env=env, stdout=lf, stderr=subprocess.STDOUT).returncode
    miss = [o for o in outputs if not os.path.exists(o)]
    if rc or miss:
        clear()
        print(' FAILED (exit %d%s), log %s' % (rc, ', missing ' + ', '.join(miss) if miss else '', log))
        print_tail(log, 12)
        sys.exit(1)
    if key is not None:
        write_text(log + '.key', json.dumps(key, indent=1))
    print(' %.0f s' % (time.time() - t0))


def warnings_of(text):
    """The lines ' WARNING: ...' of the log of a solver: a result that is not converged, or no bound state."""
    return sorted(set(re.findall(r'^ WARNING: (.*\S)', text, re.M)))


def rel(p):
    """Path relative to the repository if it lies inside."""
    return os.path.relpath(p, ROOT) if p.startswith(ROOT + os.sep) else p


def publish(src, dst, info):
    """Final name of a product: a hard link to the file of the program, a copy where linking is not possible, with the
    record info (describe).  Nothing is done if dst is this file already with the record of the same Phi."""
    if not (os.path.exists(dst) and os.path.samefile(src, dst)
            and (recorded(dst) or {}).get('phi_sha256') == info['phi_sha256']):
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        if os.path.lexists(dst):
            os.remove(dst)
        try:
            os.link(src, dst)
        except OSError:
            shutil.copy2(src, dst)
        describe(dst, info)
    print('  -> %s' % rel(dst))


def sha256(path):
    """sha256 of a file."""
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 22), b''):
            h.update(block)
    return h.hexdigest()


def manifest(folder, pattern='*.bin'):
    """{file name: first 16 digits of its sha256} of the tables in a folder."""
    return {os.path.basename(f): sha256(f)[:16] for f in sorted(glob.glob(os.path.join(folder, pattern)))}


def revision():
    """Revision of the repository and whether tracked files are modified."""
    rc, o = out_of(['git', '-C', ROOT, 'rev-parse', '--short=12', 'HEAD'])
    rc2, o2 = out_of(['git', '-C', ROOT, 'status', '--porcelain', '--untracked-files=no'])
    return (o if rc == 0 else 'unknown'), bool(rc2 == 0 and o2)


def provenance(s):
    """Date, computer, threads, compiler, revision and command, for the records of the output files."""
    rev, modified = revision()
    rc, fcv = out_of([s.get('FC', 'gfortran'), '-dumpfullversion'])
    return dict(created=time.strftime('%Y-%m-%dT%H:%M:%S%z'), host=platform.node(), threads=int(s.get('THREADS', 1)),
                compiler='%s %s' % (s.get('FC', 'gfortran'), fcv if rc == 0 else '?'), code_revision=rev,
                code_modified_since_revision=modified, command=' '.join(['generateDens.py'] + sys.argv[1:]))


def potential_mesh(path):
    """Number of mesh points and the first and last momentum of a potential file (SPEC.md Sec. 3)."""
    import struct
    with open(path, 'rb') as f:
        n = struct.unpack('<i', f.read(4))[0]
        if not 0 < n < 100000:
            sys.exit('%s is not a potential file in the format of SPEC.md Sec. 3.' % path)
        p = struct.unpack('<%dd' % n, f.read(8 * n))
    return n, p[0], p[-1]


def use_python(s):
    """HDF5 needs h5py: restart with the interpreter of the settings if this one does not have it."""
    try:
        import h5py  # noqa: F401
        import numpy  # noqa: F401
    except ImportError:
        py = s.get('PYTHON')
        # (compared as written: the interpreter of a virtual environment is a link to the system one)
        if py and os.path.abspath(py) != os.path.abspath(sys.executable) and not os.environ.get('GENERATEDENS_RESTARTED'):
            os.environ['GENERATEDENS_RESTARTED'] = '1'
            os.execv(py, [py, os.path.abspath(__file__)] + sys.argv[1:])
        sys.exit('h5py and numpy are needed for this command: %s -m pip install h5py numpy hdf5plugin' % (py or sys.executable))


def confirm(question, yes):
    """Yes/no question; yes answers it, and without a terminal the answer is no."""
    if yes:
        print(question + ' [y/n] y')
        return True
    if not sys.stdin.isatty():
        print(question + ' [y/n]')
        return False
    return input(question + ' [y/n] ').strip().lower() in ('y', 'yes')


# ---------------------------------------------------------------------------------------------------- stored Phi
FORMAT = 'generate-dens Phi record'
# files that phi3_dens makes from Phi_3 with dens12.nml
DENS12 = ('_phi2.bin', '_phi1.bin', '_rho.bin', '_rhoq_n2.bin', '_rhoq_n1.bin')


def write_record(path, par, res, prov, files, texts, tables=None, start=None):
    """Writes a stored Phi: the HDF5 file start (if given; it is used up) with the description added.  The file has its
    name only when it is complete; an older one is then replaced.  Attributes of /parameters, /result,
    /provenance; /files/<name> = the bytes of a program file; /text/<name> = inputs and logs; /tables/<name> =
    {file: sha256} of the tables the amplitudes refer to (JSON)."""
    import h5py
    import numpy as np
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + '.part'
    if os.path.exists(tmp):
        os.remove(tmp)
    if start:
        os.replace(start, tmp)
    with h5py.File(tmp, 'a') as f:
        f.attrs['format'], f.attrs['format_version'], f.attrs['nucleus'] = FORMAT, 1, par['nucleus']
        for name, d in (('parameters', par), ('result', res), ('provenance', prov)):
            g = f[name] if name in f else f.create_group(name, track_order=True)
            for k, v in d.items():
                if v is not None:
                    g.attrs[k] = v
        for name, src in files.items():
            ds = f.create_dataset('files/' + name, data=np.fromfile(src, dtype=np.uint8))
            ds.attrs['sha256'], ds.attrs['bytes'] = sha256(src), os.path.getsize(src)
        for name, src in texts.items():
            if os.path.isfile(src):
                f.create_dataset('text/' + name, data=read_text(src, errors='replace'), dtype=h5py.string_dtype())
        for name, d in (tables or {}).items():
            f.create_dataset('tables/' + name, data=json.dumps(d), dtype=h5py.string_dtype())
    os.replace(tmp, path)


def plain(v):
    """A value read from HDF5 as a Python value."""
    import numpy as np
    if isinstance(v, bytes):
        return v.decode()
    if isinstance(v, np.generic):
        return v.item()
    return v


def read_record(path):
    """None if the file is not a stored Phi; else dict(path, parameters, result, provenance, files)."""
    import h5py
    try:
        with h5py.File(path, 'r') as f:
            if plain(f.attrs.get('format', '')) != FORMAT:
                return None
            r = dict(path=path)
            for name in ('parameters', 'result', 'provenance'):
                r[name] = {k: plain(v) for k, v in f[name].attrs.items()} if name in f else {}
            r['files'] = {k: {a: plain(b) for a, b in d.attrs.items()} for k, d in f['files'].items()} if 'files' in f else {}
            r['tables'] = {k: json.loads(plain(d[()])) for k, d in f['tables'].items()} if 'tables' in f else {}
            return r
    except OSError:
        return None


def extract(rec, name, dst):
    """Program file of a stored Phi written to dst, unless dst is already that file."""
    import h5py
    want = rec['files'][name]['sha256']
    if os.path.isfile(dst) and sha256(dst) == want:
        return
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with h5py.File(rec['path'], 'r') as f:
        f['files/' + name][()].tofile(dst)
    if sha256(dst) != want:
        sys.exit('%s: the file %s does not have the stored sha256.' % (rec['path'], name))


def records(s, nuc):
    """The stored Phi of the nucleus in its Phi folder."""
    out = [read_record(p) for p in sorted(glob.glob(os.path.join(target(s, 'PHI_DIR', nuc), 'phi-*.h5')))]
    return [r for r in out if r and r['parameters'].get('nucleus') == nuc]


def potential_tag(label, path, user):
    """The NN potential in the name of a stored Phi: its label; for a file given by the user also the first ten digits of
    its sha256, so that two files with one name are kept apart."""
    return 'potential=%s-%s' % (label, sha256(path)[:10]) if user else label


def stored_phi(path, potential):
    """True if path is a stored Phi for the NN potential file potential; stops if it was made with another one."""
    if not os.path.exists(path):
        return False
    old = read_record(path)
    if not old:
        print('  %s is damaged and is made again.' % rel(path))
        return False
    if old['parameters'].get('nn_potential_sha256') != sha256(potential):
        sys.exit('%s was calculated with another NN potential than %s\n(sha256 %s...).  --force replaces it.'
                 % (rel(path), rel(potential), str(old['parameters'].get('nn_potential_sha256'))[:10]))
    print('  stored Phi exists: %s' % rel(path))
    print_warnings(old['result'])
    return True


def print_warnings(res):
    """Prints the warnings of the solver kept with a stored Phi (its /result)."""
    if res.get('warnings'):
        print('  WARNING: the solution is %s.' % res['warnings'])


def stem_of(rec):
    """Name of a stored Phi without 'phi-' and '.h5': the label of the files derived from it."""
    return os.path.basename(rec['path'])[len('phi-'):-len('.h5')]


def forces_name(p):
    """The forces in the name of a two-nucleon density file, from the parameters of its Phi.  A potential given by the
    user has its label and the first ten digits of its sha256 in place of the name of the SMS potential; a label with one
    of the words at which the readers of these names split is replaced."""
    if p.get('Lambda_MeV') is not None:
        return 'chiralsmsN4LO+3nfN2LO-lambda450'
    label = re.sub(r'[^A-Za-z0-9_+-]', '-', str(p.get('nn_potential_label')))
    if any(x in label for x in ('lambda', 'MeV', 'deg', 'body', 'omegaH', 'Ntotmax', 'denshash', 'generated')):
        label = 'potential'
    return '%s-%s+3nfN2LO-lambda450' % (label, p['nn_potential_sha256'][:10])


def density_info(rec, quantity, **kin):
    """Record of a density file: quantity, Phi file and its checksums, date, revision, kinematics."""
    rev, modified = revision()
    d = dict(format='generate-dens density', quantity=quantity, phi_file=os.path.basename(rec['path']),
             created=time.strftime('%Y-%m-%dT%H:%M:%S%z'), code_revision=rev, code_modified_since_revision=modified)
    d.update(kin)
    d['phi_sha256'] = {k: v['sha256'] for k, v in rec['files'].items()}
    d['phi_parameters'] = rec['parameters']
    d['phi_result'] = rec['result']
    return d


def describe(path, info):
    """Parameters of a density file: attribute 'generateDens' of an HDF5 file, FILE.json otherwise."""
    if path.endswith('.h5'):
        import h5py
        with h5py.File(path, 'r+') as f:
            f.attrs['generateDens'] = json.dumps(info)
    else:
        with open(path + '.json', 'w') as f:
            json.dump(info, f, indent=1)


def recorded(path):
    """The record that describe has stored with a density file; None if there is none."""
    if path.endswith('.h5'):
        import h5py
        with h5py.File(path, 'r') as f:
            return json.loads(plain(f.attrs['generateDens'])) if 'generateDens' in f.attrs else None
    if os.path.isfile(path + '.json'):
        return json.loads(read_text(path + '.json'))
    return json.loads(read_text(path)) if path.endswith('.json') else None


def show(path):
    """Prints the record of a Phi file or a density file."""
    if not os.path.isfile(path):
        sys.exit('No such file: %s' % path)

    def table(title, d):
        """Prints a dictionary as an indented table."""
        print(title)
        for k, v in d.items():
            if isinstance(v, dict):
                table('  %s' % k, {'  ' + a: b for a, b in v.items()})
            else:
                v = str(v)
                print('  %-34s %s' % (k, v if len(v) < 300 else v[:120] + ' ... (%d characters)' % len(v)))

    def setup(p):
        """The set-up of a Phi of an oscillator nucleus in words, for the title line ('' for another nucleus)."""
        osc = NUCLEI.get(p.get('nucleus'), {}).get('solver') == 'oscillator'
        return ' (%s)' % setup_text(setup_of(p), True) if osc else ''
    rec = read_record(path) if path.endswith('.h5') else None
    if rec:
        print('%s: stored Phi%s' % (path, setup(rec['parameters'])))
        table('parameters', rec['parameters'])
        table('result', rec['result'])
        table('provenance', rec['provenance'])
        table('files (as written by the programs)', {k: '%d bytes, sha256 %s' % (v['bytes'], v['sha256']) for k, v in rec['files'].items()})
        return
    info = recorded(path)
    if info is None:
        sys.exit('%s: no parameters of generateDens.py stored with this file.' % path)
    table('%s: density%s' % (path, setup(info.get('phi_parameters') or {})), info)


def setup_of(p):
    """Key of the set-up (srg_setup) of a stored Phi of an oscillator nucleus, from its parameters.  Records before
    20 Dec 2026 do not name the SRG: it was evolved at the energy of the run with the stock cuts."""
    om = float(p.get('omega_MeV', 0))
    return ('%g' % om,) + srg_choice(om, p.get('srg_source_omega_MeV'), p.get('srg_cuts'))


def setup_text(key, cuts=False):
    """A set-up in the words of the messages, as 'hbar omega = 16 MeV, FC-SRG 32->16'.  The cut set is named if it
    is not the default one of that SRG, or if cuts is set."""
    om, src, c = key
    text = 'hbar omega = %s MeV, %s' % (om, 'FC-SRG %s->%s' % (src, om) if src else 'three-nucleon SRG evolved at %s MeV' % om)
    return text + (', %s cuts' % c if cuts or c != ('large' if src else 'stock') else '')


def setup_options(nuc, key):
    """The options of phi and density that give a set-up for the nucleus, each with a blank before it: none for
    its default set-up, and --omega only for an oscillator energy other than its default one."""
    om, src, cuts = key
    first = None if abs(float(om) - NUCLEI[nuc]['omega']) < 1e-9 else float(om)
    for o in (first, float(om)):
        for srg_om, direct in ((None, False), (None, True), (float(src or om), False)):
            for c in (None, cuts):
                if srg_setup(nuc, o, srg_om, c, direct)[2] == key:
                    return ''.join([' --omega %g' % o if o is not None else '', ' --srg-direct' if direct else '',
                                    ' --srg-omega %g' % srg_om if srg_om is not None else '', ' --srg-cuts ' + c if c else ''])
    return ''


def other_setups(s, nuc, recs):
    """Lines that name the stored Phi of set-ups other than the one asked for (recs): their N_max and the options
    that take them."""
    groups = {}
    for r in recs:
        groups.setdefault(setup_of(r['parameters']), set()).add(r['parameters'].get('N_max') or 0)
    if not groups:
        return []
    return (['Stored in %s for another set-up (to use them: the options at the end of the line, or --phi FILE):'
             % rel(target(s, 'PHI_DIR', nuc))]
            + ['  N_max = %s with %s:  %s' % (', '.join(str(x) for x in sorted(groups[k])), setup_text(k),
                                              setup_options(nuc, k).strip() or 'no set-up option (the default of %s)' % nuc)
               for k in sorted(groups, key=str)])


def list_records(s, nuclei):
    """Prints one line for each stored Phi of the nuclei.  The column '3N SRG' is the three-nucleon SRG of its set-up:
    'FC 32->16 large' for FC-SRG from 32 MeV with the large cuts, 'at omega' for an SRG evolved at the energy of the
    run (with the cut set if it is not the stock one)."""
    form = '%-5s %-6s %-6s %-14s %-16s %-16s %-17s %s'
    print(form % ('', 'N_max', 'omega', 'E (MeV)', 'potential', '3N SRG', 'created', 'file'))
    n = osc = 0
    for nuc in nuclei:
        for r in records(s, nuc):
            p, e = r['parameters'], r['result']
            om, src, cuts = setup_of(p) if oscillator(nuc) else (None, None, None)
            srg = 'FC %s->%s %s' % (src, om, cuts) if src else 'at omega' + ('' if cuts in (None, 'stock') else ' ' + cuts)
            srg = '-' if cuts is None else srg
            print(form % (nuc, p.get('N_max', '-'), p.get('omega_MeV', '-'),
                          '%.6f' % e['energy_MeV'] if 'energy_MeV' in e else '-', p.get('nn_potential_label', '-'), srg,
                          str(r['provenance'].get('created', ''))[:16], rel(r['path'])))
            n, osc = n + 1, osc + oscillator(nuc)
    if not n:
        print('  no stored Phi in %s' % ', '.join(rel(target(s, 'PHI_DIR', x)) for x in nuclei))
    if osc:
        print("3N SRG: 'FC a->b' = FC-SRG, the three-nucleon SRG evolved at a MeV and converted to omega = b MeV\n"
              "        (docs/fc-srg/fc-srg.pdf); 'at omega' = evolved at omega itself (--srg-direct), stock cuts if none\n"
              "        is named.")


# ---------------------------------------------------------------------------------------------------- memory
def free_memory():
    """Free memory of this computer in GB: what programs can still take, or all of it where /proc/meminfo is missing."""
    try:
        with open('/proc/meminfo') as f:
            for line in f:
                if line.startswith('MemAvailable'):
                    return int(line.split()[1]) / 2.0**20
    except OSError:
        pass
    try:
        return os.sysconf('SC_PHYS_PAGES') * os.sysconf('SC_PAGE_SIZE') / 2.0**30
    except (ValueError, OSError):
        return 0.0


def oscillator_cost(nuc, nmax):
    """Memory (GB) and time of Phi_3 for a nucleus solved in the oscillator basis."""
    cost = NUCLEI[nuc]['cost']
    if nmax in cost:
        return cost[nmax]
    top = max(cost)
    if nmax > top:                                     # memory grows like N_max^14 (6n - 4 with n = 3)
        return cost[top][0] * (nmax / float(top)) ** 14, 'days'
    return cost[min(k for k in cost if k >= nmax)]


def oscillator_suggest(nuc):
    """Largest N_max with a measured cost that fits into the free memory."""
    cost, free = NUCLEI[nuc]['cost'], free_memory()
    fit = [n for n in sorted(cost) if cost[n][0] <= 0.8 * free and n <= min(NUCLEI[nuc]['measured'], NUCLEI[nuc]['suggest'])]
    return (fit[-1] if fit else min(cost)), free


def rho3_size(nuc, nmax):
    """Size in GB of the moments of rho_3(q): measured, or extrapolated with the growth of the last two values."""
    known = NUCLEI[nuc]['rho3']
    if nmax in known:
        return known[nmax]
    lo, hi = sorted(known)[-2:]
    if nmax < min(known):
        return known[min(known)]
    if nmax < hi:
        return known[min(k for k in known if k >= nmax)]
    return known[hi] * (known[hi] / known[lo]) ** ((nmax - hi) / float(hi - lo))


def quanta0(a):
    """Oscillator quanta of the lowest configuration of a nucleons (the programs count them in their cut N)."""
    q, shell = 0, 0
    while a > 0:
        k = min(a, 2 * (shell + 1) * (shell + 2))
        q, a, shell = q + k * shell, a - k, shell + 1
    return q


def offer_phi(s, a, reason, notes=()):
    """No stored Phi (or none asked for explicitly): propose one, ask, return True to go on.  notes: lines printed
    after the reason (other_setups)."""
    nuc, folder = a.nucleus, rel(target(s, 'PHI_DIR', a.nucleus))
    if reason:
        print('Calculation of Phi is required to generate densities. No Phi values for %s%s found in %s.'
              % (nuc, reason if isinstance(reason, str) else '', folder))
    for line in notes:
        print(line)
    if oscillator(nuc):
        if a.Nmax is None:
            a.Nmax, free = oscillator_suggest(nuc)
        else:
            free = free_memory()
        ram, t = oscillator_cost(nuc, a.Nmax)
        q = 'Create Phi with N_max = %d (%s) now? Estimated %.1f GB of memory (%.0f GB free here) and about %s.' % (
            a.Nmax, setup_text(a.setup), ram, free, t)
        if ram > free:
            q = 'N_max = %d needs about %.0f GB of memory, more than the %.0f GB free here. Start anyway?' % (a.Nmax, ram, free)
        example = 'python3 generateDens.py phi %s --Nmax 8%s' % (nuc, setup_options(nuc, a.setup))
    else:
        q = 'Create Phi (the Faddeev wave function, set %s) now? About 2 min, below 1 GB of memory.' % a.set
        example = 'python3 generateDens.py phi %s --set pub' % nuc
    if confirm(q, a.yes):
        return True
    print('Otherwise, run the script again with the parameters specified, for example: %s' % example)
    return False


# ---------------------------------------------------------------------------- A >= 4: oscillator basis, evolved forces
def srg_choice(om, srg_om, cuts):
    """The three-nucleon SRG of a run at the oscillator energy om: (source energy of FC-SRG as a string, or None if
    the SRG is evolved at om itself; cut set).  srg_om: the energy the SRG is evolved at, None for om; with
    srg_om = om nothing is converted.  The default cut set is 'stock' without srg_om and 'large' with it."""
    src = '%g' % float(srg_om) if srg_om is not None and abs(float(srg_om) - float(om)) > 1e-9 else None
    return src, cuts or ('stock' if srg_om is None else 'large')


def srg_setup(nuc, omega=None, srg_omega=None, cuts=None, direct=False):
    """Set-up of a run of an oscillator nucleus from its options (None, False: not given) and its line in NUCLEI:
    (oscillator energy in MeV; energy at which the three-nucleon SRG is evolved, None for the oscillator energy;
    key).  The key tells the stored Phi apart: (oscillator energy, source energy of FC-SRG or None, cut set), the
    energies as strings (srg_choice).  direct (--srg-direct): the SRG is evolved at the oscillator energy itself,
    which is SRG_OMEGA if omega is not given."""
    n = NUCLEI[nuc]
    if direct:
        om, srg_om = SRG_OMEGA if omega is None else omega, None
    else:
        om, srg_om = n['omega'] if omega is None else omega, n['srg_omega'] if srg_omega is None else srg_omega
    return float(om), srg_om, ('%g' % om,) + srg_choice(om, srg_om, cuts)


def srg_folders(top, key):
    """Folders of the three-nucleon SRG files of a set-up below top, and the tag of its file names: (the set evolved
    for its whole space, at the source energy of FC-SRG or else at the oscillator energy; the set a run reads if it
    is another one; tag).  The file names do not carry the cuts, so each set has a folder of its own."""
    om, src, cuts = key
    full = os.path.join(top, 'om%s-%s-full' % (src or om, cuts))
    if src:
        return full, os.path.join(top, 'om%s-from%s-%s' % (om, src, cuts)), 'srg3=from%s-%s' % (src, cuts)
    return full, os.path.join(top, 'om' + om + ('' if cuts == 'stock' else '-' + cuts)), '' if cuts == 'stock' else 'srg3=' + cuts


def srg_checker():
    """The module directphi/tools/check_srg3.py."""
    tools = os.path.join(ROOT, 'directphi', 'tools')
    if tools not in sys.path:
        sys.path.insert(0, tools)
    import check_srg3
    return check_srg3


def check_set(folder, cfp, avg, env):
    """The files of a three-nucleon SRG folder belong to the three-nucleon states and to the bare NN potential they were
    made with.  The states are fixed only by the block files in cfp: BLOCKS.json in the folder holds the sha256 of those
    files, from the first use of the folder on.  The potential (avg: its charge average) is named by a checksum in the
    files; for a set made before the files had one, the bare Hamiltonian is calculated once in the small channels and its
    lowest eigenvalue compared with the one in the files (a3_srg_t check), and BLOCKS.json keeps the result.  Stops if
    the states or the potential are others."""
    check, path, have = srg_checker(), os.path.join(folder, 'BLOCKS.json'), manifest(cfp)
    data = json.loads(read_text(path)) if os.path.isfile(path) else {'blocks': have}
    if 'blocks' not in data:                              # first form of the file: the blocks only
        data = {'blocks': data}
    bad = [k for k, v in data['blocks'].items() if have.get(k) != v]
    if bad:
        sys.exit('The three-nucleon SRG files in %s were made with other three-nucleon states than those in\n%s (%d of %d files '
                 'differ or are missing, e.g. %s).  Put the old files back, or remove\nthe SRG folder: the set is then made again.'
                 % (rel(folder), rel(cfp), len(bad), len(data['blocks']), bad[0]))
    crc, known = check.crc32(avg), check.folder_potential(folder)
    if known is None:
        # T = 3/2 needs the NN potential only; T = 1/2 also the matrix of the three-nucleon force, if it was kept
        todo = [(f, '3', 'none') for f in sorted(glob.glob(os.path.join(folder, 'srg3_T3_J*.bin')))]
        todo += [(os.path.join(folder, 'srg3_T1_J9m.bin'), '1', f) for f in glob.glob(os.path.join(folder, 'tnf_N*_J9m.bin'))]
        print('  %-18s ...' % '3N SRG: potential', end='', flush=True)
        for f, twot, force in todo:
            rc, out = out_of([os.path.join(ROOT, 'directphi', 'a3_srg_t'), 'check', f, twot, avg, force, cfp], env=env)
            if rc:
                print(' FAILED')
                sys.exit('%s does not belong to the NN potential %s:\n%s' % (rel(f), rel(avg), out[-600:]))
        print(' the same in %d channels' % len(todo))
    elif known != crc:
        sys.exit('The three-nucleon SRG files in %s were made with another NN potential than %s.\nRemove the folder (the set is '
                 'then made again), or name the potential of the set with --potential.' % (rel(folder), rel(avg)))
    if 'nn_potential' not in data or not os.path.isfile(path):
        data['nn_potential'] = dict(file=rel(avg), crc32=crc, sha256=sha256(avg))
        write_text(path, json.dumps(data, indent=0))


def oscillator_inputs(s, env, om, user, label, srg_om=None, cuts=None, yes=False, direct=False):
    """NN potential (bare on the fine mesh, charge average, SRG) and three-nucleon SRG files; made if missing.
    user: potential file given by the user, None for the table made by nn/ (label is then not used).  srg_om, cuts: srg_choice.  FC-SRG: the
    set at the source energy is made for its whole space (once, after a question) and converted to om into a folder
    of its own.  With srg_om = om that set is read as it is.  direct: --srg-direct was given (named in the warning)."""
    py, d, hob = s['PYTHON'], os.path.join(ROOT, 'directphi'), os.path.join(ROOT, 'hobasis')
    third = '0.3333333333333333'
    if user:
        bare = os.path.abspath(os.path.expanduser(user))
        if not os.path.isfile(bare):
            sys.exit('No such potential file: %s' % bare)
        n, _, p1 = potential_mesh(bare)
        if n != 248 or abs(p1 - 35.98402309428154) > 1e-6:
            sys.exit('%s: %d mesh points up to %.4f fm^-1.  The oscillator chain needs the mesh radial_mesh(200, 48, 5, 10, 36)\n'
                     '(248 points up to 35.9840 fm^-1): python3 nn/make_mesh.py 200 48 5 10 36 MESHFILE' % (bare, n, p1))
        digest = sha256(bare)
        base = os.path.join(d, 'output', 'pot-' + digest[:10])
        lg = os.path.join(base, 'logs')
        avg, evo, u = (os.path.join(base, x) for x in ('vnn_avg.bin', 'vnn_srg1.88.bin', 'u_srg1.88.bin'))
        srgdir = os.path.join(base, 'om' + om)
        label = label or os.path.splitext(os.path.basename(bare))[0]
        desc, lam = 'file given by the user: ' + bare, None
        print('  NN potential %s (derived files in %s)' % (bare, rel(base)))
        print('  Note: the three-nucleon force stays the N2LO force of Lambda = 450 MeV (c_D, c_E of hobasis/src/a3_tnf.f90).')
    else:
        o, lg = os.path.join(hob, 'output'), os.path.join(hob, 'logs')
        mesh, bare = os.path.join(o, 'mesh_200_48_5_10_36.dat'), os.path.join(o, 'vnn_sms450_fine.bin')
        avg, evo, u = (os.path.join(o, x) for x in ('vnn_sms450_fine_4He.bin', 'vnn_sms450_fine_4He_srg1.88.bin',
                                                    'u_sms450_fine_4He_srg1.88.bin'))
        srgdir = os.path.join(d, 'output', 'om' + om)
        nn = os.path.join(ROOT, 'nn')
        if not os.path.exists(bare):
            step('mesh', [py, 'make_mesh.py', '200', '48', '5', '10', '36', mesh], nn, os.path.join(lg, 'make_mesh_fine.log'), [mesh], env)
        step('NN potential', [py, 'make_vnn.py', '--mesh', mesh, '--lambda', '450', '--out', bare], nn,
             os.path.join(lg, 'make_vnn_fine.log'), [bare], env)
        label, desc, lam = 'LambdaCut=450', 'SMS N4LO+, Lambda = 450 MeV (nn/make_vnn.py)', 450.0
    step('charge average', ['./vnn_avg', bare, avg, third, third, third], hob, os.path.join(lg, 'vnn_avg.log'), [avg], env)
    step('NN SRG', [os.path.join(ROOT, 'srg', 'srg_nn'), avg, '1.88', evo, u, '200', '48', '5', '10', '36'], hob,
         os.path.join(lg, 'srg_nn.log'), [evo, u], env)
    names = ['srg3_T%d_J%d%s.bin' % (t, j, p) for t in (1, 3) for j in (1, 3, 5, 7, 9) for p in 'pm']
    src, cuts = srg_choice(om, srg_om, cuts)
    full, srgdir, tag = srg_folders(os.path.dirname(srgdir), (om, src, cuts))

    def stored(folder):
        """True if the folder holds every file of a three-nucleon SRG set.  A file whose size does not follow from its
        header, left by an interrupted run of an older version, is removed first."""
        for path in (os.path.join(folder, x) for x in names):
            if os.path.exists(path):
                try:
                    check.srg_header(path)
                except check.Refused as err:
                    print('  %s is made again: %s' % (rel(path), err))
                    os.remove(path)
        return all(os.path.exists(os.path.join(folder, x)) for x in names)
    check = srg_checker()

    def whole_space(who, why):
        """The set evolved for its whole space (folder full).  If it is missing it is made after a question, which says
        who needs it, what it is, where it is kept, what it costs and why it is needed."""
        if not stored(full) and not confirm(
                '  %s: the three-nucleon SRG evolved once at %s MeV (%s cuts) and kept in\n  %s, about %s.\n  %s\n  Start it?'
                % (who, src or om, cuts, rel(full), SRG_CUTS[cuts]['cost'], why), yes):
            sys.exit('Not started.  --yes starts it without the question.  --srg-direct does without this set: the SRG is then\n'
                     'evolved at the working hbar omega itself (docs/fc-srg/fc-srg.pdf).')
        step('3N SRG, %s MeV' % (src or om), ['./run_srg_om.sh', src or om, env['OMP_NUM_THREADS'], avg, full, 'full'], d,
             os.path.join(full, 'run_srg_om.log'), [os.path.join(full, x) for x in names], dict(env, SRG_CUTS=cuts))
    if src:
        # FC-SRG: source set at src for its whole space, converted to om (the source is needed only for a new conversion)
        if stored(srgdir):
            print('  %-18s exists (FC-SRG %s->%s, %s)' % ('3N SRG', src, om, rel(srgdir)))
        else:
            whole_space('FC-SRG needs its source set', 'It is converted to the working hbar omega because the SRG space at %s MeV '
                        'itself is too small (docs/fc-srg/fc-srg.pdf).' % om)
            step('3N SRG to %s MeV' % om, ['./run_freqconv.sh', full, om, srgdir, env['OMP_NUM_THREADS'], evo,
                                           os.path.join(d, 'output', 'cfp')], d, os.path.join(srgdir, 'run_freqconv.log'),
                 [os.path.join(srgdir, x) for x in names], env)
    else:
        if all(abs(float(om) - e) > 1e-9 for e in (SRG_OMEGA, SRG_CUTS[cuts]['omega'])):
            print('  Warning: the three-nucleon SRG is evolved at %s MeV itself%s (%s cuts, chosen at %g MeV).\n'
                  '  Its oscillator space is too small there: 4He comes out -27.32 MeV this way at 18 MeV, -28.27 MeV with\n'
                  '  FC-SRG 32->18.  FC-SRG avoids it: --srg-omega 32%s (docs/fc-srg/fc-srg.pdf).'
                  % (om, ', as --srg-direct asks' if direct else '', cuts, SRG_CUTS[cuts]['omega'],
                     ' in place of --srg-direct' if direct else ''))
        if cuts != 'stock' and not stored(srgdir) and (stored(full) or srg_om is not None):
            # the set stored for its whole space is read as it is: with srg_om = om it is the source set of FC-SRG
            whole_space('This set-up needs the source set of FC-SRG', 'It is read as it is here; FC-SRG converts it to the other '
                        'oscillator energies (docs/fc-srg/fc-srg.pdf).')
            srgdir = full
        else:
            stored(srgdir)
            cmd = ['./run_srg_om.sh', om, env['OMP_NUM_THREADS']] + ([avg, srgdir] if user else [])
            step('3N force and SRG', cmd, d, os.path.join(srgdir, 'run_srg_om.log'), [os.path.join(srgdir, x) for x in names],
                 dict(env, SRG_CUTS=cuts))
    check_set(srgdir, os.path.join(d, 'output', 'cfp'), avg, env)
    return dict(bare=bare, avg=avg, evo=evo, u=u, srgdir=srgdir, srg=[os.path.join(srgdir, x) for x in names], label=label,
                desc=desc, lam=lam, user=bool(user), src=src, cuts=cuts, srcdir=full if src else None, tag=tag)


def oscillator_namelists(nuc, w, pre, nt, omega, inp, natcut=True):
    """Writes the namelists of phi3_solve and phi3_dens into the folder w; returns {solve, dens12, dens3, dens3nat: text}.  natcut: the
    natural states of rho_3 in dens3nat are kept down to the weight 1e-8 and its moments up to the multipole 8 (at
    N_max 14 of 6Li: 7.8 times faster, a ninth of the disk space, density files changed by about 1e-5);
    False keeps all states and multipoles (defaults of phi3_dens)."""
    n = NUCLEI[nuc]
    # wcoul: share of the proton pairs among the pairs with isospin 1 (T = 0)
    common = ("ma=%d, twoJ=%d, par=%d, twoT=%d, ntot=%d, omega=%s, wcoul=0.3333333333333333,\n fpot='%s',\n srg1='%s',\n"
              " srg3='%s',\n cfpdir='output/cfp', towerdir='output/tower'" %
              (n['A'], n['twoJ'], n['parity'], n['twoT'], nt, repr(float(omega)), inp['evo'],
               os.path.join(inp['srgdir'], 'srg3_T1'), os.path.join(inp['srgdir'], 'srg3_T3')))
    dens = "&run %s,\n twoMT=%d, phi='%s_phi.bin', out='%s', " % (common, 2 * n['Z'] - n['A'], pre, pre)
    nml = {'solve': "&run %s,\n out='%s', mode='lanczos', nlanc=400, tol=1.0e-7 /\n" % (common, pre),
           'dens12': dens + "qmom=.false., pair=.true., single=.true. /\n",
           'dens3': dens + "qmom=.true., stream=.true. /\n",
           'dens3nat': dens + "qmom=.true., stream=.true., natq=.true.%s /\n" % (', nateps=1.0e-8, lmaxq=8' if natcut else '')}
    os.makedirs(w, exist_ok=True)
    for k, text in nml.items():
        if any(len(x) > 380 for x in text.split("'")):
            sys.exit('A path is too long for the programs (400 characters): choose a shorter target folder.')
        write_text(os.path.join(w, k + '.nml'), text)
    return nml


def found(pattern, text, cast=float, last=True):
    """The last (or first) match of the pattern in the text, converted with cast; None if there is none."""
    m = re.findall(pattern, text)
    if not m:
        return None
    m = m[-1] if last else m[0]
    return tuple(cast(x) for x in m) if isinstance(m, tuple) else cast(m)


def oscillator_phi(s, a):
    """Phi_3 solved for in the oscillator basis, Phi_2 and Phi_1 from it; returns the path of the stored Phi."""
    need_built('srg', 'hobasis', 'directphi')
    env, d = run_env(s), os.path.join(ROOT, 'directphi')
    nuc, n = a.nucleus, NUCLEI[a.nucleus]
    om, nt = '%g' % a.omega, a.Nmax + quanta0(n['A'])  # the codes count N <= N_max + quanta of the lowest configuration
    if a.Nmax < 0 or (nt - n['parity']) % 2:
        sys.exit('N_max of the %s ground state is %s and not negative.' % (nuc, 'odd' if (quanta0(n['A']) - n['parity']) % 2 else 'even'))
    print('%s, N_max = %d, %s, %s threads' % (nuc, a.Nmax, setup_text(a.setup), env['OMP_NUM_THREADS']))
    inp = oscillator_inputs(s, env, om, a.potential or s.get('NN_POTENTIAL_FINE'), a.label, a.srg_omega, a.srg_cuts, a.yes,
                            a.srg_direct)
    stem = 'N_max=%d-omegaH=%s-lambdaSRG=%.3f-%s' % (a.Nmax, om, SRG_LAMBDA, potential_tag(inp['label'], inp['bare'], inp['user']))
    stem += '-' + inp['tag'] if inp['tag'] else ''
    nd = target(s, 'PHI_DIR', nuc)
    rec, w = os.path.join(nd, 'phi-%s.h5' % stem), os.path.join(nd, 'work', stem)
    pre = os.path.join(w, n['prefix'])
    if not a.force and stored_phi(rec, inp['bare']):
        return rec
    nml = oscillator_namelists(nuc, w, pre, nt, a.omega, inp)
    cfp = os.path.join(d, 'output', 'cfp')
    for f in glob.glob(pre + '_lanczos*.tmp'):            # left by an interrupted run
        os.remove(f)
    step('Phi_3', ['./phi3_solve', os.path.join(w, 'solve.nml')], d, os.path.join(w, 'solve.log'), [pre + '_phi.bin'], env, a.force,
         dict(namelist=nml['solve'], nn_potential=sha256(inp['evo']), srg=manifest(inp['srgdir'], 'srg3_*.bin'), cfp=manifest(cfp)))
    step('Phi_2, Phi_1', ['./phi3_dens', os.path.join(w, 'dens12.nml')], d, os.path.join(w, 'dens12.log'),
         [pre + x for x in DENS12], env, a.force, dict(namelist=nml['dens12'], phi3=sha256(pre + '_phi.bin')))
    sl, dl = read_text(os.path.join(w, 'solve.log')), read_text(os.path.join(w, 'dens12.log'))
    it = found(r'iteration\s+(\d+): E =\s*(-?[\d.]+) MeV, residual\s*([\dE.+-]+)', sl, str)
    if not it:
        sys.exit('No energy in %s' % os.path.join(w, 'solve.log'))
    energy = float(it[1])
    dims = found(r'dim V \(Phi_n\)\s+(\d+) \(\s*(\d+) sectors\), dim W \(Phi_n\+1\)\s+(\d+)', sl, int) or (None, None, None)
    # level 4 is a product level where it is used by the projector only: then Phi_4 is written on its rows
    states = found(r'states: level 3:\s*(\d+)', sl, int), found(r'level 4:\s+\d+ channels,\s+(\d+) antisymmetric states', sl, int)
    warn = warnings_of(sl)
    end = found(r'\[end\] wall\s+([\d.]+) s; memory now\s+[\d.]+ GB, peak\s+([\d.]+) GB', sl) or (None, None)
    par = dict([
        ('nucleus', nuc), ('A', n['A']), ('Z', n['Z']), ('N', n['A'] - n['Z']), ('twoJ', n['twoJ']), ('parity', '+-'[n['parity']]),
        ('twoT', n['twoT']), ('twoMT', 2 * n['Z'] - n['A']),
        ('method', 'direct solution for Phi_3: lowest eigenvector of %d P (h_3 x 1) P (directphi/phi3_solve); '
                   'Phi_2 = S^T Phi_3, Phi_1 = S^T Phi_2 (directphi/phi3_dens)' % (n['A'] * (n['A'] - 1) * (n['A'] - 2) // 6)),
        ('basis', 'Jacobi oscillator states, antisymmetric among the active nucleons; spectators of Phi_3: antisymmetric '
                  'states, of Phi_2 and Phi_1: [antisymmetric state of three nucleons] x [nucleon] (x [nucleon])'),
        ('N_max', a.Nmax), ('N_total_max', nt), ('omega_MeV', float(a.omega)),
        ('nn_potential', inp['desc']), ('nn_potential_label', inp['label']), ('Lambda_MeV', inp['lam']),
        ('nn_potential_file', rel(inp['bare'])), ('nn_potential_sha256', sha256(inp['bare'])),
        ('nn_charge_average', 'np, pp, nn with weights 1/3 (hobasis/vnn_avg)'), ('coulomb_weight', 1.0 / 3.0),
        ('three_nucleon_force', 'N2LO, Lambda = 450 MeV, c1 = -1.23, c3 = -4.65, c4 = 3.28, cD = 0.8918, cE = -0.38595 (hobasis/a3_tnf)'),
        ('lambda_SRG_fm^-1', SRG_LAMBDA),
        ('srg', 'NN force evolved in the two-nucleon space (srg/srg_nn), NN + 3N forces in the three-nucleon space (directphi/a3_srg_t)'),
        ('nn_potential_evolved_file', rel(inp['evo'])), ('nn_transformation_file', rel(inp['u'])),
        ('srg_source_omega_MeV', float(inp['src'] or om)), ('srg_cuts', inp['cuts']), ('srg_cuts_N', SRG_CUTS[inp['cuts']]['N']),
        ('srg_conversion', 'FC-SRG %s->%s: three-nucleon SRG evolved at %s MeV for its whole space (directphi/run_srg_om.sh, '
                           'folder %s) and converted to %s MeV (directphi/run_freqconv.sh)'
                           % (inp['src'], om, inp['src'], rel(inp['srcdir']), om)
                           if inp['src'] else 'none: three-nucleon SRG made at the oscillator energy of the run'),
        ('srg_files_folder', rel(inp['srgdir'])), ('three_nucleon_states_folder', rel(cfp)),
        ('lanczos_tolerance_MeV', 1.0e-7)])
    res = dict([
        ('energy_MeV', energy), ('binding_energy_MeV', -energy), ('residual_MeV', float(it[2])), ('lanczos_iterations', int(it[0])),
        ('kinetic_energy_MeV', found(r'<T> from rho_3:\s*([\d.]+) MeV', dl)),
        ('dimension_Phi_3', dims[0]), ('sectors_Phi_3', dims[1]),
        ('dimension_Phi_4' if states[1] else 'dimension_Phi_4_product_basis', dims[2]),
        ('antisymmetric_states_3N', states[0]), ('antisymmetric_states_4N', states[1]),
        ('norm_Phi_2_minus_1', found(r'Phi_2 = S\^T Phi_3:.*?norm - 1 =\s*([\dE.+-]+)', dl)),
        ('norm_Phi_1_minus_1', found(r'Phi_1 = S\^T Phi_2.*?norm - 1 =\s*([\dE.+-]+)', dl)),
        ('peak_memory_GB', end[1]), ('wall_time_s', end[0]), ('warnings', '; '.join(warn) or None)])
    write_record(rec, par, res, provenance(s),
                 {'phi3.bin': pre + '_phi.bin', 'phi2.bin': pre + '_phi2.bin', 'phi1.bin': pre + '_phi1.bin'},
                 {k: os.path.join(w, k) for k in ('solve.nml', 'solve.log', 'dens12.nml', 'dens12.log')},
                 {'three_nucleon_states': manifest(cfp), 'srg_files': manifest(inp['srgdir'], 'srg3_*.bin')})
    print('  E = %.6f MeV (residual %.1e MeV, %d iterations)' % (energy, float(it[2]), int(it[0])))
    print_warnings(res)
    print('  -> %s' % rel(rec))
    return rec


def check_tables(rec, key, folder):
    """The tables a stored Phi refers to must be the ones on this computer."""
    want = rec['tables'].get(key, {})
    have = manifest(folder, 'srg3_*.bin' if key == 'srg_files' else '*.bin')
    bad = [k for k, v in want.items() if have.get(k) != v]
    if bad:
        sys.exit('%s was calculated with other %s than those in %s\n(%d of %d files differ or are missing, e.g. %s).  Its '
                 'amplitudes are coefficients in the basis of those\ntables, so they cannot be used with the tables here: '
                 'calculate Phi again (phi %s --Nmax %s --force).'
                 % (rel(rec['path']), key.replace('_', ' '), rel(folder), len(bad), len(want), bad[0],
                    rec['parameters'].get('nucleus'), rec['parameters'].get('N_max')))


def templates(s, nuc):
    """Downloaded two-nucleon density files that can give the layout of a density file of the nucleus:
    {(energy, angle): path}, as directphi/run_rho2.sh finds them."""
    out, top = {}, os.path.join(s.get('DENSITIES_ROOT', ''), 'densities-' + nuc, '2Ndensities')
    pat = re.compile(r'twobody-%s\.(\d{3})MeV-(\d{3})deg\.dens-%s\.denshash=' % (re.escape(nuc), re.escape(NUCLEI[nuc]['template'])))
    for folder, dirs, files in os.walk(top):
        dirs[:] = [x for x in dirs if not x.startswith('generated-') and x != 'unphys']
        for f in files:
            m = pat.match(f)
            if m and f.endswith('.v2.0.h5'):
                out.setdefault((int(m.group(1)), int(m.group(2))), os.path.join(folder, f))
    return out


def oscillator_density(s, a, rec):
    """4He, 6Li: moments of rho_n(q) from the stored Phi_3 and, for n = 2, the density files with the SRG
    transformation undone (directphi/run_rho2.sh)."""
    need_built('srg', 'hobasis', 'directphi')
    env, d = run_env(s), os.path.join(ROOT, 'directphi')
    p = rec['parameters']
    nuc, n = a.nucleus, NUCLEI[a.nucleus]
    nt, omega, om, stem = int(p['N_total_max']), float(p['omega_MeV']), '%g' % float(p['omega_MeV']), stem_of(rec)
    print('%s densities from %s (N_max = %d, %s, E = %.6f MeV), %s threads'
          % (nuc, rel(rec['path']), p['N_max'], setup_text(setup_of(p)), rec['result']['energy_MeV'], env['OMP_NUM_THREADS']))
    # a path in a stored Phi is relative to this folder if the file is inside it
    inp = oscillator_inputs(s, env, om, os.path.join(ROOT, p['nn_potential_file']) if p.get('Lambda_MeV') is None else None,
                            p.get('nn_potential_label'), p.get('srg_source_omega_MeV'), p.get('srg_cuts'), a.yes, a.srg_direct)
    print_warnings(rec['result'])
    if sha256(inp['bare']) != p.get('nn_potential_sha256'):
        sys.exit('The NN potential %s is not the one of %s any more.' % (rel(inp['bare']), rel(rec['path'])))
    check_tables(rec, 'three_nucleon_states', os.path.join(d, 'output', 'cfp'))
    if a.angles:
        check_tables(rec, 'srg_files', inp['srgdir'])
    nd, dd = target(s, 'PHI_DIR', nuc), target(s, 'DENSITY_DIR', nuc)
    w = os.path.join(nd, 'work', stem)
    pre = os.path.join(w, n['prefix'])
    extract(rec, 'phi3.bin', pre + '_phi.bin')
    nml = oscillator_namelists(nuc, w, pre, nt, omega, inp, not a.all_natural)
    # what the outputs of the steps are made from (step): Phi_3 and the namelist
    key = {k: dict(namelist=nml[k], phi3=rec['files']['phi3.bin']['sha256']) for k in ('dens12', 'dens3', 'dens3nat')}
    log = {k: os.path.join(w, k + '.log') for k in key}
    full, natural = [pre + '_rhoq_n3.bin'], [pre + '_natvec.bin', pre + '_nat_rho3q.bin']
    # The moments of rho_3(q) in the basis of the tower are a product of their own (--rho3).  A density file needs
    # them only between the natural states of rho_3 (natq of phi3_dens: a tenth of the disk space, less time and
    # memory); the full moments are used for it when they are asked for or already there.
    rho3 = a.rho3 or (bool(a.angles) and current(full, log['dens3'], key['dens3']))
    nat = bool(a.angles) and not rho3
    f = a.force
    # kinematic points of the density files, checked before the long steps
    points = []
    if a.angles:
        if not s.get('DENSITIES_ROOT'):
            sys.exit('A two-nucleon density file needs the downloaded %s file of that energy and angle as a template: set '
                     'DENSITIES_ROOT (python3 generateDens.py setup).' % nuc)
        have = templates(s, nuc)
        listed = ', '.join('%d MeV %d deg' % k for k in sorted(have)) or 'none'
        if a.energy is None and n['energy'] is None:
            sys.exit('A density file of %s needs --energy.  Downloaded files that give the layout: %s.' % (nuc, listed))
        energy = int(round(a.energy if a.energy is not None else n['energy']))
        points = [(energy, int(round(th))) for th in a.angles]
        miss = [k for k in points if k not in have]
        if miss:
            sys.exit('No downloaded two-nucleon density file of %s at %s (twobody-%s.<E>MeV-<theta>deg.dens-%s...) below\n%s.\n'
                     'It gives the momenta, the partial waves and the kinematics of the density file.  Found: %s.'
                     % (nuc, ', '.join('%d MeV %d deg' % k for k in miss), nuc, n['template'],
                        os.path.join(s['DENSITIES_ROOT'], 'densities-' + nuc, '2Ndensities'), listed))
    if (rho3 and not current(full, log['dens3'], key['dens3'])) or (nat and not current(natural, log['dens3nat'], key['dens3nat'])):
        need, free = rho3_size(nuc, int(p['N_max'])) * (1.0 if rho3 else 0.1), shutil.disk_usage(w).free / 1e9
        if need > 0.9 * free and not a.force:
            sys.exit('The moments of rho_3(q) for N_max = %d take about %.0f GB in %s; %.0f GB are free.\n'
                     'Use a smaller N_max or another PHI_DIR (--force starts anyway).' % (p['N_max'], need, rel(w), free))
    step('rho_1(q), rho_2(q)', ['./phi3_dens', os.path.join(w, 'dens12.nml')], d, log['dens12'], [pre + x for x in DENS12], env, f,
         key['dens12'])
    if rho3:
        step('rho_3(q)', ['./phi3_dens', os.path.join(w, 'dens3.nml')], d, log['dens3'], full, env, f, key['dens3'])
    if nat:
        step('rho_3(q), natural', ['./phi3_dens', os.path.join(w, 'dens3nat.nml')], d, log['dens3nat'], natural, env, f, key['dens3nat'])
    products = [('_rhoq_n1.bin', 'rho-n=1-%s.bin', 'moments of rho_1(q): every momentum transfer (format: directphi/README.md)'),
                ('_rhoq_n2.bin', 'rho-n=2-%s.bin', 'moments of rho_2(q): every momentum transfer (format: directphi/README.md)')]
    if rho3:
        products.append(('_rhoq_n3.bin', 'rho-n=3-%s.bin', 'moments of rho_3(q): every momentum transfer (format: directphi/README.md)'))
    for src, name, what in products:
        publish(pre + src, os.path.join(dd, name % stem), density_info(rec, what))
    for energy, th in points:
        env2 = dict(env, ENERGY=str(energy), OMEGA=om, SRGDIR=inp['srgdir'], UFILE=inp['u'], NUCLEUS=nuc, NUC_A=str(n['A']),
                    NUC_Z=str(n['Z']), TEMPLATE=n['template'], QDIR=str(n['qdir']), FORCES=forces_name(p),
                    SRGTAG='-' + inp['tag'] if inp['tag'] else '')
        name = ('twobody-%s.%03dMeV-%03ddeg.dens-%s-lambdaSRG%.3fsetNtotmax%02domegaH%s%s-phi3%s-back3N.h5'
                % (nuc, energy, th, env2['FORCES'], SRG_LAMBDA, nt, om, env2['SRGTAG'], '-qrev' if n['qdir'] == -1 else ''))
        made = os.path.join(w, 'rho2', name)
        step('rho_2, %d MeV, %d deg' % (energy, th), ['./run_rho2.sh', pre, str(nt), str(th), os.path.join(w, 'rho2')], d,
             os.path.join(w, 'rho2', 'run_%03d_%03d.log' % (energy, th)), [made], env2, f,
             dict(moments=key['dens3' if rho3 else 'dens3nat'], srg=rec['tables'].get('srg_files', {}), u=sha256(inp['u']),
                  template=os.path.basename(have[(energy, th)])))
        publish(made, os.path.join(dd, name),
                density_info(rec, 'two-nucleon density in the layout of the downloaded files; SRG transformation undone with '
                             'three-nucleon clusters (%d rho_2[U_3] - %d rho_2[U_2]); q orientation of the downloaded %s files'
                             % (n['A'] - 2, n['A'] - 3, nuc), energy_MeV=energy, angle_deg=th))


# ---------------------------------------------------------------------------- A = 3: Faddeev equation, bare forces
def faddeev_phi(s, a):
    """Faddeev wave function of 3He or 3H (= Phi_3); returns the path of the stored Phi."""
    nuc, st = a.nucleus, a.set
    need_built('faddeev')
    env, py = run_env(s), s['PYTHON']
    nn, rn = os.path.join(ROOT, 'nn'), os.path.join(ROOT, 'run')
    print('%s, set %s, %s threads' % (nuc, st, env['OMP_NUM_THREADS']))
    user = a.potential or s.get('NN_POTENTIAL_FADDEEV')
    if user:
        pot = os.path.abspath(os.path.expanduser(user))
        if not os.path.isfile(pot):
            sys.exit('No such potential file: %s' % pot)
        n, _, _ = potential_mesh(pot)
        if n != 64:
            sys.exit('%s: %d mesh points.  The Faddeev input uses the 64 points of nn/data/mesh_44_20_1_7_35.dat.' % (pot, n))
        label = a.label or os.path.splitext(os.path.basename(pot))[0]
        name, tag, desc, lam = 'pot-%s_%s_%s' % (sha256(pot)[:10], nuc, st), potential_tag(label, pot, True), 'file given by the user: ' + pot, None
        print('  NN potential %s' % pot)
        print('  Note: the three-nucleon force stays the N2LO force of Lambda = 450 MeV.')
    else:
        mesh, pot = os.path.join(nn, 'data', 'mesh_44_20_1_7_35.dat'), os.path.join(nn, 'data', 'vnn_sms_n4lop_lam450.bin')
        step('mesh', [py, 'make_mesh.py', '44', '20', '1', '7', '35', mesh], nn, os.path.join(nn, 'logs', 'make_mesh.log'), [mesh], env)
        step('NN potential', [py, 'make_vnn.py', '--mesh', mesh, '--lambda', '450', '--out', pot, '--ppset', 'default'], nn,
             os.path.join(nn, 'logs', 'make_vnn_lam450_default.log'), [pot], env)
        label, name, tag = 'LambdaCut=450', 'sms450_%s_%s' % (nuc, st), 'LambdaCut=450'
        desc, lam = 'SMS N4LO+, Lambda = 450 MeV (nn/make_vnn.py)', 450.0
    stem = 'j12max=5-lambdaSRG=0.000-%s-cE=%s' % (tag, st)
    nd = target(s, 'PHI_DIR', nuc)
    rec = os.path.join(nd, 'phi-%s.h5' % stem)
    if not a.force and stored_phi(rec, pot):
        return rec
    ce = '-0.384809' if st == 'fit' else '-0.38595'
    # the input of the tables of nn/ is the tracked run/inputs/<name>.nml; that of another potential is an output
    sub = 'output' if user else 'inputs'
    wf, nml = os.path.join(rn, 'output', name + '_full.wf'), os.path.join(rn, sub, name + '.nml')
    os.makedirs(os.path.join(rn, sub), exist_ok=True)
    potfile = pot if user else os.path.relpath(pot, rn)
    if len(potfile) > 500:
        sys.exit('The path of the potential file is too long for the program (512 characters).')
    text = (                                            # as run/inputs/sms450_<nuc>_<set>.nml, other potential
        "&input\n  nucleus = '%s', pot = 'FILE', potfile = '%s', t32 = .true., coulomb = .true.,\n"
        "  e1 = -8.0, e2 = -7.5, check_h = .true., check3d = 20, write_files = .true., full_wf = .true., lsumout = 99,\n"
        "  prefix = 'output/%s',\n"
        "  np1 = 44, np2 = 20, pa = 1.0, pb = 7.0, pc = 35.0, nq1 = 52, nq2 = 12, qa = 1.0, qb = 5.0, qc = 18.0, nx = 24,\n"
        "  j12max = 5,\n"
        "  tnf = .true., tnf_lambda = 450.0, tnf_c1 = -1.23, tnf_c3 = -4.65, tnf_c4 = 3.28, tnf_cd = 0.8918, tnf_ce = %s\n/\n"
        % (nuc, potfile, name, ce))
    write_text(nml, text)
    log = os.path.join(rn, 'logs', name + '.log')
    step('wave function', ['../faddeev/fad3n_tnf', '%s/%s.nml' % (sub, name)], rn, log, [wf], env, a.force,
         dict(namelist=text, nn_potential=sha256(pot)))
    tmp = rec + '.tmp'
    if os.path.exists(tmp):
        os.remove(tmp)
    step('Phi_3', [py, 'phi_io.py', 'pack', wf, tmp, nuc, st], os.path.join(ROOT, 'phi'), os.path.join(nd, 'work', 'phi3_%s.log' % stem),
         [tmp], env, True)
    import h5py
    with h5py.File(tmp, 'r') as f:
        at = {k: plain(v) for k, v in f.attrs.items()}
        nch = int(f['l12'].shape[0])
    z = NUCLEI[nuc]['Z']
    par = dict([
        ('nucleus', nuc), ('A', 3), ('Z', z), ('N', 3 - z), ('twoJ', 1), ('parity', '+'), ('twoT', 1), ('twoMT', int(at.get('twoMT', 2 * z - 3))),
        ('method', 'Faddeev equation in momentum space (faddeev/fad3n_tnf); Phi_3 is the wave function'),
        ('basis', 'partial waves [(l12 s12) j12, (l3 1/2) j3] J = 1/2, (t12 1/2) T = 1/2 and 3/2, on a momentum mesh'),
        ('j12_max', 5), ('channels', nch),
        ('nn_potential', desc), ('nn_potential_label', label), ('Lambda_MeV', lam),
        ('nn_potential_file', rel(pot)), ('nn_potential_sha256', sha256(pot)),
        ('three_nucleon_force', 'N2LO, Lambda = 450 MeV, c1 = -1.23, c3 = -4.65, c4 = 3.28, cD = 0.8918, cE = %s (set %s)' % (ce, st)),
        ('coulomb', 'point Coulomb force between the protons' if z == 2 else 'none'), ('lambda_SRG_fm^-1', 0.0), ('set', st)])
    energy = float(at['E_MeV'])
    res = dict([('energy_MeV', energy), ('binding_energy_MeV', -energy), ('kinetic_energy_MeV', at.get('T_MeV')),
                ('VNN_MeV', at.get('VNN_MeV')), ('V3N_MeV', at.get('V3N_MeV')), ('norm', at.get('norm')),
                ('warnings', '; '.join(warnings_of(read_text(log))) or None)])
    write_record(rec, par, res, provenance(s), {'wavefunction.wf': wf}, {'faddeev.nml': nml, 'faddeev.log': log}, start=tmp)
    print('  E = %.6f MeV' % energy)
    print_warnings(res)
    print('  -> %s' % rel(rec))
    return rec


def faddeev_density(s, a, rec):
    """3H, 3He: rho_1 and rho_2 at each kinematic point from the stored wave function (construct), written as
    density files."""
    nuc, p = a.nucleus, rec['parameters']
    if a.energy is None or not a.angles:
        sys.exit('The densities of %s are made per kinematic point: --energy E --angles THETA [THETA ...]' % nuc)
    need_built('construct')
    st, stem = p['set'], stem_of(rec)
    nd, dd = target(s, 'PHI_DIR', nuc), target(s, 'DENSITY_DIR', nuc)
    w = os.path.join(nd, 'work', stem)
    extract(rec, 'wavefunction.wf', os.path.join(w, 'sms450_%s_%s_full.wf' % (nuc, st)))
    env = dict(run_env(s), GENDENS_WFDIR=w)
    print('%s densities from %s (E = %.6f MeV), %s threads' % (nuc, rel(rec['path']), rec['result']['energy_MeV'], env['OMP_NUM_THREADS']))
    print_warnings(rec['result'])
    ns = sorted(set(a.n))
    for th in a.angles:
        out = os.path.join(dd, 'rho-n=%s-E=%.3fMeV-theta=%.2fdeg-%s.bin' % (''.join(str(x) for x in ns), a.energy, th, stem))
        cmd = ['./construct', '--energy', repr(float(a.energy)), '--angle', repr(float(th)), '--Z', str(p['Z']), '--N', str(p['N']), '--wfset', st,
               '--fresh']                               # not from the store of construct, which other runs fill
        for x in ns:
            cmd += ['--n', str(x)]
        step('rho, %g MeV, %g deg' % (a.energy, th), cmd + ['--out', out], os.path.join(ROOT, 'construct'),
             os.path.join(w, os.path.basename(out)[:-4] + '.log'), [out], env, a.force,
             dict(command=cmd, wave_function=rec['files']['wavefunction.wf']['sha256']))
        print('  -> %s' % rel(out))
        describe(out, density_info(rec, 'densities with n = %s active nucleons in the layout of construct/ (construct/write_densfiles.py '
                                   'writes them in the layout of the downloaded files)' % ', '.join(str(x) for x in ns),
                                   energy_MeV=float(a.energy), angle_deg=float(th)))


# ---------------------------------------------------------------------------------------------------- phi, density
# solver -> (Phi_3 with Phi_2 and Phi_1, densities from the stored Phi)
SOLVERS = {'faddeev': (faddeev_phi, faddeev_density), 'oscillator': (oscillator_phi, oscillator_density)}


def make_phi(s, a):
    """Phi of the nucleus with the solver of its line in NUCLEI."""
    if a.label and not (a.potential or s.get('NN_POTENTIAL_FINE' if oscillator(a.nucleus) else 'NN_POTENTIAL_FADDEEV')):
        sys.exit('--label names a potential given with --potential FILE (or NN_POTENTIAL_... in local.env): there is none.')
    return SOLVERS[NUCLEI[a.nucleus]['solver']][0](s, a)


def cmd_phi(s, a):
    """Command phi: for the oscillator nuclei N_max is proposed if it is not given."""
    if oscillator(a.nucleus) and a.Nmax is None:
        if not offer_phi(s, a, None):
            sys.exit(2)
    make_phi(s, a)


def cmd_density(s, a):
    """Command density: picks the stored Phi (4He, 6Li: of the set-up of the options, the default set-up of the nucleus
    if none names one; the largest N_max), or makes it after a question, and calls the density step of the solver."""
    nuc = a.nucleus
    if a.phi:
        rec = read_record(a.phi)
        if not rec or rec['parameters'].get('nucleus') != nuc:
            sys.exit('%s is not a stored Phi of %s.' % (a.phi, nuc))
    else:
        want, what, pot, notes = records(s, nuc), '', '', []
        if a.potential:
            digest = sha256(os.path.abspath(os.path.expanduser(a.potential)))
            want = [r for r in want if r['parameters'].get('nn_potential_sha256') == digest]
            pot = ' for the potential %s' % a.potential
        elif a.label:
            want, pot = [r for r in want if r['parameters'].get('nn_potential_label') == a.label], ' for the potential %s' % a.label
        else:
            # the potential that phi would take: the file named in local.env, or the table made by nn/
            user = os.path.expanduser(s.get('NN_POTENTIAL_FINE' if oscillator(nuc) else 'NN_POTENTIAL_FADDEEV', ''))
            digest = sha256(user) if os.path.isfile(user) else None
            use = [r for r in want if (r['parameters'].get('nn_potential_sha256') == digest if user
                                       else r['parameters'].get('Lambda_MeV') is not None)]
            other = sorted({str(r['parameters'].get('nn_potential_label')) for r in want if r not in use})
            if other:
                notes = ['Stored for other NN potentials (--potential FILE or --label NAME takes them): ' + ', '.join(other)]
            want = use
        if oscillator(nuc):
            # one set-up, the same as for phi; the stored Phi of the others are named if it has none
            notes += other_setups(s, nuc, [r for r in want if setup_of(r['parameters']) != a.setup])
            want = [r for r in want if setup_of(r['parameters']) == a.setup]
            if a.Nmax is not None:
                want, what = [r for r in want if r['parameters'].get('N_max') == a.Nmax], ' with N_max = %d' % a.Nmax
            what += ' in the %s set-up (%s)' % ('chosen' if a.setup_given else 'default', setup_text(a.setup))
        else:
            want, what = [r for r in want if r['parameters'].get('set') == a.set], ' of set %s' % a.set
        if want:
            rec = max(want, key=lambda r: (r['parameters'].get('N_max', 0), str(r['provenance'].get('created', ''))))
            if oscillator(nuc) and a.Nmax is None and len(want) > 1:
                print('Stored Phi with the largest N_max is used: N_max = %d (of %s).' %
                      (rec['parameters']['N_max'], ', '.join(str(r['parameters'].get('N_max')) for r in want)))
        else:
            if not offer_phi(s, a, what + pot, notes):
                sys.exit(2)
            rec = read_record(make_phi(s, a))
    SOLVERS[NUCLEI[nuc]['solver']][1](s, a, rec)


# ---------------------------------------------------------------------------------------------------- status
def status(s):
    """Command status: settings, programs, tables kept between runs, and the number of files in the target folders."""
    print('Settings (%s)' % ENV)
    for k, v in s.items():
        print('  %-20s %s' % (k, v))
    print('Programs')
    for folder, _, progs in BUILD:
        miss = [p for p in progs if not os.access(os.path.join(ROOT, folder, p), os.X_OK)]
        print('  %-11s %s' % (folder, 'built' if not miss else 'missing: ' + ', '.join(miss)))
    print('Inputs kept between runs')
    checks = [('NN potential, Faddeev mesh', 'nn/data/vnn_sms_n4lop_lam450.bin'),
              ('NN potential, fine mesh, SRG 1.88', 'hobasis/output/vnn_sms450_fine_4He_srg1.88.bin'),
              ('three-nucleon states', 'directphi/output/cfp')]
    for nuc in NUCLEI:                                    # three-nucleon SRG of the default set-up of each nucleus
        if oscillator(nuc):
            om, src, cuts = srg_setup(nuc)[2]
            full, srgdir, _ = srg_folders(os.path.join('directphi', 'output'), (om, src, cuts))
            if src:
                checks += [('%s: FC-SRG source set, %s MeV' % (nuc, src), os.path.join(full, 'srg3_T1_J1p.bin')),
                           ('%s: FC-SRG %s->%s' % (nuc, src, om), os.path.join(srgdir, 'srg3_T1_J1p.bin'))]
            else:
                checks.append(('%s: three-nucleon SRG, %s MeV' % (nuc, om), os.path.join(srgdir, 'srg3_T1_J1p.bin')))
    for text, p in checks:
        print('  %-36s %s' % (text, p if os.path.exists(os.path.join(ROOT, p)) else 'missing (made when needed): ' + p))
    print('Target folders (free memory %.0f GB)' % free_memory())
    for nuc in NUCLEI:
        pd, dd = target(s, 'PHI_DIR', nuc), target(s, 'DENSITY_DIR', nuc)
        nphi = len(glob.glob(os.path.join(pd, 'phi-*.h5')))
        nden = len([f for f in os.listdir(dd) if os.path.isfile(os.path.join(dd, f)) and not f.endswith('.json')]) if os.path.isdir(dd) else 0
        print('  %-4s %s: %d stored Phi;  %s: %d density files' % (nuc, rel(pd), nphi, rel(dd), nden))


# ---------------------------------------------------------------------------------------------------- main
def check_options(a):
    """Stops if an option of phi or density does not fit the nucleus or the other options: nothing that was asked for is
    left out silently."""
    osc, bad = oscillator(a.nucleus), []

    def given(*names):
        """The options among names (as attributes of a) that were given."""
        return ['--' + x.replace('_', '-') for x in names if getattr(a, x, None) is not None and getattr(a, x) is not False]
    other = given('set', 'n') if osc else given('Nmax', 'omega', 'srg_omega', 'srg_direct', 'srg_cuts', 'rho3', 'all_natural')
    if other:
        bad.append('%s: not an option of %s' % (', '.join(other), a.nucleus))
    if a.srg_direct and a.srg_omega is not None:
        bad.append('--srg-direct and --srg-omega exclude each other: --srg-direct evolves the three-nucleon SRG at the working '
                   'hbar omega itself, --srg-omega W evolves it at W MeV and converts it (FC-SRG, docs/fc-srg/fc-srg.pdf)')
    for name, least in (('omega', 'positive'), ('srg_omega', 'positive'), ('threads', 'positive'), ('energy', 'zero or more'),
                        ('Nmax', 'zero or more')):
        v = getattr(a, name, None)
        if v is not None and not (v > 0 or v == 0 and least != 'positive'):
            bad.append('--%s must be %s' % (name.replace('_', '-'), least))
    if a.cmd == 'density':
        choice = given('Nmax', 'omega', 'srg_omega', 'srg_direct', 'srg_cuts', 'set', 'potential', 'label')
        if a.phi and choice:
            bad.append('--phi names the stored Phi, %s would choose another one' % ', '.join(choice))
        if osc and not a.angles and given('energy', 'all_natural'):
            bad.append('%s: only with --angles' % ', '.join(given('energy', 'all_natural')))
        if osc and any(abs(x - round(x)) > 1e-9 for x in [a.energy or 0.0] + (a.angles or [])):
            bad.append('the density files of %s are made at the integer energies (MeV) and angles (degrees) of the downloaded files'
                       % a.nucleus)
        if any(not 0 <= x <= 180 for x in a.angles or []):
            bad.append('--angles: between 0 and 180 degrees')
    if bad:
        sys.exit('\n'.join('generateDens.py %s: %s.' % (a.cmd, x) for x in bad))


def main():
    """Command line: setup, status, build, phi, density, list, show."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd')
    p = sub.add_parser('setup', help='set-up of this computer')
    p.add_argument('--yes', action='store_true', help='take every proposed value')
    sub.add_parser('status', help='settings and state')
    p = sub.add_parser('build', help='compile the programs')
    p.add_argument('--clean', action='store_true', help='make clean first')
    p.add_argument('folders', nargs='*')
    p = sub.add_parser('list', help='stored Phi')
    p.add_argument('nucleus', nargs='?', choices=NUCLEI)
    p = sub.add_parser('show', help='parameters stored with a Phi or a density file')
    p.add_argument('file')
    osc = [k for k in NUCLEI if oscillator(k)]
    both = ', '.join(osc)
    setups = ';  '.join('%s: %s' % (k, setup_text(srg_setup(k)[2])) for k in osc)
    for name, text in (('phi', 'amplitudes Phi of a nucleus, stored once'), ('density', 'densities from the stored Phi')):
        p = sub.add_parser(name, help=text, description='%s.  Set-up of %s if no option names another (docs/fc-srg/fc-srg.pdf):  '
                           '%s.%s' % (text, both, setups, '  --omega, --srg-omega, --srg-direct and --srg-cuts choose the stored '
                                      'Phi of their set-up.' if name == 'density' else ''))
        p.add_argument('nucleus', choices=NUCLEI)
        p.add_argument('--Nmax', type=int, help='%s: size of the oscillator basis (default: proposed from the free '
                       'memory; density: the largest stored)' % both)
        p.add_argument('--omega', type=float, metavar='W', help='%s: oscillator energy hbar omega of the basis in MeV '
                       '(default: %s; %g with --srg-direct)'
                       % (both, ', '.join('%s %g' % (k, NUCLEI[k]['omega']) for k in osc), SRG_OMEGA))
        p.add_argument('--srg-omega', type=float, metavar='W', help='%s: frequency-converted SRG (FC-SRG, '
                       'docs/fc-srg/fc-srg.pdf): the three-nucleon SRG is evolved once at W MeV for its whole space and '
                       'converted to --omega (default: %s)'
                       % (both, '; '.join('%s %s' % (k, 'none (the SRG is evolved at --omega)' if NUCLEI[k]['srg_omega'] is None
                                                     else '%g' % NUCLEI[k]['srg_omega']) for k in osc)))
        p.add_argument('--srg-direct', action='store_true', help='%s: no FC-SRG: the three-nucleon SRG is evolved at --omega '
                       'itself, and --omega is %g if it is not given (6Li: the set-up before FC-SRG, docs/fc-srg/fc-srg.pdf)'
                       % (both, SRG_OMEGA))
        p.add_argument('--srg-cuts', choices=sorted(SRG_CUTS), help='%s: N cuts of the space of the three-nucleon SRG '
                       '(directphi/run_srg_om.sh; default: large with FC-SRG, stock with an SRG evolved at --omega)' % both)
        p.add_argument('--set', choices=('fit', 'pub'), help='3He, 3H: constant c_E of the three-nucleon force (default: fit)')
        p.add_argument('--potential', metavar='FILE', help='NN potential file to use (see the text above)')
        p.add_argument('--label', metavar='NAME', help='name of that potential in the file names')
        p.add_argument('--threads', type=int, help='threads of this run (default: THREADS of the settings)')
        p.add_argument('--yes', action='store_true', help='no questions: start what would be proposed')
        p.add_argument('--force', action='store_true', help='repeat steps although their output exists')
        if name == 'density':
            p.add_argument('--phi', metavar='FILE', help='stored Phi to use (default: the one of the set-up with the largest '
                           'N_max)')
            p.add_argument('--energy', type=float, help='photon energy in MeV (6Li: default 60)')
            p.add_argument('--angles', type=float, nargs='+', metavar='THETA', help='scattering angles in degrees')
            p.add_argument('--rho3', action='store_true', help='4He, 6Li: moments of rho_3(q) (large: 6Li 29 GB at N_max 10)')
            p.add_argument('--all-natural', action='store_true', help='4He, 6Li: keep all natural states of rho_3 and all '
                           'multipoles in the density files (default: weight > 1e-8, multipoles <= 8)')
            p.add_argument('--n', type=int, nargs='+', choices=(1, 2), help='3He, 3H: active nucleons (default: 1)')
    a = ap.parse_args()
    if a.cmd in ('phi', 'density'):
        check_options(a)
        a.set, a.n = a.set or 'fit', getattr(a, 'n', None) or [1]

    s = read_env()
    if a.cmd == 'setup':
        setup(a.yes)
        return
    if not have_setup(s):
        print('No settings for this computer yet.\n')
        s = setup()
        print()
    if a.cmd is None:
        print(__doc__)
        status(s)
    elif a.cmd == 'status':
        status(s)
    elif a.cmd == 'build':
        build(s, a.folders, a.clean)
    else:
        use_python(s)
        if a.cmd == 'list':
            list_records(s, [a.nucleus] if a.nucleus else NUCLEI)
        elif a.cmd == 'show':
            show(a.file)
        else:
            if a.threads:
                s['THREADS'] = str(a.threads)
            if oscillator(a.nucleus):
                # the set-up of the run: the options, completed by the defaults of the nucleus
                a.setup_given = a.omega is not None or a.srg_omega is not None or bool(a.srg_cuts) or a.srg_direct
                a.omega, a.srg_omega, a.setup = srg_setup(a.nucleus, a.omega, a.srg_omega, a.srg_cuts, a.srg_direct)
            (cmd_phi if a.cmd == 'phi' else cmd_density)(s, a)


if __name__ == '__main__':
    main()
