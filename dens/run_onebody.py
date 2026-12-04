# One-nucleon densities for every downloaded reference file of one nucleus, from one wave-function file.
#
#   python run_onebody.py WFFILE NUCLEUS [--tag TAG] [--nth 12 --nph 24 --np3a 28 --np3b 8 --p3c 10]
#
# NUCLEUS = 3He or 3H.  For each reference file (bare files, Lambda = 450 MeV, in ../densfiles/download and in
# densities-<nucleus>/1Ndensities under DENSITIES_ROOT, default: next to the repository) the kinematics are read from the file, he3dens is run with
# write_rho2 = .false. and all pair channels of the wave function, and the result is compared entry by entry.
import sys, os, glob, re, subprocess, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare

ap = argparse.ArgumentParser()
ap.add_argument('wf'); ap.add_argument('nuc'); ap.add_argument('--tag', default='')
ap.add_argument('--nth', type=int, default=12); ap.add_argument('--nph', type=int, default=24)
ap.add_argument('--np3a', type=int, default=28); ap.add_argument('--np3b', type=int, default=8)
ap.add_argument('--p3b', type=float, default=4.0); ap.add_argument('--p3c', type=float, default=10.0)
ap.add_argument('--lam', default='450'); ap.add_argument('--threads', default='12')
ap.add_argument('--srg', action='store_true', help='also compare with the SRG-evolved files on disk')
ap.add_argument('--only', default='', help='comma-separated hash prefixes: only these reference files')
ap.add_argument('--lsummax', type=int, default=99); ap.add_argument('--l3max', type=int, default=99); ap.add_argument('--l12max', type=int, default=99)
ap.add_argument('--twoTmax', type=int, default=99)
a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__))
tag = a.tag or os.path.splitext(os.path.basename(a.wf))[0]

files = sorted(glob.glob(f'{here}/../densfiles/download/onebody-{a.nuc}.*lambda{a.lam}.*.h5'))
droot = os.environ.get('DENSITIES_ROOT') or os.path.normpath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '../..'))
disk = sorted(glob.glob(f'{droot}/densities-{a.nuc}/1Ndensities/**/onebody-{a.nuc}.*lambda{a.lam}-*.h5', recursive=True))
have = {re.search(r'denshash=([0-9a-f]+)', f).group(1) for f in files}
for f in disk:
    h = re.search(r'denshash=([0-9a-f]+)', f).group(1)
    srg = 'lambdaSRG0.000' not in f
    if h in have or (srg and not a.srg): continue
    have.add(h); files.append(f)

if a.only: files = [f for f in files if any(('denshash=' + h) in f for h in a.only.split(','))]
os.makedirs(f'{here}/output', exist_ok=True)
rows = []
for f in files:
    ix, rho, kin = compare.read1N(f)
    h = re.search(r'denshash=([0-9a-f]{8})', f).group(1)
    srg = re.search(r'lambdaSRG([0-9.]+)', f)
    srg = srg.group(1) if srg and float(srg.group(1)) > 0 else ''
    out = f'{here}/output/onebody_{a.nuc}_{tag}_{h}.bin'
    nml = f'{here}/output/onebody_{a.nuc}_{tag}_{h}.nml'
    open(nml, 'w').write(f"&dens\n wffile = '{os.path.abspath(a.wf)}', outfile = '{out}',\n omega_fm = {float(kin[0])!r}, theta_rad = {float(kin[1])!r},\n"
                         f" jdens = 99, np3a = {a.np3a}, np3b = {a.np3b}, p3a = 1.0, p3b = {a.p3b}, p3c = {a.p3c}, nth = {a.nth}, nph = {a.nph},"
                         f" write_rho2 = .false., rho2_diag = .false., lsummax = {a.lsummax}, l3max = {a.l3max}, l12max = {a.l12max}, twoTmax = {a.twoTmax}\n/\n")
    env = dict(os.environ, OMP_NUM_THREADS=a.threads)
    if os.path.exists(out): os.remove(out)
    r = subprocess.run([f'{here}/he3dens', nml], capture_output=True, text=True, env=env, cwd=here)
    open(out.replace('.bin', '.log'), 'w').write(r.stdout + r.stderr)
    if r.returncode != 0 or not os.path.exists(out):
        print('he3dens failed for', f, r.stderr[-300:]); continue
    d = compare.read_dens(out)
    c = compare.compare_1N(d, f, verbose=False)
    rows.append((kin[0] * 197.327, np.degrees(kin[1]), kin[2], h, srg, c))

print(f'{a.nuc}, wave function {a.wf}')
print(' omega    theta     q      file      SRG  | f1bp file     ours      diff   | f1bn file     ours      diff   | K=0 max dev (max entry) | K=1 max dev (max entry)')
for om, th, q, h, srg, c in sorted(rows, key=lambda r: (r[4], r[0], r[1])):
    print(f'{om:7.2f} {th:7.2f} {q:7.4f}  {h}  {srg:5s}| {c["f1bp"][0]:.6f} {c["f1bp"][1]:.6f} {c["f1bp"][1] - c["f1bp"][0]:9.2e} | '
          f'{c["f1bn"][0]:.6f} {c["f1bn"][1]:.6f} {c["f1bn"][1] - c["f1bn"][0]:9.2e} | {c["dev0"]:.2e} ({c["big0"]:.4f})     | {c["dev1"]:.2e} ({c["big1"]:.4f})')
