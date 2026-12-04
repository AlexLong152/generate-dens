# Which channels of the wave function did the reference densities use?  For a list of restrictions
# (lsummax, l3max, l12max, twoTmax) the one-nucleon density is computed and compared with reference files.
#   python scan_truncation.py WFFILE NUCLEUS HASH[,HASH...]  [--nth 12 --nph 24]
import sys, os, glob, subprocess, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare
ap = argparse.ArgumentParser()
ap.add_argument('wf'); ap.add_argument('nuc'); ap.add_argument('hashes')
ap.add_argument('--nth', type=int, default=12); ap.add_argument('--nph', type=int, default=24)
ap.add_argument('--np3a', type=int, default=28); ap.add_argument('--np3b', type=int, default=8)
ap.add_argument('--p3b', type=float, default=4.0); ap.add_argument('--p3c', type=float, default=10.0)
ap.add_argument('--cfg', default='99,99,99,99;8,99,99,99;10,99,99,99;99,99,99,1;99,5,99,99;99,99,5,99;99,4,99,99')
a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(f'{here}/output/scan', exist_ok=True)
droot = os.environ.get('DENSITIES_ROOT') or os.path.normpath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '../..'))
print(f'{a.nuc}, wave function {a.wf};  angles {a.nth} x {a.nph}, p3 mesh {a.np3a}+{a.np3b} to {a.p3c}')
print(' file     lsum l3 l12 2T | f1bp ours-file  f1bn ours-file | K=0 max dev  K=1 max dev | the four independent K=0 entries at q=0 (ours-file)')
for h in a.hashes.split(','):
    f = (glob.glob(f'{here}/../densfiles/download/onebody-{a.nuc}.*denshash={h}*') +
         glob.glob(f'{droot}/densities-{a.nuc}/1Ndensities/**/*denshash={h}*', recursive=True))[0]
    ix, rho, kin = compare.read1N(f)
    for cfg in a.cfg.split(';'):
        ls, l3, l12, tT = [int(x) for x in cfg.split(',')]
        out = f'{here}/output/scan/{a.nuc}_{h}_{ls}_{l3}_{l12}_{tT}.bin'
        nml = out.replace('.bin', '.nml')
        open(nml, 'w').write(f"&dens\n wffile = '{os.path.abspath(a.wf)}', outfile = '{out}',\n omega_fm = {float(kin[0])!r}, theta_rad = {float(kin[1])!r},\n"
                             f" jdens = 99, np3a = {a.np3a}, np3b = {a.np3b}, p3a = 1.0, p3b = {a.p3b}, p3c = {a.p3c}, nth = {a.nth}, nph = {a.nph},"
                             f" write_rho2 = .false., rho2_diag = .false., lsummax = {ls}, l3max = {l3}, l12max = {l12}, twoTmax = {tT}\n/\n")
        r = subprocess.run([f'{here}/he3dens', nml], capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS='12'), cwd=here)
        open(out.replace('.bin', '.log'), 'w').write(r.stdout + r.stderr)
        d = compare.read_dens(out)
        c = compare.compare_1N(d, f, verbose=False)
        extra = ''
        if kin[2] < 1e-9:
            idx = lambda two: (1 - two) // 2
            vals = []
            for (mt, M, ms) in ((1, 1, 1), (1, 1, -1), (-1, 1, 1), (-1, 1, -1)):
                fv = [v for (ms_, mt_, M_, msp, mtp, Mp, kap, K), v in zip(ix, rho) if K == 0 and (ms_, mt_, M_, msp, mtp, Mp) == (ms, mt, M, ms, mt, M)][0]
                ov = d['r1'][idx(ms), idx(ms), idx(mt), idx(M), idx(M)].real
                vals.append(f'{ov - fv:+.2e}')
            extra = ' p(M+,ms+) p(M+,ms-) n(M+,ms+) n(M+,ms-): ' + ' '.join(vals)
        print(f' {h}  {ls:3d} {l3:2d} {l12:3d} {tT:2d} |   {c["f1bp"][1] - c["f1bp"][0]:+.2e}      {c["f1bn"][1] - c["f1bn"][0]:+.2e}   |  {c["dev0"]:.2e}     {c["dev1"]:.2e}  |{extra}', flush=True)
