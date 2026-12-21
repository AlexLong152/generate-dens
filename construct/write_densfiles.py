"""Write densities computed by ./construct (option --out FILE) in the formats of the downloaded
density files, so that the scattering codes can read them:

  python write_densfiles.py OURS.bin DOWNLOADED_1N DOWNLOADED_2N OUTDIR [exact]   (DOWNLOADED_2N = - : one-nucleon file only)

The downloaded files serve as templates: index tables, kinematics, momentum mesh and names are copied, the density
values are replaced.  A template must belong to our density: the nucleus in its name against 2 M_T of ours, omega to 1e-3
relative and theta to 1e-3 rad; otherwise the program stops before it writes anything.

The name of a new file is that of its template with `denshash` replaced by the sha256 of the new file; the hash is in
the name only, not in the file.  The file is written under a temporary name in OUTDIR and renamed when it is complete.
Templates and other existing files are not written to.

One-nucleon file: ASCII, same layout and formats (10 digits).  Two-nucleon file: HDF5 with the same groups and
datasets; RHO is stored as in the downloaded file, float32 with its ZFP filter and settings (fixed accuracy 1e-8);
with `exact`, or if the template has no ZFP filter, as float64 with lossless gzip (about 5 times larger).
Orientation of RHO as established for the downloaded files: RHO[rhoindx[alpha, alpha'] - 1][p, p'] (h5py), primed =
outgoing.  Blocks of the file for which we have no entry are written as zero.
"""
import sys
import os
import re
# only the filters that hdf5plugin registers (a ZFP plugin of a system HDF5 can belong to another HDF5 library and
# fail on writing); set before hdf5plugin, which imports h5py
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ['HDF5_PLUGIN_PATH'] = os.path.join(HERE, 'no-hdf5-plugins')
import numpy as np
import hdf5plugin  # noqa: F401  (registers the ZFP filter when it is imported)
import h5py
ZFP = 32013
sys.path[:0] = [os.path.join(HERE, '..', 'dens'), os.path.join(HERE, '..')]
import compare
from file_generated import sha256

NUCLEUS = {1: '3He', -1: '3H'}           # 2 M_T -> nucleus with A = 3
TOL_OMEGA, TOL_THETA = 1e-3, 1e-3        # relative; rad

idx = compare.idx                        # array index of a projection: 0 for +1/2, 1 for -1/2


def check_template(d, template, omega, theta):
    """Stops if the template belongs to another nucleus, photon momentum omega (fm^-1) or angle theta (rad) than our
    density d."""
    name = os.path.basename(template)
    ours = NUCLEUS.get(d['twoMT'], f'2 M_T = {d["twoMT"]}')
    m = re.match(r'(?:onebody|twobody)-(\w+)\.', name)
    if not m:
        sys.exit(f'{name}: the name of a template begins with onebody-NUCLEUS. or twobody-NUCLEUS.')
    if m.group(1) != ours:
        sys.exit(f'{name}: template for {m.group(1)}, our density is that of {ours}')
    if abs(d['om'] - omega) > TOL_OMEGA * abs(omega):
        sys.exit(f'{name}: template for omega = {omega:.7f} fm^-1, our density has {d["om"]:.7f} fm^-1')
    if abs(d['th'] - theta) > TOL_THETA:
        sys.exit(f'{name}: template for theta = {theta:.6f} rad, our density has {d["th"]:.6f} rad')


def finish(part, out, template):
    """Gives the complete file part the name of the template with the sha256 of part as denshash (added if the name of the
    template has none), in the folder out; -> path.  A file of this name that exists is kept if it is the same file."""
    sha = sha256(part)
    name, n = re.subn(r'denshash=[0-9A-Za-z]+', 'denshash=' + sha, os.path.basename(template))
    if n == 0:
        stem, ext = os.path.splitext(name)
        name = f'{stem}.denshash={sha}{ext}'
    dest = os.path.join(out, name)
    if os.path.exists(dest):
        if sha256(dest) != sha:
            sys.exit(f'refused: {dest} exists with other contents')
        os.remove(part)
    else:
        os.rename(part, dest)
    return dest


def write_1n(d, f1, part):
    """One-nucleon file part from our density d and the template f1; prints the difference to the template."""
    ix, rho, kin = compare.read1N(f1)
    val = np.array([(d['r1'][idx(msp), idx(ms), idx(mt), idx(Mp), idx(M)] if K == 0 else d['r1k'][kap + 1, idx(msp), idx(ms), idx(mt), idx(Mp), idx(M)])
                    if mt == mtp else 0.0 for (ms, mt, M, msp, mtp, Mp, kap, K) in ix])
    print(f'   largest imaginary part of ours: {np.abs(val.imag).max():.2e} (the file holds real numbers; it is dropped)')
    assert np.abs(val.imag).max() < 1e-6
    with open(f1) as f:
        lines = f.read().splitlines()
    i = next(k for k, x in enumerate(lines) if 'book1ndata' in x.lower())
    j = next(k for k in range(i, len(lines)) if lines[k].strip().endswith('/'))
    v1 = list(val.real)                      # the reader uses the formats (4E20.10) and (6E20.10)
    body = [''.join(f'{v:20.10E}' for v in kin)] + [''.join(f'{v:20.10E}' for v in v1[k:k + 6]) for k in range(0, len(v1), 6)]
    with open(part, 'x') as f:
        f.write('\n'.join(lines[:j + 1] + body) + '\n')
    ix2, rho2, kin2 = compare.read1N(part)
    assert np.array_equal(ix, ix2) and np.allclose(kin, kin2, rtol=1e-9, atol=0) and np.allclose(rho2, val.real, rtol=1e-9, atol=1e-12)
    print(f'   {len(val)} entries; max |ours - downloaded| = {np.abs(val.real - rho).max():.3e}, '
          f'largest |downloaded| = {np.abs(rho).max():.6f}')


def rho_group(hf):
    """The group RHO... of a two-nucleon file, which holds the density and its kinematics."""
    return hf[[k for k in hf.keys() if k.startswith('RHO')][0]]


def write_2n(d, f2, part, exact):
    """Two-nucleon file part from our density d and the template f2; prints the difference to the template.  exact: RHO as
    float64 with lossless compression."""
    npp, na2 = d['np'], d['na2']
    c = d['a2'][0] - 1
    m12 = d['a2'][1]
    mt12 = d['a2'][2]
    l12, s12, j12, t12 = d['c2']
    with h5py.File(f2, 'r') as hf, h5py.File(part, 'x') as ho:
        old = rho_group(hf)
        gname = old.name.strip('/')
        for k in hf.keys():
            if k != gname:
                hf.copy(k, ho)
        g = ho.create_group(gname)
        for k in old.keys():
            if k != 'RHO':
                old.copy(k, g)
        frho = old['RHO'][()]
        qn = hf['qn2Nchan'][()]
        ri = hf['rhoindx'][()]
        p = hf['p12p'][()]
        if npp != len(p) or np.abs(p - d['pg']).max() > 1e-12:
            sys.exit(f'{os.path.basename(f2)}: the p12 mesh of the template is not that of our density')
        key = {tuple(int(v) for v in x): a for a, x in enumerate(qn)}

        def fch(ia, twoM):
            """Channel index in the file of our pair state ia (l, s, j, t, m_t, m) and the projection twoM / 2 of the nucleus."""
            return key[(int(l12[c[ia]]), int(s12[c[ia]]), int(j12[c[ia]]), int(t12[c[ia]]), int(mt12[ia]) // 2, int(m12[ia]) // 2, twoM)]

        new = np.zeros(frho.shape, np.float64)
        done = np.zeros(frho.shape[0], bool)
        for iMp, tMp in enumerate((1, -1)):
            for iM, tM in enumerate((1, -1)):
                for iap in range(na2):
                    for ia in range(na2):
                        if mt12[iap] != mt12[ia]:
                            continue
                        k = ri[fch(ia, tM), fch(iap, tMp)]
                        blk = d['r2'][iap * npp:(iap + 1) * npp, ia * npp:(ia + 1) * npp, iMp, iM]
                        if k == 0:
                            assert np.abs(blk).max() < 1e-12, 'entry of ours without a block in the file'
                            continue
                        assert not done[k - 1]
                        new[k - 1] = blk.T
                        done[k - 1] = True
        G = max(np.abs(frho).max(), np.abs(new).max())
        print(f'   blocks {frho.shape[0]}, filled from ours {int(done.sum())}; in the remaining {int((~done).sum())} blocks the '
              f'downloaded values are at most {np.abs(frho[~done]).max(initial=0.0):.3e};  '
              f'max |ours - downloaded| / G = {np.abs(new - frho).max() / G:.3e} (G = {G:.4f})')
        pl = old['RHO'].id.get_create_plist()
        zfp = [pl.get_filter(i)[2] for i in range(pl.get_nfilters()) if pl.get_filter(i)[0] == ZFP]
        if zfp and not exact:
            g.create_dataset('RHO', data=new.astype(np.float32), chunks=old['RHO'].chunks, compression=ZFP,
                             compression_opts=tuple(zfp[0]))
        else:
            g.create_dataset('RHO', data=new, chunks=(min(256, new.shape[0]), npp, npp), compression='gzip', compression_opts=1,
                             shuffle=True)
        print(f"   RHO {'float32, ZFP as the download' if zfp and not exact else 'float64, gzip'}; "
              f"max |stored - ours| = {np.abs(g['RHO'][()] - new).max():.2e}")
    print(f'   size {os.path.getsize(part) / 1e6:.0f} MB (downloaded {os.path.getsize(f2) / 1e6:.0f} MB)')


def main():
    """Command line: see the text at the top.  Both templates are checked before the first file is written."""
    if len(sys.argv) not in (5, 6) or sys.argv[5:] not in ([], ['exact']):
        sys.exit(__doc__)
    ours, f1, f2, out = sys.argv[1:5]
    d = compare.read_dens(ours)
    kin = compare.read1N(f1)[2]              # omega, theta, |q| and a fourth number
    check_template(d, f1, kin[0], kin[1])
    jobs = [('one-nucleon file', f1, write_1n, ())]
    if f2 != '-':
        if d['r2'] is None:
            sys.exit(f'{ours} has no two-nucleon density (construct --n 1 --n 2)')
        with h5py.File(f2, 'r') as hf:
            g = rho_group(hf)
            check_template(d, f2, float(g['omval'][()]), float(g['thetaval'][()]))
        jobs.append(('two-nucleon file', f2, write_2n, (sys.argv[5:] == ['exact'],)))
    os.makedirs(out, exist_ok=True)
    part = os.path.join(out, f'.write_densfiles-{os.getpid()}.part')       # short: the names have more than 200 characters
    try:
        for what, template, writer, options in jobs:
            print(what + ':')
            writer(d, template, part, *options)
            print(f'   -> {finish(part, out, template)}')
    finally:
        if os.path.exists(part):
            os.remove(part)


if __name__ == '__main__':
    main()
