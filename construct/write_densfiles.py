"""Write densities computed by ./construct (option --out FILE) in the formats of the downloaded
density files, so that the scattering codes can read them:

  python write_densfiles.py OURS.bin DOWNLOADED_1N DOWNLOADED_2N OUTDIR [exact]   (DOWNLOADED_2N = - : one-nucleon file only)

The downloaded files serve as templates: index tables, kinematics, momentum mesh and names are copied, the density
values are replaced.  One-nucleon file: ASCII, same layout and formats (10 digits).  Two-nucleon file: HDF5 with the same groups and
datasets; RHO is stored as in the downloaded file, float32 with its ZFP filter and settings (fixed accuracy 1e-8);
with `exact`, or if the template has no ZFP filter, as float64 with lossless gzip (about 5 times larger).
Orientation of RHO as established for the downloaded files: RHO[rhoindx[alpha, alpha'] - 1][p, p'] (h5py), primed =
outgoing.  Blocks of the file for which we have no entry are written as zero.
"""
import sys
import os
# only the filters that hdf5plugin registers (a ZFP plugin of a system HDF5 can belong to another HDF5 library and
# fail on writing); set before hdf5plugin, which imports h5py
os.environ['HDF5_PLUGIN_PATH'] = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'no-hdf5-plugins')
import numpy as np
import hdf5plugin  # noqa: F401  (registers the ZFP filter when it is imported)
import h5py
ZFP = 32013
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dens'))
import compare

idx = compare.idx                       # array index of a projection: 0 for +1/2, 1 for -1/2

ours, f1, f2, out = sys.argv[1:5]
exact = len(sys.argv) > 5 and sys.argv[5] == 'exact'
d = compare.read_dens(ours)
os.makedirs(out, exist_ok=True)

# ---- one-nucleon file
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
o1 = os.path.join(out, os.path.basename(f1))
with open(o1, 'w') as f:
    f.write('\n'.join(lines[:j + 1] + body) + '\n')
ix2, rho2, kin2 = compare.read1N(o1)
assert np.array_equal(ix, ix2) and np.allclose(kin, kin2, rtol=1e-9, atol=0) and np.allclose(rho2, val.real, rtol=1e-9, atol=1e-12)
print(f'one-nucleon file: {o1}\n   {len(val)} entries; max |ours - downloaded| = {np.abs(val.real - rho).max():.3e}, '
      f'largest |downloaded| = {np.abs(rho).max():.6f}')

if f2 == '-':
    sys.exit()

# ---- two-nucleon file
npp, na2 = d['np'], d['na2']
c = d['a2'][0] - 1
m12 = d['a2'][1]
mt12 = d['a2'][2]
l12, s12, j12, t12 = d['c2']
o2 = os.path.join(out, os.path.basename(f2))
with h5py.File(f2, 'r') as hf, h5py.File(o2, 'w') as ho:
    gname = [k for k in hf.keys() if k.startswith('RHO')][0]
    for k in hf.keys():
        if k != gname:
            hf.copy(k, ho)
    g = ho.create_group(gname)
    for k in hf[gname].keys():
        if k != 'RHO':
            hf[gname].copy(k, g)
    frho = hf[gname]['RHO'][()]
    qn = hf['qn2Nchan'][()]
    ri = hf['rhoindx'][()]
    p = hf['p12p'][()]
    assert npp == len(p) and np.abs(p - d['pg']).max() < 1e-12, 'p12 meshes differ'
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
    print(f'two-nucleon file: {o2}\n   blocks {frho.shape[0]}, filled from ours {int(done.sum())}; '
          f'in the remaining {int((~done).sum())} blocks the downloaded values are at most {np.abs(frho[~done]).max():.3e};  max |ours - downloaded| / G = {np.abs(new - frho).max() / G:.3e} (G = {G:.4f})')
    pl = hf[gname]['RHO'].id.get_create_plist()
    zfp = [pl.get_filter(i)[2] for i in range(pl.get_nfilters()) if pl.get_filter(i)[0] == ZFP]
    if zfp and not exact:
        g.create_dataset('RHO', data=new.astype(np.float32), chunks=hf[gname]['RHO'].chunks, compression=ZFP,
                         compression_opts=tuple(zfp[0]))
    else:
        g.create_dataset('RHO', data=new, chunks=(256, npp, npp), compression='gzip', compression_opts=1, shuffle=True)
    print(f"   RHO {'float32, ZFP as the download' if zfp and not exact else 'float64, gzip'}; "
          f"max |stored - ours| = {np.abs(g['RHO'][()] - new).max():.2e}")
print(f'   size {os.path.getsize(o2) / 1e6:.0f} MB (downloaded {os.path.getsize(f2) / 1e6:.0f} MB)')
