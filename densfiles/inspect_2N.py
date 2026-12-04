# Inspect the downloaded 3He two-nucleon density files at 132 MeV (read-only): kinematics, channels, spins, checksum.
import glob, os, hashlib, re, collections
import numpy as np, hdf5plugin, h5py
base = (os.environ.get('DENSITIES_ROOT') or os.path.normpath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '../..'))) + '/densities-3He/2Ndensities/132MeV'
files = sorted(glob.glob(base + '/*.h5') + glob.glob(base + '/*/*.h5') + glob.glob(base + '/*/*/*.h5'))
def sha(f):
    h = hashlib.sha256()
    with open(f, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 24), b''): h.update(blk)
    return h.hexdigest()
seen = {}
for f in files:
    rel = os.path.relpath(f, base)
    name = os.path.basename(f)
    hname = re.search(r'denshash=([0-9a-f]+)', name).group(1)
    lam = re.search(r'lambda(\d+)-', name).group(1); ang = re.search(r'MeV-(\d+)deg', name).group(1)
    with h5py.File(f, 'r') as h:
        g = [k for k in h.keys() if k.startswith('RHO')]
        grp = h[g[0]]
        om, th, q, thq = (float(np.array(grp[k])) for k in ('omval', 'thetaval', 'qval', 'thetaqval'))
        qn = np.array(h['qn2Nchan']); ri = np.array(h['rhoindx'])
        n = int(np.array(h['num2Nchan'])); shape = grp['RHO'].shape
        p = np.array(h['p12p']); mesh = b''.join(np.array(h['meshtype']).tolist()).decode()
        pp = [float(np.array(h[k])) for k in ('p12p1', 'p12p2', 'p12p3')]; nn = [int(np.array(h[k])) for k in ('p12n1', 'p12n2')]
    key = sha(f)
    print(f'{rel[:14]:14s} name: {ang}deg L{lam} hash {hname[:8]} | sha256 {key[:8]} {"= name" if key == hname else "DIFFERS from name"} | '
          f'file: omega={om*197.327:.2f} MeV theta={np.degrees(th):.2f} deg q={q:.5f} thq={thq:.4f} | nchan={n} RHO{shape} mesh {mesh} {nn} {pp}')
    if (hname not in seen):
        seen[hname] = rel
        l, s, j, t, mt, m, M = qn.T
        print('     columns (l12,s12,j12,t12,mt12,m12,2M):  j12 max', j.max(), ' l12 max', l.max(), ' 2M values', sorted(set(M)), ' mt12', sorted(set(mt)),
              ' t12', sorted(set(t)), ' nonzero rhoindx', int((ri > 0).sum()), ' max', ri.max())
        bad = [(a, b, c, d) for a, b, c, d in zip(l, s, j, t) if (a + b + d) % 2 == 0 or not abs(a - b) <= c <= a + b]
        print('     channels violating (-1)^(l+s+t) = -1 or the triangle rule:', len(bad), ';  |m12| > j12:', int((abs(m) > j).sum()),
              ';  |mt12| > t12:', int((abs(mt) > t).sum()))
        cnt = collections.Counter(zip(M.tolist(), mt.tolist()))
        print('     channels per (2M, mt12):', dict(sorted(cnt.items())))
        # which (2M', 2M) blocks are stored
        blocks = collections.Counter()
        ap, a = np.nonzero(ri > 0)
        for x, y in zip(ap, a): blocks[(int(M[x]), int(M[y]))] += 1
        print('     stored pairs per (2M of first index, 2M of second index):', dict(sorted(blocks.items())))
        dm = collections.Counter(int(mt[x] - mt[y]) for x, y in zip(ap, a)); print('     mt12 difference of stored pairs:', dict(dm))
