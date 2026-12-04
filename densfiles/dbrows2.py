# Compact view of the index rows of the 132 MeV 3He files; verify sha256 and size of every file on disk against the index.
import glob, re, os, hashlib
import pandas as pd, numpy as np
sel = pd.read_pickle('db/rows_132MeV_3He.pkl')
def clean(v):
    if isinstance(v, (bytes, np.bytes_)): v = v.decode()
    if isinstance(v, (float, np.floating)): return None if np.isnan(v) else float(f'{v:.8g}')
    if isinstance(v, (np.integer,)): return int(v)
    return v
drop = {'uniquefilename', 'wfjubedirname', 'jubedir', 'wfjubedir', 'localonly', 'localavail', 'moditime'}
rows = [{k: clean(v) for k, v in r.items() if k not in drop and clean(v) is not None} for _, r in sel.iterrows()]
keys = sorted({k for r in rows for k in r})
const = {k: rows[0].get(k) for k in keys if len({str(r.get(k)) for r in rows}) == 1}
print('EQUAL FOR ALL 18 ROWS:'); print('  ' + ', '.join(f'{k}={v}' for k, v in const.items()))
print('\nVARYING:')
for r in sorted(rows, key=lambda r: (r['kind'], r['theta'], r['LambdaNN'], r['addtime'])):
    print('  ' + ', '.join(f'{k}={(v[:8] if k in ("hashname","wfhash","sha256sum","wfsha256sum") else v)}' for k, v in r.items() if k not in const))
print('\nCHECKSUMS:')
idx = {r['hashname']: r for r in rows}
def sha(f):
    h = hashlib.sha256()
    with open(f, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 24), b''): h.update(blk)
    return h.hexdigest()
base = (os.environ.get('DENSITIES_ROOT') or os.path.normpath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '../..'))) + '/densities-3He/'
for f in sorted(glob.glob(base + '*/132MeV/**/*.h5', recursive=True)):
    hname = re.search(r'denshash=([0-9a-f]+)', f).group(1); r = idx[hname]
    ang = int(re.search(r'MeV-(\d+)deg', f).group(1)); lam = int(re.search(r'lambda(\d+)-', f).group(1))
    s = sha(f); ok = (s == r.get('sha256sum')); sz = os.path.getsize(f)
    flags = []
    if not ok: flags.append('SHA256 MISMATCH' if r.get('sha256sum') else 'no checksum in index')
    if r.get('filesize') and int(r['filesize']) != sz: flags.append(f'size {sz} vs index {int(r["filesize"])}')
    if abs(r['theta'] - ang) > 1: flags.append(f'NAME SAYS {ang} deg, INDEX SAYS theta={r["theta"]:.2f}')
    if int(r['LambdaNN']) != lam: flags.append(f'NAME SAYS lambda {lam}, INDEX {r["LambdaNN"]}')
    print(f'  {os.path.relpath(f, base)[:44]:44s} {hname[:8]} kind={r["kind"]} theta={r["theta"]:.2f} L={int(r["LambdaNN"])}  sha256 {"ok" if ok else "--"}  {"; ".join(flags)}')
