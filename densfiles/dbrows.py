# Rows of the (local copy of the) density database for the downloaded 3He files at 132 MeV.
import os, glob, re, shutil
import pandas as pd
pd.set_option("display.max_rows", 1000); pd.set_option("display.max_columns", None); pd.set_option("display.width", 250)
# DENSITIES_ROOT: folder that holds densities-<nucleus>/ (default: next to the repository); MANTLE: checkout of DensityScattering
droot = os.environ.get('DENSITIES_ROOT') or os.path.normpath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '../..'))
src = (os.environ.get('MANTLE') or droot + '/DensityScattering') + '/example/densities_table.h5'
os.makedirs('db', exist_ok=True); shutil.copy(src, 'db/densities_table_localcopy.h5')
import h5py
with h5py.File('db/densities_table_localcopy.h5', 'r') as h: keys = list(h.keys())
print('keys', keys)
df = pd.read_hdf('db/densities_table_localcopy.h5', keys[0])
print('columns:', list(df.columns)); print('rows:', len(df))
hs = {}
for f in glob.glob(droot + '/densities-3He/*/132MeV/**/*.h5', recursive=True):
    hs.setdefault(re.search(r'denshash=([0-9a-f]+)', f).group(1), []).append(os.path.relpath(f, droot + '/densities-3He'))
sel = df[df['hashname'].isin(hs)]
print('distinct hashes on disk:', len(hs), ' found in table:', len(sel), ' not found:', [h[:8] for h in hs if h not in set(sel['hashname'])])
sel.to_pickle('db/rows_132MeV_3He.pkl')
const = [c for c in sel.columns if sel[c].astype(str).nunique() == 1]
print('\ncolumns equal for all rows:'); print({c: sel[c].iloc[0] for c in const if not pd.isna(sel[c].iloc[0])})
var = [c for c in sel.columns if c not in const]
print('\nvarying columns:'); 
s2 = sel[var].copy(); s2['hashname'] = s2['hashname'].str[:8]
print(s2.sort_values(['kind', 'theta', 'LambdaNN']).to_string())
