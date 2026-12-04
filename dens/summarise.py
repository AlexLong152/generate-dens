# Summary of results/onebody_<nuc>_<set>.txt (written by run_onebody.py) as Markdown.   python summarise.py
import os
here = os.path.dirname(os.path.abspath(__file__))
def rows(nuc, st):
    out = []
    for ln in open(f'{here}/results/onebody_{nuc}_{st}.txt').read().splitlines()[2:]:
        f = ln.split('|'); a = f[0].split()
        out.append(dict(om=float(a[0]), th=float(a[1]), q=float(a[2]), h=a[3], dp=float(f[1].split()[2]), dn=float(f[2].split()[2]),
                        k0=float(f[3].split()[0]), b0=float(f[3].split()[1].strip('()')), k1=float(f[4].split()[0]), b1=float(f[4].split()[1].strip('()'))))
    return out
med = lambda v: sorted(v)[len(v) // 2]
print('| nucleus | set | files | q (fm⁻¹) | f1bp ours − file | f1bn ours − file | K = 0: max (median) deviation | K = 1: max (median) deviation |')
print('|---|---|---|---|---|---|---|---|')
for nuc in ('3He', '3H'):
    for st in ('fit', 'pub'):
        r = rows(nuc, st)
        if not r: continue
        print(f'| {nuc} | {st} | {len(r)} | {min(x["q"] for x in r):.2f}–{max(x["q"] for x in r):.2f} | {min(x["dp"] for x in r):+.1e} … {max(x["dp"] for x in r):+.1e} | '
              f'{min(x["dn"] for x in r):+.1e} … {max(x["dn"] for x in r):+.1e} | {max(x["k0"] for x in r):.1e} ({med([x["k0"] for x in r]):.1e}) | '
              f'{max(x["k1"] for x in r):.1e} ({med([x["k1"] for x in r]):.1e}) |')
print()
print('| nucleus | ω (MeV) | θ (deg) | q (fm⁻¹) | file | fit: K = 0, K = 1 | pub: K = 0, K = 1 |')
print('|---|---|---|---|---|---|---|')
for nuc in ('3He', '3H'):
    a, b = rows(nuc, 'fit'), rows(nuc, 'pub')
    bb = {x['h']: x for x in b}
    for x in sorted(a, key=lambda x: (x['om'], x['th'])):
        if x['om'] > 140 and x['h'] not in (sorted(a, key=lambda y: y['q'])[-1]['h'],): continue
        y = bb.get(x['h'])
        print(f'| {nuc} | {x["om"]:.2f} | {x["th"]:.2f} | {x["q"]:.4f} | {x["h"]} | {x["k0"]:.1e}, {x["k1"]:.1e} | ' + (f'{y["k0"]:.1e}, {y["k1"]:.1e} |' if y else '— |'))
