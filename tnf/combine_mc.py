#!/usr/bin/env python3
"""Combine independent Monte Carlo samples of test_mc (logs given as arguments): weighted means of
3 <V_k^(3)>, <V_123,k> and of the difference <V_123,k> - 3 <V_k^(3)>, compared with the partial-wave values;
chi^2 of the sample means with respect to the weighted mean.

usage: combine_mc.py logs/test_mc.log logs/test_mc_seed2026.log logs/test_mc_seed777.log
"""
import re
import sys
import math

terms = ['c1', 'c3', 'c4', 'cD', 'cE', 'sum']
num = r'([-+]?\d+\.\d+(?:[eE][-+]?\d+)?)'
rows = {t: [] for t in terms}
for name in sys.argv[1:]:
    for line in open(name):
        f = line.split()
        if len(f) >= 9 and f[0] in terms and '+-' in f:
            v = [float(x) for x in re.findall(num, line)]
            # pw, mc3, err3, dev3, full, errfull, devfull [, diff, errdiff]
            rows[f[0]].append(v)

def wmean(vals, errs):
    w = [1.0 / e**2 for e in errs]
    m = sum(wi * vi for wi, vi in zip(w, vals)) / sum(w)
    return m, 1.0 / math.sqrt(sum(w))

print('samples:', ' '.join(sys.argv[1:]))
print('term   partial waves    3 <V_k^(3)> Monte Carlo      (MC-PW)/sigma  rel. error   '
      '<V_123,k> Monte Carlo        (MC-PW)/sigma  rel. error   <V_123,k> - 3 <V_k^(3)>')
for t in terms:
    r = rows[t]
    if not r:
        continue
    pw = r[0][0]
    if any(abs(x[0] - pw) > 1e-8 for x in r):
        print('partial-wave values of the logs differ for', t)
    m3, e3 = wmean([x[1] for x in r], [x[2] for x in r])
    mf, ef = wmean([x[4] for x in r], [x[5] for x in r])
    s = f'{t:4s} {pw:14.8f}   {m3:12.8f} +- {e3:10.8f} {(m3 - pw) / e3:10.2f}    {abs(e3 / m3):9.1e}   ' \
        f'{mf:12.8f} +- {ef:10.8f} {(mf - pw) / ef:10.2f}    {abs(ef / mf):9.1e}'
    if len(r[0]) >= 9:
        md, ed = wmean([x[7] for x in r], [x[8] for x in r])
        s += f'   {md:12.8f} +- {ed:10.8f}'
    print(s)

# consistency of the samples with each other: chi^2 of the sample means with respect to the weighted mean
print()
print(f'chi^2 of the {len(sys.argv) - 1} sample means with respect to their weighted mean ({len(sys.argv) - 2} degrees of freedom):')
print('term     3 <V_k^(3)>    <V_123,k>    difference   difference with respect to 0 (its exact value; '
      f'{len(sys.argv) - 1} degrees of freedom)')
for t in terms:
    r = rows[t]
    if not r:
        continue
    out = f'{t:4s}'
    for iv, ie in ((1, 2), (4, 5), (7, 8)):
        if len(r[0]) <= ie:
            continue
        m, e = wmean([x[iv] for x in r], [x[ie] for x in r])
        out += f'{sum(((x[iv] - m) / x[ie])**2 for x in r):13.2f}'
    if len(r[0]) >= 9:
        out += f'{sum((x[7] / x[8])**2 for x in r):13.2f}'
    print(out)
