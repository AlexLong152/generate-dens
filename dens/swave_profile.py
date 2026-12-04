# Relative difference (ours - file)/file of the p12 density of the S-wave pair channels at low p12, and channel norms.
#   python swave_profile.py TWOBODYFILE_Q0 WFFILE [WFFILE ...]
import sys, numpy as np, wfnorms as W
import hdf5plugin, h5py
with h5py.File(sys.argv[1], 'r') as hf:
    g = hf[[k for k in hf.keys() if k.startswith('RHO')][0]]
    rho = g['RHO'][()]; qn = hf['qn2Nchan'][()]; ri = hf['rhoindx'][()]; p = hf['p12p'][()]; w = hf['p12w'][()]
ref = {}
for ia, x in enumerate(qn):
    ll, ss, jj, tt, mt, m, twoM = (int(v) for v in x); k = ri[ia, ia]
    if k: ref[(ll, ss, jj, tt, mt)] = ref.get((ll, ss, jj, tt, mt), 0) + 0.5 * np.diag(rho[k - 1])
keys = [(0, 0, 0, 1, 1), (0, 0, 0, 1, 0), (0, 1, 1, 0, 0)]
ips = [0, 5, 10, 13, 17]
print('columns: relative difference of the p12 density at p12 =', ' '.join(f'{p[i]:.3f}' for i in ips), 'fm^-1;  norm ours - file;  total norm in 62 channels - file')
tot_ref = sum(float((w * p * p) @ v) for v in ref.values())
for fn in sys.argv[2:]:
    wf = W.read_wf(fn); d = W.channel_density(wf); wt = wf['wp'] * wf['p']**2
    tot = sum(float(wt @ v) for v in d.values())
    print(f'{fn.split("/")[-1][:34]:34s} E = {wf["E"]:.6f}  total {tot - tot_ref:+.2e}')
    for k in keys:
        print(f'    {W.name(k):16s}', ' '.join(f'{(d[k][i] - ref[k][i]) / ref[k][i]:+.2e}' for i in ips), f'   {float(wt @ d[k]) - float((w * p * p) @ ref[k]):+.2e}')
