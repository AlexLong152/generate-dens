"""Hellmann-Feynman check from the logs of validate.sh (section hf): central differences of E against the
   expectation values at the central point."""
import re

def get(name):
    txt = open(f'logs/{name}.log').read()
    f = lambda pat: float(re.search(pat + r'\s+(-?\d+\.\d+)', txt).group(1))
    return dict(E=f(r'\n E ='), vnn=f(r'<V_NN> strong'), vc=f(r'<V_C>  pp Coulomb'), v1s0=f(r'1S0, pp or nn pair'))

b = get('hf_base')
rows = [('strong potential, factor s on V_NN', 'hf_vs_p', 'hf_vs_m', 0.002, b['vnn']),
        ('1S0 pp potential, factor c = 0.98', 'hf_cd_p', 'hf_cd_m', 0.002, b['v1s0'] / 0.98),
        ('Coulomb potential, factor', 'hf_cs_p', 'hf_cs_m', 0.02, b['vc'])]
print(f"E = {b['E']:.7f} MeV at the central point")
for label, a, c, h, ev in rows:
    d = (get(a)['E'] - get(c)['E']) / h
    print(f'{label:38s} dE/d(factor) = {d:12.6f} MeV   expectation value = {ev:12.6f} MeV   difference = {1000 * (d - ev):8.3f} keV')
