"""Collects numbers from the logs of fad3n into tables (markdown).  Usage: python collect.py NAME [NAME ...]
   or python collect.py --cols E,T,VNN,... NAME ..."""
import re
import sys

PAT = {
    'E': r'\n E =\s+(-?[\d.]+)',
    'T': r'<T> = 3 <psi\|H0\|Psi>\s+(-?[\d.]+)',
    'VNN': r'<V_NN> strong\s+(-?[\d.]+)',
    'VC': r'<V_C>  pp Coulomb\s+(-?[\d.]+)',
    'V1S0': r'1S0, pp or nn pair\s+(-?[\d.]+)',
    'V3N': r'<V_3N> = 3 <Psi\|V\^\(3\)\|Psi>\s+(-?[\d.]+)',
    'HmE': r'expectation values with Psi.*?<H> - E\s+(-?[\d.]+)',
    'HmEalt': r'independent discretisation.*?<H> - E\s+(-?[\d.]+)',
    'Nalt': r'independent discretisation.*?3 <psi\|Psi>\s+(-?[\d.]+)',
    'NF': r'<Psi\|Psi> in the Faddeev channels\s+(-?[\d.]+)',
    'NO': r'properties of Psi.*?<Psi\|Psi>\s+(-?[\d.]+)',
    'TO': r'<Psi\|H0\|Psi>\s+(-?[\d.]+)',
    'RQ': r'\(<Psi\|H0\|Psi> \+ <V>\) / <Psi\|Psi>\s+(-?[\d.]+)',
    'PL0': r'P\(L=0\) total\s+(-?[\d.]+)',
    'PS': r'P_S  \(L=0, symmetric space part\)\s+(-?[\d.]+)',
    'PSp': r"P_S' \(L=0, rest\)\s+(-?[\d.]+)",
    'PP': r'P_P  \(L=1\)\s+(-?[\d.]+)',
    'PD': r'P_D  \(L=2\)\s+(-?[\d.]+)',
    'PT32': r'P\(T=3/2\)\s+(-?[\d.]+E[-+]\d+)',
    'rp': r'point proton radius\s+(-?[\d.]+)',
    'rn': r'point neutron radius\s+(-?[\d.]+)',
    'anti': r'ratio =\s*(-?[\d.]+E[-+]\d+)',
    'PPsi': r'\|\|P Psi - 2 Psi\|\| / \|\|2 Psi\|\| =\s*(-?[\d.]+E[-+]\d+)',
    'nch': r'Faddeev channels:\s+(\d+)',
    'time': r'total time\s+([\d.]+)',
    'nker': r'kernel applications:\s+(\d+)',
    'Ed': r'bound state np block j s t = 1 1 0 l = 0:  E =\s+(-?[\d.]+)',
    'PDd': r'bound state np block j s t = 1 1 0 l = 0:.*?P\(l2\) =\s+([\d.]+)',
    'a1S0': r'scattering length np block j s t = 0 0 1:  a =\s+(-?[\d.]+)',
}

def parse(name):
    txt = open(f'logs/{name}.log').read()
    out = {}
    for k, pat in PAT.items():
        m = re.search(pat, txt, re.S)
        out[k] = m.group(1) if m else ''
    return out

if __name__ == '__main__':
    args = sys.argv[1:]
    cols = ['E', 'T', 'VNN', 'VC', 'HmEalt', 'NF', 'NO', 'PS', 'PSp', 'PP', 'PD', 'PT32', 'rp', 'rn', 'time']
    if args and args[0] == '--cols':
        cols = args[1].split(','); args = args[2:]
    print('| run | ' + ' | '.join(cols) + ' |')
    print('|' + '---|' * (len(cols) + 1))
    for n in args:
        d = parse(n)
        print(f'| {n} | ' + ' | '.join(d[c] for c in cols) + ' |')
