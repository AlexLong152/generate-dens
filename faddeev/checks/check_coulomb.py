"""Independent evaluation of the matrix elements printed by test_coul:
   V_C,l(p,p') = (2/pi) alpha hbarc int_0^R dr r j_l(pr) j_l(p'r), R = 20 fm   (adaptive quadrature; l = 0 also in
   closed form with the cosine integral), and the Malfliet-Tjon V potential (2/pi) int dr r^2 j_l V(r) j_l
   = (V_i/(pi p p')) Q_l((p^2 + p'^2 + mu_i^2)/(2 p p')) with Q_l from mpmath."""
import sys
import numpy as np
from scipy import integrate, special
import mpmath as mp

alpha, hbarc, R = 1.0 / 137.035999, 197.327, 20.0
va, vr, mua, mur = -570.3316, 1438.4812, 1.55, 3.11

def coul_num(l, p, pp):
    f = lambda r: r * special.spherical_jn(l, p * r) * special.spherical_jn(l, pp * r)
    npan = max(8, int((p + pp) * R / 6.0) + 1)
    edges = np.linspace(0.0, R, npan + 1)
    s = sum(integrate.quad(f, a, b, epsabs=1e-14, epsrel=1e-13, limit=200)[0] for a, b in zip(edges[:-1], edges[1:]))
    return 2.0 / np.pi * alpha * hbarc * s

def cin(x):
    return np.euler_gamma + np.log(x) - special.sici(x)[1] if x > 0 else 0.0

def coul_s(p, pp):
    return alpha * hbarc / (np.pi * p * pp) * (cin((p + pp) * R) - cin(abs(p - pp) * R))

def yuk(l, p, pp, v, mu):
    z = (mp.mpf(p)**2 + mp.mpf(pp)**2 + mp.mpf(mu)**2) / (2 * mp.mpf(p) * mp.mpf(pp))
    return float(v / (mp.pi * p * pp) * mp.legenq(l, 0, z, type=3).real)

mp.mp.dps = 30
dmax_c, dmax_s, dmax_y = {}, 0.0, {}
for line in open(sys.argv[1]):
    if line.startswith('#') or not line.strip():
        continue
    t = line.split()
    l, p, pp, vc, vy = int(t[0]), float(t[1]), float(t[2]), float(t[3]), float(t[4])
    ref = coul_num(l, p, pp)
    dmax_c[l] = max(dmax_c.get(l, 0.0), abs(vc - ref))
    if l == 0:
        dmax_s = max(dmax_s, abs(vc - coul_s(p, pp)))
    yref = yuk(l, p, pp, va, mua) + yuk(l, p, pp, vr, mur)
    dmax_y[l] = max(dmax_y.get(l, 0.0), abs(vy - yref) / max(abs(yref), 1e-3))
print('Coulomb, max |Fortran - adaptive quadrature| (MeV fm^3) per l:', {k: f'{v:.2e}' for k, v in sorted(dmax_c.items())})
print(f'Coulomb l = 0, max |Fortran - closed form|: {dmax_s:.2e}')
print('MT-V, max |Fortran - Q_l formula| / max(|V|, 1e-3) per l:', {k: f'{v:.2e}' for k, v in sorted(dmax_y.items())})
