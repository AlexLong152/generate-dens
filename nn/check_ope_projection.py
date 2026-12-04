"""
check_ope_projection.py -- sign and ordering convention of the partial-wave matrix elements, fixed
independently of the port and of the kernels of smsnn.py.

The regularised one-pion exchange of the paper (Eqs. (3.7)-(3.9) of arXiv:1711.08821),

    V_1pi(M; q) = -(gA^2 / 4 Fpi^2) [ s1.q s2.q / (q^2 + M^2) + C(M) s1.s2 ] exp(-(q^2 + M^2)/Lambda^2),   q = p' - p,
    np:  -V(M_pi0) + 2 (-1)^(t+1) V(M_pi+-),        pp, nn:  V(M_pi0),

is projected on the basis of SPEC.md Sec. 2 by a four-dimensional angular quadrature:

    <p'(l's)j m_j| V |p(ls)j m_j> = int dO' dO sum  <l'm' s ms'|j mj> <l m s ms|j mj>
                                    conj(Y_l'm'(p'^)) Y_lm(p^) <s ms'| V(p'-p) |s ms> / (2 pi)^3,
    |s ms> = sum <1/2 m1 1/2 m2|s ms> |m1>|m2>,   Pauli matrices explicit, Condon-Shortley, no i^l.

Compared with (i) the long-range part of the unmodified port at LO (chiral_order = 0, where it is the
one-pion exchange only), entries as returned by get_chiral_potential without the factor pi/2, and
(ii) smsnn.SMS(order = 0).

Run:  python3 check_ope_projection.py > logs/check_ope_projection.log
"""
import contextlib
import io
import time
from math import pi, sqrt, erfc, exp

import numpy as np
from numpy.polynomial.legendre import leggauss

import smsnn
from smsnn import cg, ylm_phi0, PAPER, SMS

print("check_ope_projection.py", time.strftime("%Y-%m-%d %H:%M:%S"))
gA, Fpi = PAPER["axial_coupling"], PAPER["pion_decay_constant"]
M0, Mc = PAPER["mass_neutral_pion"], PAPER["mass_charged_pion"]

s0 = np.eye(2)
sig = [np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], dtype=complex)]
S1 = [np.kron(s, s0) for s in sig]
S2 = [np.kron(s0, s) for s in sig]


def spin_vec(s, ms):
    v = np.zeros(4)
    for i1, m1 in enumerate((0.5, -0.5)):
        for i2, m2 in enumerate((0.5, -0.5)):
            if abs(m1 + m2 - ms) < 1e-9:
                v[2 * i1 + i2] = cg(0.5, m1, 0.5, m2, s, ms)
    return v


def Cfun(M, lam):
    return -(lam * (lam**2 - 2 * M**2) + 2 * sqrt(pi) * M**3 * exp(M**2 / lam**2) * erfc(M / lam)) / (3 * lam**3)


def ope_me(qv, M, lam, s, msp, ms):
    """<s ms'| V_1pi(M; q) |s ms> for an array of vectors q (n,3); GeV^-2 (without 1/(2pi)^3)."""
    bra, ket = spin_vec(s, msp), spin_vec(s, ms)
    q2 = np.sum(qv**2, axis=1)
    t = np.zeros(q2.shape, dtype=complex)
    for a in range(3):
        for b in range(3):
            mab = bra @ (S1[a] @ S2[b]) @ ket
            if mab != 0:
                t += qv[:, a] * qv[:, b] * mab
    ss = bra @ sum(S1[a] @ S2[a] for a in range(3)) @ ket
    return -(gA**2 / (4 * Fpi**2)) * (t / (q2 + M**2) + Cfun(M, lam) * ss) * np.exp(-(q2 + M**2) / lam**2)


def ylm(l, m, x, phi):
    return ylm_phi0(l, m, x) * np.exp(1j * m * phi)


NTH, NPH = 20, 40
xg, wg = leggauss(NTH)
ph = 2 * pi * np.arange(NPH) / NPH
X, PHI = np.meshgrid(xg, ph, indexing="ij")
W = (wg[:, None] * np.full(NPH, 2 * pi / NPH)[None, :]).ravel()
X, PHI = X.ravel(), PHI.ravel()
ST = np.sqrt(1 - X**2)
DIR = np.stack([ST * np.cos(PHI), ST * np.sin(PHI), X], axis=1)          # (n,3)
NA = X.size


def project(pp_, p_, lp, l, s, j, mj, system, t, lam):
    """4-dimensional quadrature; momenta in GeV; result in GeV^-2."""
    # all pairs of directions: rows p'^ (index a), columns p^ (index b)
    qv = (pp_ * DIR[:, None, :] - p_ * DIR[None, :, :]).reshape(-1, 3)
    WW = (W[:, None] * W[None, :]).ravel()
    tot = 0.0
    for msp in np.arange(-s, s + 1):
        mp = mj - msp
        if abs(mp) > lp:
            continue
        c1 = cg(lp, mp, s, msp, j, mj)
        if c1 == 0:
            continue
        Yp = np.conj(ylm(lp, int(mp), X, PHI))
        for ms in np.arange(-s, s + 1):
            m = mj - ms
            if abs(m) > l:
                continue
            c2 = cg(l, m, s, ms, j, mj)
            if c2 == 0:
                continue
            Y = ylm(l, int(m), X, PHI)
            if system == "np":
                me = -ope_me(qv, M0, lam, s, msp, ms) + 2 * (-1)**(t + 1) * ope_me(qv, Mc, lam, s, msp, ms)
            else:
                me = ope_me(qv, M0, lam, s, msp, ms)
            tot += c1 * c2 * np.sum(WW * (Yp[:, None] * Y[None, :]).ravel() * me)
    return tot / (2 * pi)**3


# momenta (fm^-1) and channels
pairs = [(0.3, 0.3), (0.5, 1.2), (1.2, 0.5), (1.5, 2.5)]
chan = [  # (name, l', l, s, j, t)
    ("1S0", 0, 0, 0, 0, 1), ("3P0", 1, 1, 1, 0, 1), ("1P1", 1, 1, 0, 1, 0), ("3P1", 1, 1, 1, 1, 1),
    ("3S1", 0, 0, 1, 1, 0), ("<3S1|V|3D1>", 0, 2, 1, 1, 0), ("<3D1|V|3S1>", 2, 0, 1, 1, 0), ("3D1", 2, 2, 1, 1, 0),
    ("1D2", 2, 2, 0, 2, 1), ("3D2", 2, 2, 1, 2, 0),
    ("3P2", 1, 1, 1, 2, 1), ("<3P2|V|3F2>", 1, 3, 1, 2, 1), ("<3F2|V|3P2>", 3, 1, 1, 2, 1), ("3F2", 3, 3, 1, 2, 1),
]

for lam_MeV in (450, 500):
    lam = lam_MeV * 1e-3
    m = smsnn.set_port_constants("paper")
    import port.constants as pc
    hbarc = pc.hbar_c_GeV
    nodes = np.array(sorted({x for pr in pairs for x in pr}))
    with contextlib.redirect_stdout(io.StringIO()):
        P = m.SMSChiralPotential(0, "np", {450: 2, 500: 3}[lam_MeV])
        spec, cont = P.get_chiral_potential(nodes, 2)
    spec = spec * 2 / pi
    # (the 1S0 contact constants of pp are irrelevant here: only the long-range part is compared)
    S = SMS(lam_MeV, order=0, constants="paper", hbarc=pc.hbar_c, iso1s0={"pp": (0.0, 0.0), "nn": (0.0, 0.0)})
    print("\nLambda = %d MeV, np, LO long-range part (one-pion exchange); values in GeV^-2" % lam_MeV)
    print("  %-14s %5s %5s  %16s %16s %16s   %10s %10s  %s" % ("element", "p'", "p", "4-dim quadrature", "port (LO)",
                                                            "smsnn", "quad/port", "quad/smsnn", "Im, m_j check"))
    worst_p = worst_s = 0.0
    for name, lp, l, s, j, t in chan:
        blk_ncoup = 2 if (s == 1 and j >= 1 and lp != j) else 1
        blk = (j, s, t, blk_ncoup, (j - 1 if blk_ncoup == 2 else lp), (j + 1 if blk_ncoup == 2 else -1))
        for (a, b) in pairs:
            ia, ib = int(np.searchsorted(nodes, a)), int(np.searchsorted(nodes, b))
            val = project(a * hbarc, b * hbarc, lp, l, s, j, min(j, 1) if s == 1 else 0, "np", t, lam)
            # second m_j as a check of rotational invariance
            val2 = project(a * hbarc, b * hbarc, lp, l, s, j, 0 if (s == 1 and j >= 1) else 0, "np", t, lam) \
                if (a, b) == pairs[1] else val
            # port entry
            if blk_ncoup == 1:
                idx = 0 if s == 0 else (5 if j == 0 else 1)
            else:
                idx = {(j - 1, j - 1): 2, (j - 1, j + 1): 3, (j + 1, j - 1): 4, (j + 1, j + 1): 5}[(lp, l)]
            ref = spec[j, idx, ia, ib]
            # smsnn
            V = S.block(blk, 0, np.array([a]), np.array([b]), parts=True)[0] / S.unit
            if blk_ncoup == 1:
                own = V[0, 0]
            else:
                own = V[(0 if lp == j - 1 else 1), (0 if l == j - 1 else 1)]
            rp, rs = val.real / ref, val.real / own
            worst_p, worst_s = max(worst_p, abs(rp - 1)), max(worst_s, abs(rs - 1))
            print("  %-14s %5.2f %5.2f  %+16.9e %+16.9e %+16.9e   %10.7f %10.7f  %.0e %.0e"
                  % (name, a, b, val.real, ref, own, rp, rs, abs(val.imag), abs(val2 - val)))
    print("  largest |ratio - 1|: quadrature/port %.1e, quadrature/smsnn %.1e" % (worst_p, worst_s))

    # pp (neutral pion only): smsnn only (the port has no pp)
    print("  pp (V(M_pi0) only), 4-dim quadrature against smsnn (order 0):")
    worst = 0.0
    for name, lp, l, s, j, t in chan:
        if t != 1:
            continue
        blk_ncoup = 2 if (s == 1 and j >= 1 and lp != j) else 1
        blk = (j, s, t, blk_ncoup, (j - 1 if blk_ncoup == 2 else lp), (j + 1 if blk_ncoup == 2 else -1))
        a, b = pairs[1]
        val = project(a * hbarc, b * hbarc, lp, l, s, j, min(j, 1) if s == 1 else 0, "pp", t, lam)
        V = S.block(blk, 1, np.array([a]), np.array([b]), parts=True)[0] / S.unit
        own = V[0, 0] if blk_ncoup == 1 else V[(0 if lp == j - 1 else 1), (0 if l == j - 1 else 1)]
        worst = max(worst, abs(val.real / own - 1))
        print("  %-14s %5.2f %5.2f  %+16.9e %+16.9e   %10.7f" % (name, a, b, val.real, own, val.real / own))
    print("  largest |ratio - 1|: %.1e" % worst)
print("\ndone", time.strftime("%H:%M:%S"))
