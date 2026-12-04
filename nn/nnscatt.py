"""
nnscatt.py -- two-nucleon bound-state and scattering solvers used to validate the potential of smsnn.py.

Equations (App. C of arXiv:1711.08821, in the units of SPEC.md):
    K(p',p) = V(p',p) + (m/hbar^2) P int dq q^2 V(p',q) K(q,p) / (k^2 - q^2),
    tan(delta) = -(pi/2) k (m/hbar^2) K(k,k),        S = (1 - i rho K)(1 + i rho K)^-1, rho = (pi/2) k m/hbar^2,
with V in MeV fm^3 in the basis without i^l, m = 2 mp mn/(mp+mn) (np), mp (pp), mn (nn), and the
relativistic relation between E_lab and k^2.
"""
from math import pi, sqrt, log

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import spherical_jn, spherical_yn, digamma

from smsnn import HBARC, MN, MP, MNEUT, ALPHA

EULER = 0.5772156649015329


# ---------------------------------------------------------------------------------------------------
# meshes, kinematics
# ---------------------------------------------------------------------------------------------------
def panel_mesh(edges, n):
    """Composite Gauss-Legendre mesh on the panels [edges[i], edges[i+1]] with n points each."""
    x, w = leggauss(n)
    ps, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        ps.append(0.5 * (a + b) + 0.5 * (b - a) * x)
        ws.append(0.5 * (b - a) * w)
    return np.concatenate(ps), np.concatenate(ws)


DEFAULT_EDGES = [0.0, 0.1, 0.3, 0.7, 1.5, 3.0, 6.0, 12.0, 24.0, 48.0]


def k_of_elab(elab, system="np"):
    """Relative momentum (fm^-1) for the laboratory kinetic energy (MeV), App. C of the paper."""
    if system == "np":
        k2 = MP**2 * elab * (elab + 2 * MNEUT) / ((MNEUT + MP)**2 + 2 * elab * MP)
    elif system == "pp":
        k2 = 0.5 * MP * elab
    elif system == "nn":
        k2 = 0.5 * MNEUT * elab
    else:
        raise ValueError(system)
    return sqrt(k2) / HBARC


def mass_of(system):
    return {"np": MN, "pp": MP, "nn": MNEUT}[system]


# ---------------------------------------------------------------------------------------------------
# K matrix
# ---------------------------------------------------------------------------------------------------
def kmatrix_onshell(Vfull, p, w, k, mass, ncoup, pmax):
    """
    On-shell K matrix (ncoup x ncoup, MeV fm^3).  Vfull: potential on the points (p_1..p_N, k) for
    each channel, shape (ncoup*(N+1), ncoup*(N+1)), index ic*(N+1) + ip.  The mesh covers [0, pmax];
    P int_0^pmax dq/(k^2-q^2) = ln((pmax+k)/(pmax-k))/(2k) is added to the subtraction term.
    """
    N = p.size
    mfac = mass / HBARC**2
    g = np.empty(N + 1)
    g[:N] = mfac * w * p**2 / (k**2 - p**2)
    g[N] = -mfac * k**2 * (np.sum(w / (k**2 - p**2)) - log((pmax + k) / (pmax - k)) / (2 * k))
    G = np.tile(g, ncoup)
    A = np.eye(ncoup * (N + 1)) - Vfull * G[None, :]
    K = np.linalg.solve(A, Vfull)
    idx = [ic * (N + 1) + N for ic in range(ncoup)]
    return K[np.ix_(idx, idx)]


def khat(Kon, k, mass):
    """Dimensionless matrix K^ = -rho K (= tan(delta) for one channel)."""
    return -(pi / 2) * k * mass / HBARC**2 * Kon


def stapp(Kh):
    """
    Phase parameters from K^ (basis without i^l).  One channel: delta.  Two channels: Stapp (bar)
    parameters (delta_-, delta_+, epsilon) in degrees; S~_{l'l} = i^(l-l') S_{l'l} is the S matrix in
    the usual convention (cf. Eq. (C.4) of the paper), i.e. the off-diagonal element changes sign.
    """
    Kh = np.atleast_2d(Kh)
    if Kh.shape[0] == 1:
        return np.degrees(np.arctan(Kh[0, 0]))
    one = np.eye(2)
    S = (one + 1j * Kh) @ np.linalg.inv(one - 1j * Kh)
    S[0, 1] *= -1
    S[1, 0] *= -1
    dm = 0.5 * np.angle(S[0, 0])
    dp = 0.5 * np.angle(S[1, 1])
    s2e = (-1j * S[0, 1] * np.exp(-1j * (dm + dp))).real
    eps = 0.5 * np.arcsin(np.clip(s2e, -1, 1))
    return np.degrees(dm), np.degrees(dp), np.degrees(eps)


def blatt(Kh):
    """Eigenphases (degrees) and mixing parameter of the coupled K^ (Blatt-Biedenharn)."""
    ev, U = np.linalg.eigh(0.5 * (Kh + Kh.T))
    return np.degrees(np.arctan(ev)), U


class Scatt:
    """Scattering in one block of an smsnn.SMS potential on a fixed mesh (the potential on the mesh is
    computed once; for each energy only the row with the on-shell momentum is added)."""

    def __init__(self, pot, block, mt, edges=DEFAULT_EDGES, npan=24, extra=None):
        self.pot, self.block, self.mt = pot, block, mt
        self.system = {-1: "nn", 0: "np", 1: "pp"}[mt]
        self.mass = mass_of(self.system)
        self.p, self.w = panel_mesh(edges, npan)
        self.pmax = float(edges[-1])
        self.ncoup = block[3]
        self.V = pot.block(block, mt, self.p)
        self.extra = extra          # function (p_row, p_col, l) -> additional potential (e.g. Coulomb)
        self.ls = [block[4]] if self.ncoup == 1 else [block[4], block[5]]
        if extra is not None:
            self._add_extra(self.V, self.p, self.p)

    def _add_extra(self, V, pr, pc):
        nr, nc = pr.size, pc.size
        for a, l in enumerate(self.ls):
            V[a * nr:(a + 1) * nr, a * nc:(a + 1) * nc] += self.extra(pr, pc, l)

    def vfull(self, k):
        N, nc = self.p.size, self.ncoup
        kk = np.array([k])
        Vr = self.pot.block(self.block, self.mt, self.p, kk)          # (nc*N, nc)
        Vk = self.pot.block(self.block, self.mt, kk, kk)              # (nc, nc)
        if self.extra is not None:
            self._add_extra(Vr, self.p, kk)
            self._add_extra(Vk, kk, kk)
        Vf = np.empty((nc * (N + 1), nc * (N + 1)))
        for a in range(nc):
            for b in range(nc):
                Vf[a * (N + 1):a * (N + 1) + N, b * (N + 1):b * (N + 1) + N] = self.V[a * N:(a + 1) * N, b * N:(b + 1) * N]
                Vf[a * (N + 1):a * (N + 1) + N, b * (N + 1) + N] = Vr[a * N:(a + 1) * N, b]
                Vf[a * (N + 1) + N, b * (N + 1):b * (N + 1) + N] = Vr[b * N:(b + 1) * N, a]
                Vf[a * (N + 1) + N, b * (N + 1) + N] = Vk[a, b]
        return Vf

    def khat(self, k):
        Kon = kmatrix_onshell(self.vfull(k), self.p, self.w, k, self.mass, self.ncoup, self.pmax)
        return khat(Kon, k, self.mass)

    def phases(self, elab):
        out = stapp(self.khat(k_of_elab(elab, self.system)))
        if self.block[:6] == (1, 1, 0, 2, 0, 2) and out[0] < 0:
            # 3S1 with one bound state: delta -> 180 deg at threshold; (delta_-, eps) -> (delta_- + 180, -eps)
            # is the same S matrix
            out = (out[0] + 180.0, out[1], -out[2])
        return out

    def kcot(self, k):
        """k cot(delta) (uncoupled) or k cot of the first eigenphase with mainly l = j-1 (coupled)."""
        Kh = self.khat(k)
        if self.ncoup == 1:
            return k / Kh[0, 0]
        ev, U = np.linalg.eigh(0.5 * (Kh + Kh.T))
        i = int(np.argmax(np.abs(U[0, :])))
        return k / ev[i]

    def ere(self, ks=None, deg=3):
        """Scattering length and effective range (fm) from a polynomial fit of k cot(delta) in k^2."""
        if ks is None:
            ks = np.linspace(0.01, 0.12, 12)
        y = np.array([self.kcot(k) for k in ks])
        c = np.polynomial.polynomial.polyfit(ks**2, y, deg)
        return -1.0 / c[0], 2.0 * c[1], c


# ---------------------------------------------------------------------------------------------------
# deuteron
# ---------------------------------------------------------------------------------------------------
def deuteron(pot, edges=DEFAULT_EDGES, npan=24, mass=MN, rmatch=(12.0, 20.0), verbose=False, full=False):
    """
    Deuteron from (hbar^2/m) p^2 psi_l + sum_l' int dp' p'^2 V_ll' psi_l' = E psi_l  (3S1-3D1, np).
    Returns a dict: E (nonrelativistic eigenvalue), B_rel (binding energy from the relativistic
    relation E_d = 2 sqrt(m^2 - gamma^2) - 2 m with gamma^2 = -m E/hbar^2), P_D, A_S, eta, r_d, Q, <T>.
    """
    blk = (1, 1, 0, 2, 0, 2)
    p, w = panel_mesh(edges, npan)
    N = p.size
    V = pot.block(blk, 0, p)
    hb2m = HBARC**2 / mass
    sw = np.sqrt(w) * p
    sw2 = np.concatenate([sw, sw])
    H = V * sw2[:, None] * sw2[None, :]
    asym = np.max(np.abs(H - H.T))
    H = 0.5 * (H + H.T)
    T = hb2m * np.concatenate([p**2, p**2])
    H[np.diag_indices(2 * N)] += T
    ev, U = np.linalg.eigh(H)
    E = ev[0]
    phi = U[:, 0]
    if phi[np.argmax(np.abs(phi[:N]))] < 0:
        phi = -phi
    psi0, psi2 = phi[:N] / sw, phi[N:] / sw
    PD = float(np.sum(phi[N:]**2))
    Tkin = float(np.sum(T * phi**2))
    gam2 = -mass * E / HBARC**2                      # fm^-2
    gam = sqrt(gam2)
    Brel = 2 * mass - 2 * sqrt(mass**2 - mass * (-E))     # (gamma hbar c)^2 = m |E|
    Brel_pn = MP + MNEUT - sqrt(MP**2 - mass * (-E)) - sqrt(MNEUT**2 - mass * (-E))
    out = dict(E=E, B_rel=Brel, B_rel_pn=Brel_pn, PD=100 * PD, Tkin=Tkin, gamma=gam, n_neg=int(np.sum(ev < 0)),
               asym=asym)

    # coordinate space: u(r) = sqrt(2/pi) r int dp p^2 j_0(pr) psi_0(p),  w(r) = - sqrt(2/pi) r int dp p^2 j_2(pr) psi_2(p)
    # psi on a dense mesh from the homogeneous equation psi_l(p) = sum_l' int dp' p'^2 V_ll'(p,p') psi_l'(p') / (E - hb2m p^2)
    pd, wd = panel_mesh(np.concatenate([np.arange(0.0, 12.0, 0.25), np.arange(12.0, 48.0001, 1.5)]), 12)
    Nd = pd.size
    Vr = pot.block(blk, 0, pd, p)                    # (2 Nd, 2 N)
    src = Vr @ np.concatenate([w * p**2 * psi0, w * p**2 * psi2])
    den = E - hb2m * pd**2
    psid0, psid2 = src[:Nd] / den, src[Nd:] / den
    out["norm_dense"] = float(np.sum(wd * pd**2 * (psid0**2 + psid2**2)))

    rg, rw = panel_mesh(np.concatenate([np.arange(0.0, 4.0, 0.25), np.arange(4.0, rmatch[1] + 1e-9, 0.5)]), 10)
    pr = np.outer(rg, pd)
    u = sqrt(2 / pi) * rg * (spherical_jn(0, pr) @ (wd * pd**2 * psid0))
    wv = -sqrt(2 / pi) * rg * (spherical_jn(2, pr) @ (wd * pd**2 * psid2))
    x = gam * rg
    m = (rg >= rmatch[0]) & (rg <= rmatch[1])
    AS_r = u[m] * np.exp(x[m])
    eta_r = wv[m] / (u[m] * (1 + 3 / x[m] + 3 / x[m]**2))
    AS, eta = float(AS_r[-1]), float(eta_r[-1])
    # use the value at the largest r; spread over the matching interval as accuracy indicator
    out.update(AS=AS, eta=eta, AS_spread=float(np.ptp(AS_r)), eta_spread=float(np.ptp(eta_r)))
    R = rmatch[1]
    out["norm_r_inner"] = float(np.sum(rw * (u**2 + wv**2)))
    # tails with the asymptotic forms
    rt, wt = panel_mesh(np.linspace(R, R + 120.0, 61), 10)
    xt = gam * rt
    ut = AS * np.exp(-xt)
    wt_ = eta * AS * np.exp(-xt) * (1 + 3 / xt + 3 / xt**2)
    norm_r = out["norm_r_inner"] + float(np.sum(wt * (ut**2 + wt_**2)))
    r2 = float(np.sum(rw * rg**2 * (u**2 + wv**2)) + np.sum(wt * rt**2 * (ut**2 + wt_**2)))
    Q = float(np.sum(rw * rg**2 * (sqrt(8.0) * u * wv - wv**2)) + np.sum(wt * rt**2 * (sqrt(8.0) * ut * wt_ - wt_**2))) / 20.0
    out.update(norm_r=norm_r, rd=0.5 * sqrt(r2 / norm_r), Q=Q / norm_r)
    out["u_over_r_0"] = float(u[0] / rg[0])
    if full:
        out.update(p=p, w=w, psi0=psi0, psi2=psi2, r=rg, u=u, wr=wv)
    return out


# ---------------------------------------------------------------------------------------------------
# Coulomb (Vincent-Phatak)
# ---------------------------------------------------------------------------------------------------
def alpha_prime(k, mass=MP):
    """Energy-dependent strength of the potential V_C1 = alpha'/r (Sec. 5 of the paper); k in fm^-1."""
    x = (k * HBARC / mass)**2
    return ALPHA * (1 + 2 * x) / sqrt(1 + x)


class CutCoulomb:
    """Partial-wave matrix elements of alpha' hbar c / r, cut off at r = R:
       V_l(p',p) = (2/pi) alpha' hbar c int_0^R dr r j_l(p'r) j_l(pr)        (MeV fm^3)."""

    def __init__(self, R, nr=3000):
        self.R = R
        x, w = leggauss(nr)
        self.r = 0.5 * R * (x + 1)
        self.wr = 0.5 * R * w
        self.strength = 1.0          # alpha' hbar c, set per energy

    def __call__(self, pr, pc, l):
        Jr = spherical_jn(l, np.outer(pr, self.r))
        Jc = Jr if pc is pr else spherical_jn(l, np.outer(pc, self.r))
        return (2 / pi) * self.strength * (Jr * (self.wr * self.r)[None, :]) @ Jc.T


def coulomb_FG(l, eta, rho):
    """Regular and irregular Coulomb functions and derivatives with respect to rho."""
    import mpmath as mp
    mp.mp.dps = 30
    F = mp.coulombf(l, eta, rho)
    G = mp.coulombg(l, eta, rho)
    Fp = mp.diff(lambda x: mp.coulombf(l, eta, x), rho)
    Gp = mp.diff(lambda x: mp.coulombg(l, eta, x), rho)
    return float(F), float(Fp), float(G), float(Gp)


def free_FG(l, rho):
    """Riccati-Bessel F = rho j_l, G = -rho y_l and derivatives with respect to rho."""
    F = rho * spherical_jn(l, rho)
    G = -rho * spherical_yn(l, rho)
    Fp = spherical_jn(l, rho) + rho * spherical_jn(l, rho, derivative=True)
    Gp = -spherical_yn(l, rho) - rho * spherical_yn(l, rho, derivative=True)
    return F, Fp, G, Gp


class ScattCoulomb:
    """pp scattering with V_C1 = alpha'/r by the method of Vincent and Phatak: the Coulomb potential is
    cut off at R, the K matrix with respect to free waves is computed in momentum space and matched
    at r = R to Coulomb functions.  Phase shifts with respect to Coulomb functions F_l(eta', k r)."""

    def __init__(self, pot, block, R=10.0, edges=None, npan=24, mt=1, energy_dep_alpha=True, nr=3000):
        if edges is None:
            edges = list(np.arange(0.0, 4.0001, 0.25)) + [5.0, 6.5, 9.0, 13.0, 20.0, 32.0, 48.0]
        self.R = R
        self.cc = CutCoulomb(R, nr=nr)
        self.sc = Scatt(pot, block, mt, edges=edges, npan=npan, extra=None)
        self.Vnuc = self.sc.V.copy()
        self.block = block
        self.ls = self.sc.ls
        self.mass = self.sc.mass
        self.energy_dep_alpha = energy_dep_alpha
        # Coulomb matrices for unit strength on the mesh
        self.VC = {l: self.cc(self.sc.p, self.sc.p, l) for l in self.ls}

    def eta(self, k):
        a = alpha_prime(k, self.mass) if self.energy_dep_alpha else ALPHA
        return self.mass * a / (2 * k * HBARC), a

    def khat_coul(self, k):
        sc = self.sc
        N, nc = sc.p.size, sc.ncoup
        eta, a = self.eta(k)
        strength = a * HBARC
        V = self.Vnuc.copy()
        for i, l in enumerate(self.ls):
            V[i * N:(i + 1) * N, i * N:(i + 1) * N] += strength * self.VC[l]
        sc.V = V
        self.cc.strength = strength
        sc.extra = self.cc
        Kh = sc.khat(k)                      # K^ with respect to free waves for the cut-off problem
        sc.extra = None
        rho = k * self.R
        F0, F0p, G0, G0p, FC, FCp, GC, GCp = (np.zeros((nc, nc)) for _ in range(8))
        for i, l in enumerate(self.ls):
            F0[i, i], F0p[i, i], G0[i, i], G0p[i, i] = free_FG(l, rho)
            FC[i, i], FCp[i, i], GC[i, i], GCp[i, i] = coulomb_FG(l, eta, rho)
        L = (F0p + G0p @ Kh) @ np.linalg.inv(F0 + G0 @ Kh)
        KhC = np.linalg.solve(GCp - L @ GC, L @ FC - FCp)
        return KhC, eta

    def phases(self, elab):
        k = k_of_elab(elab, "pp")
        KhC, eta = self.khat_coul(k)
        return stapp(KhC)

    def ere_function(self, k):
        """Coulomb-modified effective-range function C0^2 k cot(delta) + 2 k eta h(eta) (1S0)."""
        KhC, eta = self.khat_coul(k)
        c2 = 2 * pi * eta / np.expm1(2 * pi * eta)
        h = digamma(1j * eta).real - log(eta)
        return c2 * k / KhC[0, 0] + 2 * k * eta * h

    def ere(self, ks=None, deg=3):
        if ks is None:
            ks = np.linspace(0.04, 0.26, 12)
        y = np.array([self.ere_function(k) for k in ks])
        c = np.polynomial.polynomial.polyfit(ks**2, y, deg)
        return -1.0 / c[0], 2.0 * c[1], c
