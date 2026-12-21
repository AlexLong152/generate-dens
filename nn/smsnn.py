"""
smsnn.py -- partial-wave matrix elements of the semilocal momentum-space regularised (SMS) chiral
NN potential at N4LO+ (Reinert, Krebs, Epelbaum, EPJA 54, 86 (2018), arXiv:1711.08821) for np, pp, nn.

What is taken from where
------------------------
* The scalar functions of the long-range part (one-pion exchange, two-pion exchange spectral integrals
  with their subtraction functions, pole terms) are evaluated with the methods of the class
  SMSChiralPotential of port/sms_chiral_potential.py (BUQEYE scattering-emulators, MIT licence, see
  port/LICENSE; a Python port of the authors' Fortran code).  The port file is unmodified; the routine
  LongRange.ops below repeats the statements of its method _long_range_interaction with numpy
  broadcasting over the momentum transfer and the spectral mass (the port loops over both), and is
  checked against that method in check_port.py.
* The partial-wave projection is NOT taken from the port.  It is done here from the operator form
  (Eq. (3.6) of the paper) in the basis of SPEC.md Sec. 2,
        |p (l s) j m_j> = sum <l m_l s m_s | j m_j> Y_{l m_l}(p^) |s m_s>      (no factors i^l),
  with Clebsch-Gordan coefficients and explicit Pauli matrices (function angular_kernels).
* The form of the contact terms is that of Sec. 2 of the paper; which power of which momentum
  multiplies which constant is as in the port (potential_functions.py), np constants from the
  port's yaml files (they agree with Table II of the paper to the digits printed there).

Normalisation
-------------
Internal unit GeV.  With <p'|V|p> = V(p',p)/(2 pi)^3 for plane waves normalised to delta^3(p'-p),
        v_{l'l}(p',p) = 2 pi int_{-1}^{1} dx  sum_ops F_op(q) K^{op}_{l'l}(p',p,x) / (2 pi)^3     [GeV^-2]
is the matrix element between states normalised as <p'l'|pl> = delta(p'-p)/p^2 delta_{l'l}.
The contact terms are (10^4/(2 pi)^3) LEC p^a p'^b exp(-(p^2+p'^2)/Lambda^2), LEC in the units of Table II.
Output:  V[MeV fm^3] = (hbar c)^3 [MeV^3 fm^3] * v[GeV^-2] * 1e-6,  to be used in
        (hbar^2/m_N) p^2 psi_l(p) + sum_l' int dp' p'^2 V_{l l'}(p,p') psi_l'(p') = E psi_l(p).
"""
import contextlib
import io
import os
import sys
from functools import lru_cache
from math import pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline
from scipy.special import erfc, lpmv, factorial

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

# ----------------------------------------------------------------------------------------------------
# constants
# ----------------------------------------------------------------------------------------------------
HBARC = 197.327          # MeV fm   (SPEC.md Sec. 1)
MN = 938.918             # MeV      average nucleon mass 2 mp mn/(mp+mn) (paper Sec. 5.1, SPEC.md)
MP = 938.272             # MeV      (paper Sec. 6.1)
MNEUT = 939.565          # MeV      (paper Sec. 6.1)
ALPHA = 1.0 / 137.035999
HB2M = HBARC**2 / MN     # 41.4710 MeV fm^2

# constants of the potential as printed in the paper (Sec. 6.1), in GeV
PAPER = dict(Mn_GeV=0.938918, axial_coupling=1.29, pion_decay_constant=0.0924,
             mass_neutral_pion=0.13498, mass_charged_pion=0.13957, mass_pion=0.13803)


def set_port_constants(which="paper"):
    """Import the port module and set the constants it uses (module globals; the file is not changed)."""
    import port.constants as pc
    import port.sms_chiral_potential as m
    if which == "paper":
        for k, v in PAPER.items():
            setattr(m, k, v)
    elif which == "port":
        for k in PAPER:
            setattr(m, k, getattr(pc, k))
    else:
        raise ValueError(which)
    return m


def read_lecs(lam):
    """np constants at N4LO+ from the yaml file of the port (units 10^4 GeV^(-2-2n))."""
    fn = os.path.join(HERE, "port", "sms_lecs_n4lop_lam%d.yaml" % lam)
    d = {}
    with open(fn) as f:
        for line in f:
            line = line.split("#")[0].strip()
            if ":" not in line:
                continue
            k, v = line.rsplit(":", 1)
            d[k.strip()] = float(v)
    return d


# ----------------------------------------------------------------------------------------------------
# long-range part: scalar functions of q
# ----------------------------------------------------------------------------------------------------
class LongRange:
    """
    Scalar functions F[op, iso](q), op = 0..3 (C, S, T, LS in the decomposition (3.6) of the paper,
    S multiplying sigma1.sigma2, T multiplying sigma1.q sigma2.q; F[3] = -2 V_LS of Eq. (3.6), i.e. the
    coefficient of i S.(k x q), S = (sigma1+sigma2)/2, as in the port),
    iso = 0: isoscalar V, 1: coefficient W of tau1.tau2, 2: charge-dependent part of the one-pion
    exchange, 4 [V(M_pi0) - V(M_pi+-)], which enters as -1/4 (np) or +1/4 (pp, nn).
    Values in GeV units including the factor 1/(2 pi)^3.
    """

    def __init__(self, lam, order=5, constants="paper", n_mu=128, mu_f=2.5, n_j=64):
        """lam: cutoff in MeV (400, 450, 500, 550); order: chiral order of the port (5: N4LO+); constants: set of
        set_port_constants; n_mu, mu_f (GeV), n_j: points and upper limit of the spectral integration, points of the
        integrals j (port)."""
        self.lam = int(lam)
        self.order = order
        self.constants = constants
        self.m = m = set_port_constants(constants)
        idx = {400: 1, 450: 2, 500: 3, 550: 4}[self.lam]
        with contextlib.redirect_stdout(io.StringIO()):
            P = m.SMSChiralPotential(order, "np", idx)
        # the port's defaults are n_mu = 128, (0.2, 0.5, 2.5) GeV and n_j = 64, (0.01, 0.1, 1.0)
        if n_mu != 128 or mu_f != 2.5:
            nodes, w = P._transformed_mesh(n_mu / 2, n_mu / 2, 0.2, 0.5, mu_f)
            P.mass_nodes = (np.asarray(nodes) + 2.0 * m.mass_pion).tolist()
            P.mass_weights = w
        if n_j != 64:
            P.j_nodes, P.j_weights = P._transformed_mesh(n_j / 2, n_j / 2, 0.01, 0.1, 1.0)
        self.P = P
        self.cut = float(P.cutoff_value)                 # GeV
        self.mN = float(m.Mn_GeV)
        self.sf = np.asarray(P._spectral_function_terms())   # spectral functions on the mass nodes
        self._spl = None

    # -- direct evaluation ---------------------------------------------------------------------
    def ops(self, q, chunk=20000):
        """F[op, iso] at the momentum transfers q (GeV); returns array (len(q), 4, 3)."""
        m = set_port_constants(self.constants)
        q = np.atleast_1d(np.asarray(q, dtype=float))
        out = np.empty((q.size, 4, 3))
        for i0 in range(0, q.size, chunk):
            out[i0:i0 + chunk] = self._ops_chunk(q[i0:i0 + chunk], m)
        return out

    def _ops_chunk(self, q, m):
        """ops for one chunk of q; m: the port's module of constants.  Statement-by-statement vectorised copy of
        SMSChiralPotential._long_range_interaction (grid -> g with shape (nq,1), mass nodes -> ps with shape (1,nmu),
        sum over the mass index)."""
        P = self.P
        chiral_order, cutoff_value = P.chiral_order, P.cutoff_value
        mass_pion, mass_neutral_pion, mass_charged_pion = m.mass_pion, m.mass_neutral_pion, m.mass_charged_pion
        axial_coupling, pion_decay_constant, Mn_GeV = m.axial_coupling, m.pion_decay_constant, m.Mn_GeV
        exp = np.exp
        nq = q.size
        sg = np.zeros((nq, 4, 3))
        g = q[:, None]
        ps = np.asarray(P.mass_nodes)[None, :]
        ws = np.asarray(P.mass_weights)[None, :]
        sf = self.sf
        faktconvnorb = -2.0
        lambda_GeV = sqrt(2.0) * cutoff_value

        error_pion_mass = erfc(2.0 * mass_pion / lambda_GeV)
        error_neutral_pion_mass = erfc(mass_neutral_pion / cutoff_value)
        error_charged_pion_mass = erfc(mass_charged_pion / cutoff_value)

        V_OPE_coeff = -(axial_coupling / (2.0 * pion_decay_constant))**2
        V4_C_coeff = 6.0 * axial_coupling**4 * mass_pion**5 / (512.0 * pi * Mn_GeV * pion_decay_constant**4)
        W4_C_coeff = 3.0 * axial_coupling**4 * mass_pion**5 / (128.0 * pi * Mn_GeV * pion_decay_constant**4)

        cs0N = -V_OPE_coeff * (((cutoff_value * (cutoff_value**2 - 2.0 * mass_neutral_pion**2))
                                / exp(mass_neutral_pion**2 / cutoff_value**2))
                               + 2.0 * sqrt(pi) * error_neutral_pion_mass
                               * mass_neutral_pion**3) / (3.0 * cutoff_value**3)
        cs0C = -V_OPE_coeff * (((cutoff_value * (cutoff_value**2 - 2.0 * mass_charged_pion**2))
                                / exp(mass_charged_pion**2 / cutoff_value**2))
                               + 2.0 * sqrt(pi) * error_charged_pion_mass
                               * mass_charged_pion**3) / (3.0 * cutoff_value**3)

        def S(a):
            """Sum over the mass nodes."""
            return a.sum(axis=1)

        if chiral_order >= 1:
            regulator = exp(-(g**2 + ps**2) / lambda_GeV**2)
            exp_term = exp(ps**2 / lambda_GeV**2)
            error = erfc(ps / lambda_GeV)
            c_functions = P._c_functions_nlo_n2lo(ps, lambda_GeV, exp_term, error)
            ca = P._spectral_integrals_nlo_n2lo(g, ps, ws, c_functions)
            sg[:, 0, 1] += S(sf[0] * ca[0] * regulator)
            sg[:, 1, 0] += S(sf[1] * ca[1] * regulator)
            sg[:, 2, 0] += S(-sf[1] * ca[2] * regulator)
            if chiral_order >= 2:
                sg[:, 0, 0] += S(sf[3] * ca[0] * regulator)
                sg[:, 1, 1] += S(sf[2] * ca[1] * regulator)
                sg[:, 2, 1] += S(-sf[2] * ca[2] * regulator)
                if chiral_order >= 3:
                    ca = P._spectral_integrals_n3lo(g, ps, ws, c_functions)
                    sg[:, 0, 0] += S(sf[8] * ca[0] * regulator)
                    sg[:, 1, 0] += S(sf[10] * ca[1] * regulator)
                    sg[:, 2, 0] += S(-sf[10] * ca[2] * regulator)
                    sg[:, 0, 1] += S(sf[9] * ca[3] * regulator)
                    sg[:, 1, 1] += S(sf[11] * ca[4] * regulator)
                    sg[:, 2, 1] += S(-sf[11] * ca[5] * regulator)
                    sg[:, 3, 0] += S(-sf[12] * ca[6] * regulator * faktconvnorb)
                    sg[:, 3, 1] += S(-sf[13] * ca[7] * regulator * faktconvnorb)

                    c_functions = P._c_functions_n3lo_n4lo(ps, lambda_GeV, exp_term, error)
                    ca = P._spectral_integrals_n3lo_n4lo(g, ps, ws, c_functions)
                    sg[:, 0, 0] += S(-sf[6] * ca[0] * regulator)
                    sg[:, 1, 0] += S(-sf[7] * ca[1] * regulator)
                    sg[:, 2, 0] += S(sf[7] * ca[2] * regulator)
                    sg[:, 0, 1] += S(-sf[4] * ca[3] * regulator)
                    sg[:, 1, 1] += S(-sf[5] * ca[4] * regulator)
                    sg[:, 2, 1] += S(sf[5] * ca[5] * regulator)
                    sg[:, 0, 0] += S(-sf[14] * ca[6] * regulator)
                    sg[:, 0, 1] += S(-sf[15] * ca[7] * regulator)
                    sg[:, 1, 1] += S(-sf[16] * ca[8] * regulator)
                    sg[:, 2, 1] += S(sf[16] * ca[9] * regulator)
                    sg[:, 3, 0] += S(sf[17] * ca[10] * regulator * faktconvnorb)
                    sg[:, 3, 1] += S(sf[18] * ca[11] * regulator * faktconvnorb)
                    if chiral_order >= 4:
                        ca = P._spectral_integrals_n4lo(g, ps, ws, c_functions)
                        sg[:, 0, 0] += S(-sf[19] * ca[0] * regulator)
                        sg[:, 1, 0] += S(-sf[21] * ca[1] * regulator)
                        sg[:, 2, 0] += S(sf[21] * ca[2] * regulator)
                        sg[:, 0, 1] += S(-sf[20] * ca[3] * regulator)
                        sg[:, 1, 1] += S(-sf[22] * ca[4] * regulator)
                        sg[:, 2, 1] += S(sf[22] * ca[5] * regulator)

        grid = q
        if chiral_order >= 3:
            c2c1 = (2.0 * V4_C_coeff * ((-2.0 * lambda_GeV * (lambda_GeV**2 + 2.0 * mass_pion**2))
                                        / exp((4.0 * mass_pion**2) / lambda_GeV**2)
                                        + error_pion_mass * mass_pion * (5.0 * lambda_GeV**2
                                                                        + 8.0 * mass_pion**2) * sqrt(pi))) / lambda_GeV**5
            c2c2 = (4.0 * V4_C_coeff * ((lambda_GeV * (lambda_GeV**2 + 4.0 * mass_pion**2))
                                        / exp((4.0 * mass_pion**2) / lambda_GeV**2)
                                        - error_pion_mass * mass_pion * (3.0 * lambda_GeV**2
                                                                        + 8.0 * mass_pion**2) * sqrt(pi))) / (3.0 * lambda_GeV**7)
            sg[:, 0, 0] += V4_C_coeff / (grid**2 + 4.0 * mass_pion**2) \
                * exp(-(grid**2 + 4.0 * mass_pion**2) / lambda_GeV**2) \
                + (c2c1 + c2c2 * grid**2) * exp(-grid**2 / lambda_GeV**2)
            c2c1 = (2.0 * W4_C_coeff * ((-2.0 * lambda_GeV * (lambda_GeV**2 + 2.0 * mass_pion**2))
                                        / exp((4.0 * mass_pion**2) / lambda_GeV**2) + error_pion_mass * mass_pion
                                        * (5.0 * lambda_GeV**2 + 8.0 * mass_pion**2) * sqrt(pi))) / lambda_GeV**5
            c2c2 = (4.0 * W4_C_coeff * ((lambda_GeV * (lambda_GeV**2 + 4.0 * mass_pion**2))
                                        / exp((4.0 * mass_pion**2) / lambda_GeV**2)
                                        - error_pion_mass * mass_pion * (3.0 * lambda_GeV**2 + 8.0 * mass_pion**2)
                                        * sqrt(pi))) / (3.0 * lambda_GeV**7)
            sg[:, 0, 1] += W4_C_coeff / (grid**2 + 4.0 * mass_pion**2) \
                * exp(-(grid**2 + 4.0 * mass_pion**2) / lambda_GeV**2) \
                + (c2c1 + c2c2 * grid**2) * exp(-grid**2 / lambda_GeV**2)

        charged_pion_propagator = exp(-(grid**2 + mass_charged_pion**2) / cutoff_value**2) \
            / (mass_charged_pion**2 + grid**2)
        neutral_pion_propagator = exp(-(grid**2 + mass_neutral_pion**2) / cutoff_value**2) \
            / (mass_neutral_pion**2 + grid**2)
        sg[:, 2, 1] += V_OPE_coeff * charged_pion_propagator
        sg[:, 2, 2] += 4.0 * V_OPE_coeff * (neutral_pion_propagator - charged_pion_propagator)
        sg[:, 1, 1] += cs0C * exp(-grid**2 / cutoff_value**2)
        sg[:, 1, 2] += 4.0 * (cs0N - cs0C) * exp(-grid**2 / cutoff_value**2)
        return sg / (2.0 * pi)**3

    # -- spline --------------------------------------------------------------------------------
    def qmax(self):
        """Momentum transfer beyond which the long-range part is set to zero: exp(-q^2/(2 Lambda^2)) = e^-72."""
        return 12.0 * self.cut

    def build_spline(self, n_spl=12000):
        """Cubic splines of the 12 operator functions on n_spl points up to qmax."""
        qg = np.linspace(0.0, self.qmax(), n_spl)
        qg[0] = 1.0e-8                      # the port's expressions contain q^4/q^2; value at 0 by continuity
        F = self.ops(qg).reshape(n_spl, 12)
        qg[0] = 0.0
        self._spl = CubicSpline(qg, F, axis=0, bc_type=((1, np.zeros(12)), "not-a-knot"))
        self.n_spl = n_spl
        return self

    def ops_fast(self, q):
        """Spline interpolation of F[op, iso]; q of any shape, result shape q.shape + (4, 3)."""
        if self._spl is None:
            self.build_spline()
        q = np.asarray(q, dtype=float)
        return self._spl(q.ravel()).reshape(q.shape + (4, 3))


# ----------------------------------------------------------------------------------------------------
# angular momentum algebra: kernels of the partial-wave projection (independent of the port)
# ----------------------------------------------------------------------------------------------------
@lru_cache(maxsize=None)
def cg(j1, m1, j2, m2, j, m):
    """Clebsch-Gordan coefficient <j1 m1 j2 m2 | j m>, Condon-Shortley; arguments may be half-integer."""
    from sympy import Rational
    from sympy.physics.quantum.cg import CG

    def r(x):
        """x, an integer or half-integer, as an exact number of sympy."""
        return Rational(int(round(2 * x)), 2)

    return float(CG(r(j1), r(m1), r(j2), r(m2), r(j), r(m)).doit())


def ylm_phi0(l, m, x):
    """Y_lm(theta, phi=0) with x = cos(theta), Condon-Shortley phase."""
    am = abs(m)
    val = sqrt((2 * l + 1) / (4 * pi) * factorial(l - am) / factorial(l + am)) * lpmv(am, l, x)
    if m < 0:
        val = (-1)**am * val
    return val


_s0 = np.eye(2)
_sx = np.array([[0.0, 1.0], [1.0, 0.0]])
_sy = np.array([[0.0, -1.0j], [1.0j, 0.0]])
_sz = np.array([[1.0, 0.0], [0.0, -1.0]])
_SIG1 = [np.kron(s, _s0) for s in (_sx, _sy, _sz)]     # index of |m1 m2> : 2*i1 + i2, i = 0 for m = +1/2
_SIG2 = [np.kron(_s0, s) for s in (_sx, _sy, _sz)]


def spin_state(s, ms):
    """|s m_s> = sum <1/2 m1 1/2 m2 | s m_s> |m1>|m2> as a vector in the product basis."""
    v = np.zeros(4)
    for i1, m1 in enumerate((0.5, -0.5)):
        for i2, m2 in enumerate((0.5, -0.5)):
            if abs(m1 + m2 - ms) < 1e-9:
                v[2 * i1 + i2] = cg(0.5, m1, 0.5, m2, s, ms)
    return v


def _spin_ops(x):
    """Spin operators for p^ = e_z, p'^ = n' = (sin th, 0, cos th); arrays of shape (nx, 4, 4)."""
    st = np.sqrt(1.0 - x**2)
    nx = x.size

    def dot(sig, vec):
        """sigma . vec with vec = (vx, vy, vz), arrays over x."""
        return sum(v[:, None, None] * s[None] for v, s in zip(vec, sig))

    one, zero = np.ones(nx), np.zeros(nx)
    npv = (st, zero, x)
    ez = (zero, zero, one)
    s1n, s2n = dot(_SIG1, npv), dot(_SIG2, npv)
    s1z, s2z = dot(_SIG1, ez), dot(_SIG2, ez)
    ops = {}
    ops["C"] = np.broadcast_to(np.eye(4), (nx, 4, 4)).astype(complex)
    ops["S"] = np.broadcast_to(sum(a @ b for a, b in zip(_SIG1, _SIG2)), (nx, 4, 4)).astype(complex)
    ops["T1"] = s1n @ s2n                         # sigma1.n' sigma2.n'      (coefficient p'^2)
    ops["T2"] = s1z @ s2z                         # sigma1.z  sigma2.z       (coefficient p^2)
    ops["T3"] = s1n @ s2z + s1z @ s2n             # mixed                    (coefficient -p p')
    # i (sigma1+sigma2).(q x k) = i (sigma1+sigma2).(p' x p) = p p' i (sigma1+sigma2).(n' x e_z),
    # n' x e_z = (0, -sin th, 0)
    ops["LS"] = 1j * (-st)[:, None, None] * (_SIG1[1] + _SIG2[1])[None]
    return ops


KERNEL_NMAX = 12


@lru_cache(maxsize=None)
def angular_kernels(lp, l, s, j):
    """
    Legendre coefficients a[op][n] of the kernels K_op(x) = sum_n a_n P_n(x) with

      <p'(l's)j| O_op |p(ls)j> = int_{-1}^{1} dx K_op(x) f(p',p,x)

    for an operator f(p',p,x) O_op, O_op being one of the spin structures of _spin_ops.
    Derivation: average over m_j, put p^ = e_z (factor 4 pi), phi' integral = 2 pi:
      K(x) = 2 pi * 4 pi/(2j+1) * sqrt((2l+1)/(4 pi)) * sum_{m_j, m', m_s'}
             <l' m' s m_s'|j m_j> <l 0 s m_j|j m_j> Y_{l'm'}(theta,0) <s m_s'| O(n', e_z) |s m_j>.
    """
    xg, wg = leggauss(2 * KERNEL_NMAX + 4)
    ops = _spin_ops(xg)
    out = {}
    for name, O in ops.items():
        K = np.zeros(xg.size, dtype=complex)
        for mj in np.arange(-j, j + 1):
            if abs(mj) > s:
                continue
            c2 = cg(l, 0, s, mj, j, mj)
            if c2 == 0.0:
                continue
            ket = spin_state(s, mj)
            for msp in np.arange(-s, s + 1):
                mp = mj - msp
                if abs(mp) > lp:
                    continue
                c1 = cg(lp, mp, s, msp, j, mj)
                if c1 == 0.0:
                    continue
                bra = spin_state(s, msp)
                me = np.einsum("a,xab,b->x", bra, O, ket)
                K += c1 * c2 * ylm_phi0(lp, int(mp), xg) * me
        K *= 2 * pi * 4 * pi / (2 * j + 1) * sqrt((2 * l + 1) / (4 * pi))
        assert np.max(np.abs(K.imag)) < 1e-12, (name, lp, l, s, j)
        K = K.real
        from scipy.special import eval_legendre
        a = np.array([(2 * n + 1) / 2.0 * np.sum(wg * K * eval_legendre(n, xg)) for n in range(KERNEL_NMAX + 1)])
        rec = sum(a[n] * eval_legendre(n, xg) for n in range(KERNEL_NMAX + 1))
        assert np.max(np.abs(rec - K)) < 1e-11, (name, lp, l, s, j, np.max(np.abs(rec - K)))
        a[np.abs(a) < 1e-13] = 0.0
        out[name] = a
    return out


# ----------------------------------------------------------------------------------------------------
# channels
# ----------------------------------------------------------------------------------------------------
def channel_list(jmax=6):
    """Blocks (j, s, t, ncoup, l1, l2) allowed by (-1)^(l+s+t) = -1, in the order of the potential file."""
    blocks = []
    for j in range(jmax + 1):
        blocks.append((j, 0, (j + 1) % 2, 1, j, -1))                 # singlet, l = j
        if j == 0:
            blocks.append((0, 1, 1, 1, 1, -1))                       # 3P0
        else:
            blocks.append((j, 1, j % 2, 1, j, -1))                   # triplet, l = j
            blocks.append((j, 1, (j + 1) % 2, 2, j - 1, j + 1))      # coupled, l = j -+ 1
    return blocks


SPEC_L = "SPDFGHIKLMN"


def block_name(j, s, t, ncoup, l1, l2):
    """Spectroscopic name of a block, e.g. 3S1-3D1."""
    n = "%d%s%d" % (2 * s + 1, SPEC_L[l1], j)
    if ncoup == 2:
        n += "-%d%s%d" % (2 * s + 1, SPEC_L[l2], j)
    return n


def contact_terms(j, s, l_row, l_col):
    """Contact terms of the element (l_row, l_col) of the block (j, s): list of (name of the constant, power of p_row,
    power of p_col).  Sec. 2 of the paper:
      <3S1,p'|V|3D1,p> = C_e1 p^2 + D_e1 p^2 p'^2,   <3P2,p'|V|3F2,p> = D_e2 p^3 p'   (convention: see README)"""
    key = (j, s, l_row, l_col)
    T = {
        (0, 0, 0, 0): [("Ct_1S0", 0, 0), ("C_1S0", 2, 0), ("C_1S0", 0, 2), ("D_1S0", 2, 2)],
        (0, 1, 1, 1): [("C_3P0", 1, 1), ("D_3P0", 3, 1), ("D_3P0", 1, 3)],
        (1, 0, 1, 1): [("C_1P1", 1, 1), ("D_1P1", 3, 1), ("D_1P1", 1, 3)],
        (1, 1, 1, 1): [("C_3P1", 1, 1), ("D_3P1", 3, 1), ("D_3P1", 1, 3)],
        (1, 1, 0, 0): [("Ct_3S1", 0, 0), ("C_3S1", 2, 0), ("C_3S1", 0, 2), ("D_3S1", 2, 2)],
        (1, 1, 0, 2): [("C_e1", 0, 2), ("D_e1", 2, 2)],
        (1, 1, 2, 0): [("C_e1", 2, 0), ("D_e1", 2, 2)],
        (1, 1, 2, 2): [("D_3D1", 2, 2)],
        (2, 0, 2, 2): [("D_1D2", 2, 2)],
        (2, 1, 2, 2): [("D_3D2", 2, 2)],
        (2, 1, 1, 1): [("C_3P2", 1, 1), ("D_3P2", 3, 1), ("D_3P2", 1, 3)],
        (2, 1, 1, 3): [("D_e2", 1, 3)],
        (2, 1, 3, 1): [("D_e2", 3, 1)],
        (2, 1, 3, 3): [("E_3F2", 3, 3)],
        (3, 0, 3, 3): [("E_1F3", 3, 3)],
        (3, 1, 3, 3): [("E_3F3", 3, 3)],
        (3, 1, 2, 2): [("D_3D3", 2, 2)],
        (4, 1, 3, 3): [("E_3F4", 3, 3)],
    }
    return T.get(key, [])


YAML_NAME = {
    "Ct_1S0": "LO 1S0", "Ct_3S1": "LO 3S1", "C_1S0": "NLO 1S0", "C_3P0": "NLO 3P0", "C_1P1": "NLO 1P1",
    "C_3P1": "NLO 3P1", "C_3S1": "NLO 3S1", "C_e1": "NLO 3S1-3D1", "C_3P2": "NLO 3P2", "D_1S0": "N3LO 1S0",
    "D_3P0": "N3LO 3P0", "D_1P1": "N3LO 1P1", "D_3P1": "N3LO 3P1", "D_3S1": "N3LO 3S1", "D_3D1": "N3LO 3D1",
    "D_e1": "N3LO 3S1-3D1", "D_1D2": "N3LO 1D2", "D_3D2": "N3LO 3D2", "D_3P2": "N3LO 3P2",
    "D_e2": "N3LO 3P2-3F2", "D_3D3": "N3LO 3D3", "E_3F2": "N4LO+ 3F2", "E_1F3": "N4LO+ 1F3",
    "E_3F3": "N4LO+ 3F3", "E_3F4": "N4LO+ 3F4",
}


def np_lecs(lam):
    """The np contact constants of the cutoff lam under the names of this module."""
    y = read_lecs(lam)
    return {k: y[v] for k, v in YAML_NAME.items()}


# ----------------------------------------------------------------------------------------------------
# the potential
# ----------------------------------------------------------------------------------------------------
ISO_COEF = {  # (c1, c2): F = F[.,0] + c1 F[.,1] + c2 F[.,2]
    ("np", 0): (-3.0, -0.25),
    ("np", 1): (1.0, -0.25),
    ("pp", 1): (1.0, 0.25),
    ("nn", 1): (1.0, 0.25),
}
MT_NAME = {-1: "nn", 0: "np", 1: "pp"}


class SMS:
    """
    SMS N4LO+ potential.  lecs: dict of the np constants (default: port yaml); the 1S0 constants of
    pp and nn are passed as iso1s0 = {"pp": (Ct, C), "nn": (Ct, C)} (D_1S0 is common).
    Numerical settings: n_ang  Gauss-Legendre points of the integration over the momentum transfer
    (the angular integration, done in the variable q), n_spl points of the cubic spline of the scalar
    functions in q (0 = no spline, direct evaluation), n_mu, mu_f, n_j: spectral integration (port).
    """

    def __init__(self, lam, lecs=None, iso1s0=None, order=5, constants="paper", n_ang=96, n_spl=12000,
                 n_mu=128, mu_f=2.5, n_j=64, hbarc=HBARC, long_range=True, rel_factor=None):
        """lam: cutoff in MeV; the other arguments are described in the docstring of the class.  long_range = False:
        contact terms only; rel_factor: apply the factor (m/2)(1/E_p' + 1/E_p) (None: as the port does for the order)."""
        self.lam = int(lam)
        self.hbarc = hbarc
        self.n_ang = n_ang
        self.n_spl = n_spl
        self.order = order
        self.lr = LongRange(lam, order=order, constants=constants, n_mu=n_mu, mu_f=mu_f, n_j=n_j)
        if n_spl:
            self.lr.build_spline(n_spl)
        self.lecs = dict(np_lecs(lam)) if lecs is None else dict(lecs)
        self.iso1s0 = {} if iso1s0 is None else dict(iso1s0)
        self.long_range = long_range
        # factor (m/2)(1/E_p' + 1/E_p) on the long-range part: in the port for chiral order >= 3
        self.rel_factor = (order >= 3) if rel_factor is None else rel_factor
        self.unit = hbarc**3 * 1.0e-6          # GeV^-2 -> MeV fm^3
        self._xg, self._wg = leggauss(n_ang)

    # -- Legendre moments of the scalar functions ----------------------------------------------
    def moments(self, pr, pc=None, nmax=KERNEL_NMAX, chunk=4000):
        """
        M[n, op, iso, i, k] = 2pi-free moment  int_{-1}^{1} dx P_n(x) F[op,iso](q) * rel(p_i, p_k),
        q^2 = p_i^2 + p_k^2 - 2 p_i p_k x, for rows pr and columns pc (GeV).  The integration variable
        is q on [|p_i - p_k|, min(p_i + p_k, qmax)] with n_ang Gauss-Legendre points.
        """
        pr = np.asarray(pr, dtype=float)
        sym = pc is None or pc is pr
        pc = pr if sym else np.asarray(pc, dtype=float)
        A, B = np.meshgrid(pr, pc, indexing="ij")
        qlo = np.abs(A - B)
        qhi = np.minimum(A + B, self.lr.qmax())
        act = qhi > qlo
        if sym:                       # same nodes for (i,k) and (k,i): compute i <= k and mirror
            act &= np.triu(np.ones(A.shape, dtype=bool))
        M = np.zeros((nmax + 1, 4, 3) + A.shape)
        idx = np.argwhere(act)
        mN = self.lr.mN
        for i0 in range(0, idx.shape[0], chunk):
            ii, kk = idx[i0:i0 + chunk, 0], idx[i0:i0 + chunk, 1]
            a, b, lo, hi = A[ii, kk], B[ii, kk], qlo[ii, kk], qhi[ii, kk]
            half = 0.5 * (hi - lo)
            q = lo[:, None] + half[:, None] * (self._xg[None, :] + 1.0)          # (npair, n_ang)
            w = half[:, None] * self._wg[None, :] * q / (a * b)[:, None]         # dx = q dq/(p p')
            x = (a[:, None]**2 + b[:, None]**2 - q**2) / (2.0 * a * b)[:, None]
            x = np.clip(x, -1.0, 1.0)
            if self.n_spl:
                F = self.lr.ops_fast(q)                                          # (npair, n_ang, 4, 3)
            else:
                F = self.lr.ops(q.ravel()).reshape(q.shape + (4, 3))
            if self.rel_factor:
                rel = 0.5 * mN * (1.0 / np.sqrt(mN**2 + a**2) + 1.0 / np.sqrt(mN**2 + b**2))
                w = w * rel[:, None]
            Fw = (F * w[:, :, None, None]).reshape(a.size, self.n_ang, 12)
            res = np.empty((nmax + 1, a.size, 12))
            Pm, P = np.ones_like(x), x
            res[0] = Fw.sum(axis=1)
            res[1] = np.einsum("pkf,pk->pf", Fw, P)
            for n in range(1, nmax):
                Pn = ((2 * n + 1) * x * P - n * Pm) / (n + 1)
                res[n + 1] = np.einsum("pkf,pk->pf", Fw, Pn)
                Pm, P = P, Pn
            res = res.reshape(nmax + 1, a.size, 4, 3)
            M[:, :, :, ii, kk] = np.moveaxis(res, 1, -1)
            if sym:
                M[:, :, :, kk, ii] = np.moveaxis(res, 1, -1)
        return M

    # -- one element of a block ----------------------------------------------------------------
    def _long_element(self, M, pr, pc, lp, l, s, j, c1, c2):
        """<p_row (l' s) j | V_long | p_col (l s) j> in GeV^-2 from the moments."""
        K = angular_kernels(lp, l, s, j)
        A, B = np.meshgrid(pr, pc, indexing="ij")
        Fm = M[:, :, 0] + c1 * M[:, :, 1] + c2 * M[:, :, 2]          # (n, op, nr, nc)
        v = np.zeros(A.shape)
        # F[3] of LongRange is the coefficient of i S.(k x q) = -(1/2) i (sigma1+sigma2).(q x k)
        # (the port multiplies the spin-orbit functions of Eq. (3.6) by -2; see check_port.py (b))
        for name, op, fac in (("C", 0, 1.0), ("S", 1, 1.0), ("T1", 2, A**2), ("T2", 2, B**2),
                              ("T3", 2, -A * B), ("LS", 3, -0.5 * A * B)):
            a = K[name]
            nz = np.nonzero(a)[0]
            if nz.size == 0:
                continue
            v += fac * np.tensordot(a[nz], Fm[nz, op], axes=(0, 0))
        return v

    def _contact_element(self, pr, pc, j, s, lp, l, lecs):
        """Contact terms between the partial waves (lp, l) on the momenta pr and pc, with their regulator."""
        A, B = np.meshgrid(pr, pc, indexing="ij")
        v = np.zeros(A.shape)
        for name, a, b in contact_terms(j, s, lp, l):
            v += lecs[name] * A**a * B**b
        if v.any():
            v *= 1.0e4 / (2 * pi)**3 * np.exp(-(A**2 + B**2) / self.lr.cut**2)
        return v

    def contact_basis(self, block, p_row, p_col=None):
        """Contact part per unit constant: {name: matrix in MeV fm^3} (same layout as block())."""
        j, s, t, ncoup, l1, l2 = block
        pr = np.asarray(p_row, dtype=float) * self.hbarc * 1.0e-3
        pc = pr if p_col is None else np.asarray(p_col, dtype=float) * self.hbarc * 1.0e-3
        ls = [l1] if ncoup == 1 else [l1, l2]
        nr, nc = pr.size, pc.size
        names = sorted({n for lp in ls for l in ls for (n, a, b) in contact_terms(j, s, lp, l)})
        out = {}
        for name in names:
            unit = {n: (1.0 if n == name else 0.0) for n in names}
            V = np.zeros((ncoup * nr, ncoup * nc))
            for a, lp in enumerate(ls):
                for b, l in enumerate(ls):
                    V[a * nr:(a + 1) * nr, b * nc:(b + 1) * nc] = self._contact_element(pr, pc, j, s, lp, l, unit)
            out[name] = V * self.unit
        return out

    def lecs_for(self, mt):
        """Contact constants of the charge state mt: pp and nn take the 1S0 constants of their own pair."""
        lecs = dict(self.lecs)
        if mt != 0:
            ct, c = self.iso1s0[MT_NAME[mt]]
            lecs["Ct_1S0"], lecs["C_1S0"] = ct, c
        return lecs

    # -- blocks --------------------------------------------------------------------------------
    def block(self, block, mt, p_row, p_col=None, M=None, parts=False):
        """
        Matrix of one block in MeV fm^3 for momenta in fm^-1.  Coupled blocks: index (ic-1)*n + ip,
        V(row, col) = <p_row l_row | V | p_col l_col>, ic = 1 for l1 = j-1, 2 for l2 = j+1.
        M: precomputed moments (from self.moments, same momenta, GeV).  parts=True returns
        (long-range, contact) separately.
        """
        j, s, t, ncoup, l1, l2 = block
        sym = p_col is None
        pr = np.asarray(p_row, dtype=float) * self.hbarc * 1.0e-3
        pc = pr if sym else np.asarray(p_col, dtype=float) * self.hbarc * 1.0e-3
        if M is None:
            M = self.moments(pr, None if sym else pc)
        c1, c2 = ISO_COEF[(MT_NAME[mt], t)]
        lecs = self.lecs_for(mt)
        ls = [l1] if ncoup == 1 else [l1, l2]
        nr, nc = pr.size, pc.size
        VL = np.zeros((ncoup * nr, ncoup * nc))
        VC = np.zeros_like(VL)
        for a, lp in enumerate(ls):
            for b, l in enumerate(ls):
                if self.long_range:
                    VL[a * nr:(a + 1) * nr, b * nc:(b + 1) * nc] = self._long_element(M, pr, pc, lp, l, s, j, c1, c2)
                VC[a * nr:(a + 1) * nr, b * nc:(b + 1) * nc] = self._contact_element(pr, pc, j, s, lp, l, lecs)
        VL *= self.unit
        VC *= self.unit
        return (VL, VC) if parts else VL + VC


def radial_mesh(np1, np2, p1, p2, p3):
    """Mesh of testSuite/src/quadrature.f90 (routine radial_mesh): np1 points on (0,p2) with the
    hyperbolic map x -> (1+x)/(1/p1 - (1/p1 - 2/p2) x), np2 points on (p2,p3) linearly."""
    x, a = leggauss(np1)
    xx = 1.0 / p1 - (1.0 / p1 - 2.0 / p2) * x
    xp = (1.0 + x) / xx
    ap = (2.0 / p1 - 2.0 / p2) * a / xx**2
    if np2 > 0:
        x2, a2 = leggauss(np2)
        xp = np.concatenate([xp, 0.5 * (p3 + p2) + 0.5 * (p3 - p2) * x2])
        ap = np.concatenate([ap, 0.5 * (p3 - p2) * a2])
    return xp, ap
