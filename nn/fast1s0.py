"""
fast1s0.py -- 1S0 scattering with the contact constants as free parameters (used by fit_pp_nn.py).

The long-range part, the three contact monomials and (for pp) the cut-off Coulomb potential are
computed once on the mesh extended by each on-shell momentum; a change of the constants then costs one
linear solve per momentum.  Same equations as nnscatt.py (Vincent-Phatak matching for pp).
"""
from math import pi, log

import numpy as np
from scipy.special import digamma

import nnscatt
from nnscatt import (panel_mesh, kmatrix_onshell, khat, CutCoulomb, coulomb_FG, free_FG, alpha_prime,
                     mass_of, k_of_elab)
from smsnn import HBARC, ALPHA

BLK = (0, 0, 1, 1, 0, -1)
MT = {"nn": -1, "np": 0, "pp": 1}


class Fast1S0:
    def __init__(self, S, system, ks, coulomb=None, R=12.0, edges=None, npan=24, mass=None,
                 energy_dep_alpha=True, nr=3000):
        self.system = system
        self.mass = mass_of(system) if mass is None else mass
        self.coulomb = (system == "pp") if coulomb is None else coulomb
        if edges is None:
            if self.coulomb:
                edges = list(np.arange(0.0, 4.0001, 0.25)) + [5.0, 6.5, 9.0, 13.0, 20.0, 32.0, 48.0]
            else:
                edges = nnscatt.DEFAULT_EDGES
        self.p, self.w = panel_mesh(edges, npan)
        self.pmax = float(edges[-1])
        self.ks = np.asarray(ks, dtype=float)
        self.R = R
        mt = MT[system]
        # only the long-range part (parts=True, first entry) is taken from S.block; the 1S0 constants of
        # S are not used.  S.iso1s0 is restored at the end of the constructor.
        saved = dict(S.iso1s0)
        S.iso1s0.setdefault(system, (0.0, 0.0))
        cc = CutCoulomb(R, nr=nr) if self.coulomb else None
        p, N = self.p, self.p.size
        # mesh-mesh parts once, rows with the on-shell momentum for each k
        VLm = S.block(BLK, mt, p, parts=True)[0]
        Bm = S.contact_basis(BLK, p)
        VCm = cc(p, p, 0) if self.coulomb else None

        def extend(Mm, row, corner):
            M = np.empty((N + 1, N + 1))
            M[:N, :N] = Mm
            M[:N, N] = row
            M[N, :N] = row
            M[N, N] = corner
            return M

        self.items = []
        for k in self.ks:
            kk = np.array([k])
            VLr = S.block(BLK, mt, p, kk, parts=True)[0][:, 0]
            VLk = S.block(BLK, mt, kk, kk, parts=True)[0][0, 0]
            Br = S.contact_basis(BLK, p, kk)
            Bk = S.contact_basis(BLK, kk, kk)
            it = dict(k=k, VL=extend(VLm, VLr, VLk))
            for key, name in (("B0", "Ct_1S0"), ("B2", "C_1S0"), ("B4", "D_1S0")):
                it[key] = extend(Bm[name], Br[name][:, 0], Bk[name][0, 0])
            if self.coulomb:
                a = alpha_prime(k, self.mass) if energy_dep_alpha else ALPHA
                eta = self.mass * a / (2 * k * HBARC)
                it["VL"] += a * HBARC * extend(VCm, cc(p, kk, 0)[:, 0], cc(kk, kk, 0)[0, 0])
                it["eta"] = eta
                it["free"] = free_FG(0, k * R)
                it["coul"] = coulomb_FG(0, eta, k * R)
            self.items.append(it)
        S.iso1s0 = saved

    def khat(self, i, ct, c, d):
        """tan(delta) (pp: with respect to Coulomb functions) for the i-th momentum."""
        it = self.items[i]
        V = it["VL"] + ct * it["B0"] + c * it["B2"] + d * it["B4"]
        Kon = kmatrix_onshell(V, self.p, self.w, it["k"], self.mass, 1, self.pmax)
        Kh = khat(Kon, it["k"], self.mass)[0, 0]
        if not self.coulomb:
            return Kh
        F0, F0p, G0, G0p = it["free"]
        FC, FCp, GC, GCp = it["coul"]
        L = (F0p + G0p * Kh) / (F0 + G0 * Kh)
        return (L * FC - FCp) / (GCp - L * GC)

    def delta(self, i, ct, c, d):
        return np.degrees(np.arctan(self.khat(i, ct, c, d)))

    def ere_function(self, i, ct, c, d):
        it = self.items[i]
        k = it["k"]
        Kh = self.khat(i, ct, c, d)
        if not self.coulomb:
            return k / Kh
        eta = it["eta"]
        c2 = 2 * pi * eta / np.expm1(2 * pi * eta)
        h = digamma(1j * eta).real - log(eta)
        return c2 * k / Kh + 2 * k * eta * h

    def ere(self, ct, c, d, deg=3, sel=None):
        idx = range(len(self.items)) if sel is None else sel
        ks = np.array([self.items[i]["k"] for i in idx])
        y = np.array([self.ere_function(i, ct, c, d) for i in idx])
        co = np.polynomial.polynomial.polyfit(ks**2, y, deg)
        return -1.0 / co[0], 2.0 * co[1]
