"""
check_port.py -- compares smsnn.py with the unmodified port (port/sms_chiral_potential.py).

(a) LongRange.ops (vectorised copy of the statements) against SMSChiralPotential._long_range_interaction
    on the port's 200-point grid.
(b) Kernels of the partial-wave projection (own derivation, basis of SPEC Sec. 2) against the formulas
    of the port (_partial_wave_decomp_C/S/T/LS) for a test function, j = 0..6: identifies which entry
    of the port's output is which matrix element and with which sign.
(c) Complete matrix elements of the port (get_chiral_potential, its own numerics: 64 angular points,
    200-point spline) against smsnn.SMS with the port's constants, np, N4LO+, a few momenta.

Run:  python3 check_port.py > logs/check_port.log
"""
import contextlib
import io
import sys
import time

import numpy as np
from math import pi

import smsnn
from smsnn import LongRange, SMS, angular_kernels, channel_list, block_name
from scipy.special import eval_legendre

np.set_printoptions(linewidth=160)
print("check_port.py   ", time.strftime("%Y-%m-%d %H:%M:%S"))

# ---------------------------------------------------------------------------------------------- (a)
print("\n(a) scalar functions of the long-range part: max |ops - port| / max |port| on the port grid")
for lam in (450, 500):
    for order in (0, 2 + 1, 5):
        if order == 3:
            continue        # the N3LO branch of the port refers to undefined names
        for const in ("port", "paper"):
            lr = LongRange(lam, order=order, constants=const)
            with contextlib.redirect_stdout(io.StringIO()):
                ref = lr.P._long_range_interaction(lr.sf)          # (200, 4, 4)
            mine = lr.ops(lr.P.q_grid)
            assert np.all(ref[:, :, 3] == 0.0)
            scale = np.max(np.abs(ref), axis=0)[:, :3]
            err = np.max(np.abs(mine - ref[:, :, :3]), axis=0)
            with np.errstate(invalid="ignore", divide="ignore"):
                rel = np.where(scale > 0, err / scale, 0.0)
            print("  Lambda=%d order=%d constants=%-5s  max rel. deviation %.2e   (nonzero functions: %d)"
                  % (lam, order, const, rel.max(), int((scale > 0).sum())))

# ---------------------------------------------------------------------------------------------- (b)
print("\n(b) projection kernels: port formulas / own kernels for a test function f(x) (should be +-1)")
m = smsnn.set_port_constants("port")
with contextlib.redirect_stdout(io.StringIO()):
    P = m.SMSChiralPotential(5, "np", 2)
xg, wg = P.leg_nodes, P.leg_weights
f = np.exp(0.7 * xg) * (1.0 + 0.3 * xg**2) + 0.2 * np.sin(3 * xg)
kk, pp = 0.37, 0.81          # first (row) and second (column) momentum of the port routines
names = ["l=j,s=0", "l=j,s=1", "l=l'=j+1", "l=l'=j-1", "port[4]", "port[5]"]
worst = 0.0
offsign = {}
for j in range(0, 7):
    P.ll_val, P.ll2_val = float(j * (j + 1)), float(2 * j + 1)
    P.j_mom, P.jmom_p1 = float(j), float(j + 1)
    pl = [P._legendre_polynomials(x, j) for x in xg]
    plp = [P._legendre_polynomials(x, j + 1) for x in xg]
    plm = [P._legendre_polynomials(x, j - 1) for x in xg if j >= 1]
    port = {}
    port["C"] = P._partial_wave_decomp_C(pl, plp, plm, j, f, f)[0]
    port["S"] = P._partial_wave_decomp_S(pl, plp, plm, j, f, f)[0]
    port["T"] = P._partial_wave_decomp_T(kk, pp, pl, plp, plm, j, f, f)[0]
    port["LS"] = P._partial_wave_decomp_LS(kk, pp, pl, plp, plm, j, f, f)[0]

    def own(lp, l, s, op):
        K = angular_kernels(lp, l, s, j)
        def integ(name):
            a = K[name]
            return sum(a[n] * np.sum(wg * f * eval_legendre(n, xg)) for n in range(len(a)))
        if op == "C":
            return integ("C")
        if op == "S":
            return integ("S")
        if op == "T":
            return kk**2 * integ("T1") + pp**2 * integ("T2") - kk * pp * integ("T3")
        if op == "LS":
            return -0.5 * kk * pp * integ("LS")      # port: operator i S.(k x q)

    if j == 0:
        elems = {0: (0, 0, 0), 2: (1, 1, 1)}
    else:
        elems = {0: (j, j, 0), 1: (j, j, 1), 2: (j + 1, j + 1, 1), 3: (j - 1, j - 1, 1)}
    for op in ("C", "S", "T", "LS"):
        line = "  j=%d %-2s " % (j, op)
        for idx, (lp, l, s) in elems.items():
            a, b = port[op][idx], own(lp, l, s, op)
            if abs(a) < 1e-13 and abs(b) < 1e-13:
                line += " %s: 0=0     " % names[idx]
            else:
                line += " %s: %+.12f" % (names[idx], a / b)
                worst = max(worst, abs(a / b - 1.0))
        if j >= 1:
            # off-diagonal: compare port[4], port[5] with own <j-1|V|j+1> and <j+1|V|j-1> (row, column)
            o_mp = own(j - 1, j + 1, 1, op)
            o_pm = own(j + 1, j - 1, 1, op)
            for idx in (4, 5):
                a = port[op][idx]
                if abs(a) < 1e-13 and abs(o_mp) < 1e-13 and abs(o_pm) < 1e-13:
                    line += " %s: 0=0" % names[idx]
                    continue
                r_mp, r_pm = a / o_mp, a / o_pm
                which = "<j-1|V|j+1>" if abs(abs(r_mp) - 1) < abs(abs(r_pm) - 1) else "<j+1|V|j-1>"
                r = r_mp if which == "<j-1|V|j+1>" else r_pm
                line += " %s/%s: %+.12f" % (names[idx], which, r)
                worst = max(worst, abs(abs(r) - 1.0))
                offsign[(j, op, idx)] = (which, int(np.sign(r)))
        print(line)
print("  largest deviation of |ratio| from 1: %.2e" % worst)
print("  off-diagonal identification (j, op, port index) -> (own element, sign):")
for k, v in sorted(offsign.items()):
    print("   ", k, v)

# ---------------------------------------------------------------------------------------------- (c)
print("\n(c) matrix elements: port.get_chiral_potential (np, N4LO+) against smsnn.SMS with the port's constants")
import port.constants as pc
from port.constants import hbar_c
nodes = np.array([0.15, 0.6, 1.3, 2.4, 4.0])
jmax = 6
for lam in (450, 500):
    m = smsnn.set_port_constants("port")
    with contextlib.redirect_stdout(io.StringIO()):
        P = m.SMSChiralPotential(5, "np", {450: 2, 500: 3}[lam])
        t0 = time.time()
        spec, cont = P.get_chiral_potential(nodes, jmax)
    print("  Lambda = %d: port call took %.1f s" % (lam, time.time() - t0))
    spec = spec * 2 / pi          # remove the port's factor pi/2 -> GeV^-2
    cont = cont * 2 / pi
    S = SMS(lam, constants="port", hbarc=hbar_c)
    unit = S.unit
    lecs = S.lecs
    n = nodes.size
    worstL = worstC = 0.0
    for blk in channel_list(jmax):
        j, s, t, ncoup, l1, l2 = blk
        VL, VC = S.block(blk, 0, nodes, parts=True)
        VL, VC = VL / unit, VC / unit
        if ncoup == 1:
            if s == 0:
                idx = 0
            elif j == 0:
                idx = 5            # 3P0 = "l = j+1" element
            else:
                idx = 1
            ref = spec[j, idx]
            sc = np.max(np.abs(ref))
            dL = np.max(np.abs(VL - ref)) / sc
            line = "   %-9s long: %.2e" % (block_name(*blk), dL)
        else:
            refmm, refpp = spec[j, 2], spec[j, 5]
            refmp, refpm = spec[j, 3], spec[j, 4]
            mm, mp_, pm, pp_ = VL[:n, :n], VL[:n, n:], VL[n:, :n], VL[n:, n:]
            dL = max(np.max(np.abs(mm - refmm)) / np.max(np.abs(refmm)),
                     np.max(np.abs(pp_ - refpp)) / np.max(np.abs(refpp)))
            # sign of the off-diagonal elements relative to the port's internal arrays
            sg = np.sign(np.sum(mp_ * refmp))
            dO = max(np.max(np.abs(mp_ - sg * refmp)), np.max(np.abs(pm - sg * refpm))) / np.max(np.abs(refmp))
            line = "   %-9s long: diag %.2e  off-diag %.2e with sign(own/port spec[3],spec[4]) = %+d" % (
                block_name(*blk), dL, dO, sg)
            dL = max(dL, dO)
        worstL = max(worstL, dL)
        print(line)
    print("  Lambda = %d: largest relative deviation of the long-range part (max norm per block): %.2e" % (lam, worstL))
    # contact part: check the monomials of the port (contact_operators) against contact_terms via the yaml constants
    # 1S0: port cont[0, 0:3] with (Ct, C, D)
    reg_ok = []
    blk = (0, 0, 1, 1, 0, -1)
    VC = S.block(blk, 0, nodes, parts=True)[1] / unit
    ref = lecs["Ct_1S0"] * cont[0, 0] + lecs["C_1S0"] * cont[0, 1] + lecs["D_1S0"] * cont[0, 2]
    reg_ok.append(np.max(np.abs(VC - ref)) / np.max(np.abs(ref)))
    blk = (0, 1, 1, 1, 1, -1)
    VC = S.block(blk, 0, nodes, parts=True)[1] / unit
    ref = lecs["C_3P0"] * cont[0, 3] + lecs["D_3P0"] * cont[0, 4]
    reg_ok.append(np.max(np.abs(VC - ref)) / np.max(np.abs(ref)))
    blk = (1, 1, 0, 2, 0, 2)
    VC = S.block(blk, 0, nodes, parts=True)[1] / unit
    c = cont[1]
    ref = np.block([[lecs["Ct_3S1"] * c[4] + lecs["C_3S1"] * c[5] + lecs["D_3S1"] * c[6],
                     lecs["C_e1"] * c[7] + lecs["D_e1"] * c[8]],
                    [lecs["C_e1"] * c[9] + lecs["D_e1"] * c[10], lecs["D_3D1"] * c[11]]])
    reg_ok.append(np.max(np.abs(VC - ref)) / np.max(np.abs(ref)))
    blk = (2, 1, 1, 2, 1, 3)
    VC = S.block(blk, 0, nodes, parts=True)[1] / unit
    c = cont[2]
    ref = np.block([[lecs["C_3P2"] * c[2] + lecs["D_3P2"] * c[3], lecs["D_e2"] * c[4]],
                    [lecs["D_e2"] * c[5], lecs["E_3F2"] * c[6]]])
    reg_ok.append(np.max(np.abs(VC - ref)) / np.max(np.abs(ref)))
    print("  contact part 1S0, 3P0, 3S1-3D1, 3P2-3F2 (port monomials x yaml constants, no sign change): ",
          " ".join("%.1e" % r for r in reg_ok))
print("done", time.strftime("%H:%M:%S"))
