"""Reader for the two files of INTERFACE.md (OUT_states.bin, OUT_rho3.bin), with two checks:
trace of the density, and the kinetic energy  <T> = binom(A,3) * 3/(A(A-2)) * sum rho(a',a) <a'|T3|a>,
T3 = hbar omega x^2 of the pair (1,2) between antisymmetric states (x = p12 b sqrt(2)).

  read_rho3.py PREFIX        reads PREFIX_states.bin and PREFIX_rho3.bin
"""
import sys
import numpy as np


def read_states(fn):
    """Reads the states file of rho3_export: oscillator parameters and, per channel, the states in the jj basis."""
    with open(fn, "rb") as f:
        magic, version, kind, nchan = np.fromfile(f, "<i4", 4)
        assert magic == 31415 and kind == 1
        omega, hb2m, b, lam = np.fromfile(f, "<f8", 4)
        omega_d, b_d = np.fromfile(f, "<f8", 2) if version >= 2 else (omega, b)   # omega and b of the density
        chans = []
        for _ in range(nchan):
            twoJ, par, twoT, nst, dj, nfull, isrg = np.fromfile(f, "<i4", 7)
            lab = np.fromfile(f, "<i4", 8 * dj).reshape(8, dj)          # n1 l1 s j1 t n2 l2 twoI
            occ = np.fromfile(f, "<f8", nst)
            c = np.fromfile(f, "<f8", dj * nst).reshape(nst, dj).T      # c[jj state, state]
            chans.append(dict(twoJ=twoJ, par=par, twoT=twoT, nst=nst, dj=dj, nfull=nfull, isrg=isrg, lab=lab, occ=occ, c=c))
        assert f.read(1) == b""
    return dict(omega=omega, hb2m=hb2m, b=b, lam=lam, omega_density=omega_d, b_density=b_d, chans=chans)


def read_rho(fn):
    """Reads a file of rho_3: header, channels and blocks."""
    with open(fn, "rb") as f:
        magic, _, A, nact, twoJ, par, twoT, twoMT, ntot, nchan, nblk = np.fromfile(f, "<i4", 11)
        assert magic == 27182
        omega, energy, binom = np.fromfile(f, "<f8", 3)
        chans = [tuple(np.fromfile(f, "<i4", 4)) for _ in range(nchan)]  # twoJ par twoT nst
        blocks = []
        for _ in range(nblk):
            cb, ck, mta = np.fromfile(f, "<i4", 3)
            nb, nk = chans[cb - 1][3], chans[ck - 1][3]
            m = np.fromfile(f, "<f8", nb * nk).reshape(nk, nb).T         # m[a', a]
            blocks.append((cb, ck, mta, m))
        assert f.read(1) == b""
    return dict(A=A, nact=nact, twoJ=twoJ, par=par, twoT=twoT, twoMT=twoMT, ntot=ntot, omega=omega, energy=energy,
                binom=binom, chans=chans, blocks=blocks)


def pair_kinetic(ch, omega):
    """matrix <a'| hbar omega x^2 |a> between the states of a channel"""
    lab, c = ch["lab"], ch["c"]
    n1, l1 = lab[0], lab[1]
    pos = {tuple(lab[:, g]): g for g in range(ch["dj"])}
    t = (c * (omega * (2 * n1 + l1 + 1.5))[:, None]).T @ c
    up = np.array([pos.get((n1[g] + 1,) + tuple(lab[1:, g]), -1) for g in range(ch["dj"])])
    ok = up >= 0
    off = -omega * np.sqrt((n1[ok] + 1) * (n1[ok] + l1[ok] + 1.5))
    x = (c[ok] * off[:, None]).T @ c[up[ok]]
    return t + x + x.T


if __name__ == "__main__":
    st = read_states(sys.argv[1] + "_states.bin")
    rh = read_rho(sys.argv[1] + "_rho3.bin")
    A = int(rh["A"])
    print(f"A = {A}, J = {rh['twoJ']}/2, parity {'+-'[rh['par']]}, T = {rh['twoT']}/2, MT = {rh['twoMT']}/2, N <= {rh['ntot']}, "
          f"E = {rh['energy']:.6f} MeV, binomial {rh['binom']:.0f}")
    print(f"omega = {st['omega']} MeV, b = {st['b']:.6f} fm, lambda = {st['lam']} fm^-1, {len(st['chans'])} channels, "
          f"{sum(c['nst'] for c in st['chans'])} states, {len(rh['blocks'])} density blocks")
    for i, c in enumerate(st["chans"]):
        assert (c["twoJ"], c["par"], c["twoT"], c["nst"]) == rh["chans"][i]
    trace = sum(np.trace(m) for cb, ck, _, m in rh["blocks"] if cb == ck)
    tk = {}
    ekin = 0.0
    for cb, ck, _, m in rh["blocks"]:
        if cb != ck:
            continue
        if cb not in tk:
            tk[cb] = pair_kinetic(st["chans"][cb - 1], st["omega"])
        ekin += np.sum(m * tk[cb])
    fac = rh["binom"] * 3.0 / (A * (A - 2.0))
    print(f"trace = {trace:.12f}")
    print(f"<T> of the states written (transformation undone) = {fac * ekin:.6f} MeV")
