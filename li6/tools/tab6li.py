"""6Li, n = 3: storage of the parentage tables and of the three-nucleon transformation, per model space."""
src = open('time6li.py').read().split("N3FULL, NP = 36, 22")[0]
exec(src)
d3 = jt_dims(3, 36); d4 = jt_dims(4, 14); d5 = jt_dims(5, 14); d6 = jt_dims(6, 14)
C_EIGH, GF = 4.31e-11, 550e9          # measured on this machine with the threaded library

def ablock(dprev, N, J2, T2):
    D = 0
    for (n1, j1, t1), v in dprev.items():
        if n1 > N or abs(t1 - T2) != 1:
            continue
        for l in range((N - n1) % 2, N - n1 + 1, 2):
            for j in (2 * l - 1, 2 * l + 1):
                if j >= 0 and abs(j1 - j) <= J2 <= j1 + j:
                    D += v
    return D

print(f"{'Nmax':>4} {'tables A=4':>11} {'A=5':>9} {'A=6':>9} {'total':>9} {'largest block':>14} {'peak memory (3 D^2)':>20} {'time tables':>12}")
for nmax in (6, 8, 10, 12):
    ntot = nmax + 2
    size, s3, dbig = [], 0, 0
    for A, dprev, dA in ((4, d3, d4), (5, d4, d5), (6, d5, d6)):
        b = 0
        for (N, J2, T2), v in dA.items():
            if N > ntot or (A == 6 and (J2, T2) != (2, 0)) or (A == 5 and T2 != 1) or (A == 4 and T2 > 2):
                continue
            if A == 6 and N % 2:
                continue
            D = ablock(dprev, N, J2, T2)
            b += 8 * D * v
        # cost: every block, also those without an antisymmetric state
        for N in range(ntot + 1):
            if A == 6 and N % 2:
                continue
            for J2 in (range(0, 2 * ntot + 5, 2) if A == 4 else range(1, 2 * ntot + 6, 2) if A == 5 else (2,)):
                for T2 in ((0, 2) if A == 4 else (1,) if A == 5 else (0,)):
                    D = ablock(dprev, N, J2, T2); s3 += D**3; dbig = max(dbig, D)
        size.append(b)
    print(f"{nmax:>4} {human(size[0]):>11} {human(size[1]):>9} {human(size[2]):>9} {human(sum(size)):>9} {dbig:>14} {human(24 * dbig * dbig):>20} {hms(3 * C_EIGH * s3):>12}")

print("\nthree-nucleon transformation, T3 = 3/2: rows N <= 20, columns up to the cut, plus H and T in the low space")
cuts = {(1, 0): 36, (1, 1): 33, (3, 1): 27, (3, 0): 26, (5, 0): 26, (5, 1): 25, (7, 1): 25, (7, 0): 24, (9, 0): 24, (9, 1): 23}
tot = 0
for (j, p), ncut in cuts.items():
    full = sum(v for (nq, jj, t), v in d3.items() if nq <= ncut and (jj, nq % 2, t) == (j, p, 3))
    low = sum(v for (nq, jj, t), v in d3.items() if nq <= 20 and (jj, nq % 2, t) == (j, p, 3))
    tot += 8 * (low * full + 2 * low * low)
print("  total", human(tot))
