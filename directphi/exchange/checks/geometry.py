"""P_34 as a linear map of the mass-scaled Jacobi vectors (u, v, w): from particle positions, from IDEA.md
((u+v) fixed, (u-v, w) reflected), and from the route of xexch (45-degree rotation of (v, w) to (t, z), reflection
of (u, t) with cos theta = 1/3, rotation back).  Prints the largest differences (should be ~1e-16)."""
import numpy as np

rng = np.random.default_rng(1)
r = rng.normal(size=(6, 3))


def jac(r):
    R12, R56 = (r[0] + r[1]) / 2, (r[4] + r[5]) / 2
    u, v = r[2] - R12, r[3] - R56
    w = (r[0] + r[1] + r[2]) / 3 - (r[3] + r[4] + r[5]) / 3
    t = r[3] - (r[0] + r[1] + r[2]) / 3
    z = (r[0] + r[1] + r[2] + r[3]) / 4 - R56
    # mass-scaled: sqrt(reduced mass): u, v 2/3; w 3/2; t 3/4; z 4*2/6 = 4/3
    return (np.sqrt(2 / 3) * u, np.sqrt(2 / 3) * v, np.sqrt(3 / 2) * w, np.sqrt(3 / 4) * t, np.sqrt(4 / 3) * z)


def uvw(r):
    return np.array(jac(r)[:3])          # (3 vectors, 3 components)


rs = r.copy(); rs[[2, 3]] = rs[[3, 2]]
X0, X1 = uvw(r), uvw(rs)
# M from many random configurations (least squares): X1 = M X0
A0 = []; A1 = []
for k in range(10):
    rr = rng.normal(size=(6, 3)); r2 = rr.copy(); r2[[2, 3]] = r2[[3, 2]]
    A0.append(uvw(rr)); A1.append(uvw(r2))
A0 = np.concatenate(A0, axis=1); A1 = np.concatenate(A1, axis=1)
M = A1 @ np.linalg.pinv(A0)
print('M from positions:\n', np.round(M, 12))
# IDEA: s = (u + v)/sqrt2, x = (u - v)/sqrt2, (x, w) -> D (x, w)
C = np.array([[1, 1, 0], [1, -1, 0], [0, 0, np.sqrt(2)]]) / np.sqrt(2)      # (u, v, w) -> (s, x, w)
D = np.array([[-1 / 3, -2 * np.sqrt(2) / 3], [-2 * np.sqrt(2) / 3, 1 / 3]])
Mi = C.T @ np.block([[np.eye(1), np.zeros((1, 2))], [np.zeros((2, 1)), D]]) @ C
print('IDEA.md route against positions:', np.abs(Mi - M).max())
# xexch: (u, v, w) -> (u, t, z), t = (v - w)/sqrt2, z = (v + w)/sqrt2 ; (u, t) -> F (u, t), F = reflection cos = 1/3
Rb = np.array([[1, 0, 0], [0, 1, -1], [0, 1, 1]]) / np.array([[1], [np.sqrt(2)], [np.sqrt(2)]])
c, s = 1 / 3, np.sqrt(8) / 3
F = np.array([[c, s], [s, -c]])
Mx = Rb.T @ np.block([[F, np.zeros((2, 1))], [np.zeros((1, 2)), np.eye(1)]]) @ Rb
print('xexch route against positions:   ', np.abs(Mx - M).max())
u, v, w, t, z = jac(r)
print('t, z from (v, w) rotated by 45 degrees:', np.abs(t - (v - w) / np.sqrt(2)).max(), np.abs(z - (v + w) / np.sqrt(2)).max())
