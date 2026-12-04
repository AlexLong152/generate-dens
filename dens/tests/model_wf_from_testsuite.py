# Convert the model wave function written by the test suite of inductiveN (output/Phi_<nuc>.bin) to the wave-function format of
# ../SPEC.md Sec. 4 (T = 1/2 only), to test he3dens against the test suite.
import sys, numpy as np
src, dst, twoMT = sys.argv[1], sys.argv[2], int(sys.argv[3])
with open(src, 'rb') as f:
    na2, npp, nang, npt, nc2, na3 = np.fromfile(f, '<i4', 6)
    pg = np.fromfile(f, '<f8', npp); wpg = np.fromfile(f, '<f8', npp)
    np.fromfile(f, '<f8', 3 * nang); np.fromfile(f, '<f8', nang)
    c2l, c2s, c2j, c2t = (np.fromfile(f, '<i4', nc2) for _ in range(4))
    a2c, a2m, a2mt = (np.fromfile(f, '<i4', na2) for _ in range(3))
    a3c, a3l, a3j = (np.fromfile(f, '<i4', na3) for _ in range(3))
    f.seek(16 * na2 * npp * npt * 4, 1)
    psi3 = np.fromfile(f, '<f8', na3 * npp * npp).reshape((na3, npp, npp), order='F')      # (alpha_3, p12, p3)
ic = a3c - 1
with open(dst, 'wb') as f:
    np.array([twoMT, npp, npp, na3], '<i4').tofile(f)
    np.zeros(4).tofile(f)
    for a in (pg, wpg, pg, wpg): a.astype('<f8').tofile(f)
    for a in (c2l[ic], c2s[ic], c2j[ic], c2t[ic], a3l, a3j, np.ones(na3, int)): np.asarray(a, '<i4').tofile(f)
    np.transpose(psi3, (1, 2, 0)).astype('<f8').tofile(f.__class__ and f) if False else f.write(np.asfortranarray(np.transpose(psi3, (1, 2, 0))).tobytes(order='F'))
nrm = np.einsum('kij,i,j->', psi3**2, wpg * pg**2, wpg * pg**2)
print('channels', na3, ' mesh', npp, ' norm', nrm)
