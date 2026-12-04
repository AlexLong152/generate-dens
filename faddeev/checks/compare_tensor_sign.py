"""Sign and size of the off-diagonal (l = j - 1, l' = j + 1) elements of two potential files (SPEC Sec. 3) at low
momenta, where the one-pion exchange dominates.  Usage: python compare_tensor_sign.py FILE1 FILE2"""
import struct
import sys

import numpy as np


def read(fn):
    with open(fn, 'rb') as f:
        n, = struct.unpack('<i', f.read(4))
        p = np.frombuffer(f.read(8 * n), '<f8')
        nb, = struct.unpack('<i', f.read(4))
        blocks = {}
        for _ in range(nb):
            h = struct.unpack('<7i', f.read(28))
            m = h[4] * n
            blocks[h] = np.frombuffer(f.read(8 * m * m), '<f8').reshape((m, m), order='F')
    return p, blocks


pa, ba = read(sys.argv[1])
pb, bb = read(sys.argv[2])
print('files:', sys.argv[1], sys.argv[2], ' meshes equal:', np.allclose(pa, pb))
n = pa.size
ia = [np.argmin(abs(pa - x)) for x in (0.3, 0.7, 1.2)]
for h in sorted(ba):
    if h[4] != 2 or h[3] != 0 or h not in bb:
        continue
    print('block j s t mt ncoup l1 l2 =', h)
    for i in ia:
        for k in ia:
            print('   p = %.3f  p\' = %.3f   V(l1, l2): %12.5e  %12.5e    V(l1, l1): %12.5e  %12.5e'
                  % (pa[i], pa[k], ba[h][i, n + k], bb[h][i, n + k], ba[h][i, k], bb[h][i, k]))
