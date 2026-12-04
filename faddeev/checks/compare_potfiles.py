"""Compares two potential files (SPEC Sec. 3): meshes and all blocks.  Usage: python compare_potfiles.py FILE1 FILE2"""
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
print('files:', sys.argv[1], sys.argv[2])
print('points: %d %d,  max |p1 - p2| = %.3e fm^-1' % (pa.size, pb.size, np.max(np.abs(pa - pb)) if pa.size == pb.size else np.nan))
print('blocks: %d %d,  same headers: %s' % (len(ba), len(bb), sorted(ba) == sorted(bb)))
worst = (0.0, None)
for h in sorted(ba):
    if h in bb:
        d = np.max(np.abs(ba[h] - bb[h])) / np.max(np.abs(ba[h]))
        if d > worst[0]:
            worst = (d, h)
print('largest max|V1 - V2| / max|V1| over the blocks: %.3e in block (j s t mt ncoup l1 l2) = %s' % worst)
