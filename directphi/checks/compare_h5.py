"""compare_h5.py A.h5 B.h5: every numeric dataset of two HDF5 files compared.  Printed per dataset with a
difference: largest |A - B| and largest |A|; at the end the largest difference relative to the largest element of
the dataset where it occurs, and the correlation of the largest dataset."""
import sys
import numpy as np
try:
    import hdf5plugin  # noqa: F401
except ImportError:
    pass
import h5py

a, b = h5py.File(sys.argv[1], "r"), h5py.File(sys.argv[2], "r")
names = []
a.visititems(lambda n, o: names.append(n) if isinstance(o, h5py.Dataset) else None)
worst = 0.0; big = None
for n in names:
    x = a[n][()]
    if n not in b:
        print(f"{n}: only in A"); continue
    y = b[n][()]
    if np.shape(x) != np.shape(y):
        print(f"{n}: shapes {np.shape(x)} {np.shape(y)}"); continue
    if not np.issubdtype(np.asarray(x).dtype, np.number):
        continue
    x = np.asarray(x, dtype=complex if np.iscomplexobj(x) else float); y = np.asarray(y, dtype=x.dtype)
    d = abs(x - y).max() if x.size else 0.0; m = abs(x).max() if x.size else 0.0
    if d > 0:
        print(f"{n}: shape {x.shape}, largest |A - B| = {d:.3e}, largest |A| = {m:.3e}, ratio {d / m if m else 0:.2e}")
        worst = max(worst, d / m if m else 0.0)
    if big is None or x.size > big[0].size:
        big = (x, y, n)
print(f"datasets: {len(names)}; largest relative difference {worst:.2e}")
x, y, n = big
print(f"largest dataset {n} ({x.size} numbers): correlation {abs(np.vdot(x, y)) / np.sqrt(np.vdot(x, x).real * np.vdot(y, y).real):.12f}, "
      f"fit B = c A: c = {(np.vdot(x, y) / np.vdot(x, x)).real:.8f}")
