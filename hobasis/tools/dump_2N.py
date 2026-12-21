"""Interface to the downloaded two-nucleon density files (HDF5, ZFP): write one file as a plain binary for rho2_table.

  python -I dump_2N.py FILE.h5 OUT.bin

OUT.bin (stream): int32 nchan, np, nidx; real64 omval (fm^-1), thetaval (rad), qval (fm^-1), thetaqval;
int32 qn(7, nchan) = (l12, s12, j12, t12, mt12, m12, 2M) per channel; int32 idx(nchan, nchan) [outgoing, incoming]
(0: not stored), column-major; real64 p(np), w(np); real32 rho(np [outgoing], np [incoming], nidx), column-major.
"""
import sys
import numpy as np
import hdf5plugin  # noqa: F401  (registers the ZFP filter when it is imported)
import h5py
f = h5py.File(sys.argv[1], "r")
g = [f[k] for k in f.keys() if k.startswith("RHO")]
assert len(g) == 1
g = g[0]
qn = f["qn2Nchan"][()].astype(np.int32)              # (nchan, 7)
ri = f["rhoindx"][()].astype(np.int32)               # h5py order [incoming, outgoing]
rho = g["RHO"][()]                                   # h5py order [index][incoming p, outgoing p]
nch, npp, nidx = qn.shape[0], f["p12p"].shape[0], rho.shape[0]
assert ri.max() == nidx and rho.shape[1:] == (npp, npp)
with open(sys.argv[2], "wb") as o:
    np.array([nch, npp, nidx], np.int32).tofile(o)
    np.array([g["omval"][()], g["thetaval"][()], g["qval"][()], g["thetaqval"][()]], np.float64).tofile(o)
    qn.tofile(o)                                     # C order of (nchan, 7) = Fortran (7, nchan)
    ri.tofile(o)                                     # C order of [in, out] = Fortran (out, in)
    f["p12p"][()].astype(np.float64).tofile(o)
    f["p12w"][()].astype(np.float64).tofile(o)
    rho.astype(np.float32).tofile(o)                 # C order [idx][in][out] = Fortran (out, in, idx)
print("%s: %d channels, %d momenta, %d index pairs, omega %.6f fm^-1, theta %.6f rad, q %.6f fm^-1, thetaq %.6f"
      % (sys.argv[2], nch, npp, nidx, g["omval"][()], g["thetaval"][()], g["qval"][()], g["thetaqval"][()]))
