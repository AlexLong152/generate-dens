"""Interface to the reaction codes: a two-nucleon density table of rho2_ind (namelist entry table) as an HDF5 file of the
downloaded form.

  python -I write_2N_h5.py TEMPLATE.h5 TABLE.bin OUT.h5

TEMPLATE.h5: the downloaded file whose dump (tools/dump_2N.py) gave the layout of the table; all its groups and
datasets (index tables, kinematics, momenta, names) are copied, RHO is replaced by the table (float64, lossless gzip).
TABLE.bin: int32 nchan, np, nidx; real64 omval, thetaval, qval, thetaqval; int32 qn(7, nchan); int32 idx(nchan, nchan);
real64 p(np), w(np); real64 rho(np [outgoing], np [incoming], nidx), column-major.
"""
import os, sys
import numpy as np, hdf5plugin, h5py
tmpl, tab, out = sys.argv[1:4]
with open(tab, "rb") as f:
    nch, npp, nidx = (int(x) for x in np.fromfile(f, np.int32, 3))
    kin = np.fromfile(f, np.float64, 4)
    qn = np.fromfile(f, np.int32, 7 * nch).reshape(nch, 7)
    ri = np.fromfile(f, np.int32, nch * nch).reshape(nch, nch)
    p = np.fromfile(f, np.float64, npp); w = np.fromfile(f, np.float64, npp)
    rho = np.fromfile(f, np.float64, nidx * npp * npp).reshape(nidx, npp, npp)     # [index][incoming p, outgoing p]
with h5py.File(tmpl, "r") as hf, h5py.File(out, "w") as ho:
    gname = [k for k in hf.keys() if k.startswith("RHO")]
    assert len(gname) == 1
    gname = gname[0]
    frho = hf[gname]["RHO"][()]
    assert frho.shape == rho.shape and np.array_equal(hf["qn2Nchan"][()], qn) and np.array_equal(hf["rhoindx"][()], ri)
    assert np.abs(hf["p12p"][()] - p).max() < 1e-12 and abs(hf[gname]["qval"][()] - kin[2]) < 1e-12
    for k in hf.keys():
        if k != gname: hf.copy(k, ho)
    g = ho.create_group(gname)
    for k in hf[gname].keys():
        if k != "RHO": hf[gname].copy(k, g)
    g.create_dataset("RHO", data=rho, chunks=(256, npp, npp), compression="gzip", compression_opts=1, shuffle=True)
    G = max(np.abs(frho).max(), np.abs(rho).max())
    print("%s: %d blocks, max |table - template| / largest value = %.3e, size %.0f MB"
          % (out, nidx, np.abs(rho - frho).max() / G, 0))
print("   size %.0f MB (template %.1f MB)" % (os.path.getsize(out) / 1e6, os.path.getsize(tmpl) / 1e6))
