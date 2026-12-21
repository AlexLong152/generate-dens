"""Interface to the reaction codes: a two-nucleon density table of rho2_table (namelist entry table) as an HDF5 file of the
downloaded form.

  python -I write_2N_h5.py TEMPLATE.h5 TABLE.bin OUT.h5 [exact]

TEMPLATE.h5: the downloaded file whose dump (tools/dump_2N.py) gave the layout of the table; all its groups and
datasets (index tables, kinematics, momenta, names) are copied, RHO is replaced by the table.
RHO is stored as in the template: float32 with the ZFP filter and the template's settings (the downloaded files use
fixed accuracy 1e-8, about 7 MB per file). With `exact`, or if the template has no ZFP filter: float64 with lossless
gzip (about 41 MB for 6Li).
TABLE.bin: int32 nchan, np, nidx; real64 omval, thetaval, qval, thetaqval; int32 qn(7, nchan); int32 idx(nchan, nchan);
real64 p(np), w(np); real64 rho(np [outgoing], np [incoming], nidx), column-major.
"""
import os
import sys
# only the filters that hdf5plugin registers: a ZFP plugin of a system HDF5 (default plugin path) can be linked to
# another HDF5 library and then fails on writing ("not a datatype").  The search path is pointed to a folder without
# plugins, before hdf5plugin is imported (it imports h5py).
os.environ["HDF5_PLUGIN_PATH"] = os.path.join(os.path.dirname(os.path.abspath(__file__)), "no-hdf5-plugins")
import numpy as np
import hdf5plugin  # noqa: F401  (registers the ZFP filter when it is imported)
import h5py
ZFP = 32013
tmpl, tab, out = sys.argv[1:4]
exact = len(sys.argv) > 4 and sys.argv[4] == "exact"
with open(tab, "rb") as f:
    nch, npp, nidx = (int(x) for x in np.fromfile(f, np.int32, 3))
    kin = np.fromfile(f, np.float64, 4)
    qn = np.fromfile(f, np.int32, 7 * nch).reshape(nch, 7)
    ri = np.fromfile(f, np.int32, nch * nch).reshape(nch, nch)
    p = np.fromfile(f, np.float64, npp)
    w = np.fromfile(f, np.float64, npp)
    rho = np.fromfile(f, np.float64, nidx * npp * npp).reshape(nidx, npp, npp)     # [index][incoming p, outgoing p]
with h5py.File(tmpl, "r") as hf, h5py.File(out, "w") as ho:
    gname = [k for k in hf.keys() if k.startswith("RHO")]
    assert len(gname) == 1
    gname = gname[0]
    frho = hf[gname]["RHO"][()]
    pl = hf[gname]["RHO"].id.get_create_plist()
    zfp = [pl.get_filter(i)[2] for i in range(pl.get_nfilters()) if pl.get_filter(i)[0] == ZFP]
    assert frho.shape == rho.shape and np.array_equal(hf["qn2Nchan"][()], qn) and np.array_equal(hf["rhoindx"][()], ri)
    assert np.abs(hf["p12p"][()] - p).max() < 1e-12 and abs(hf[gname]["qval"][()] - kin[2]) < 1e-12
    for k in hf.keys():
        if k != gname:
            hf.copy(k, ho)
    g = ho.create_group(gname)
    for k in hf[gname].keys():
        if k != "RHO":
            hf[gname].copy(k, g)
    if zfp and not exact:
        g.create_dataset("RHO", data=rho.astype(np.float32), chunks=hf[gname]["RHO"].chunks,
                         compression=ZFP, compression_opts=tuple(zfp[0]))
        how = "float32, ZFP as the template"
    else:
        g.create_dataset("RHO", data=rho, chunks=(256, npp, npp), compression="gzip", compression_opts=1, shuffle=True)
        how = "float64, gzip"
    back = g["RHO"][()]
    G = max(np.abs(frho).max(), np.abs(rho).max())
    print("%s: %d blocks, max |table - template| / largest value = %.3e" % (out, nidx, np.abs(rho - frho).max() / G))
    print("   RHO %s; max |stored - table| = %.2e (largest value %.3g)" % (how, np.abs(back - rho).max(), G))
print("   size %.0f MB (template %.1f MB)" % (os.path.getsize(out) / 1e6, os.path.getsize(tmpl) / 1e6))
