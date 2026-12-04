"""Download 4He two-nucleon density files (chiral SMS N4LO+ 450 MeV + N2LO 3NF) listed in the density index.

  python -I download_4He_2N.py INDEX.h5 OUTDIR "LAMBDA OMEGA THETA" ["LAMBDA OMEGA THETA" ...]

LAMBDA: 0 (bare) or 1.88 (SRG-evolved, not transformed back).  All index rows of a point are taken (the bare points
are listed twice).  Appends to OUTDIR/files2N.txt: lambda omega theta hashname filename.
"""
import gzip, os, sys, urllib.request
import pandas as pd
BASES = ["https://juphoria-s3.fz-juelich.de/swift/v1/AUTH_bd11b0ed210848f59eb189f46faeb3a2/densitystore-beta/",
         "https://juphoria-s3.fz-juelich.de/swift/v1/AUTH_bd11b0ed210848f59eb189f46faeb3a2/densitystore/"]
idx, out = sys.argv[1], sys.argv[2]
d = pd.read_hdf(idx, "densityfiles")
h = d[(d["Z"] == 2) & (d["N"] == 2) & (d["LambdaNN"] == 450) & (d["kind"] == "two")]
lst = os.path.join(out, "files2N.txt")
known = set(l.split()[3] for l in open(lst)) if os.path.exists(lst) else set()
for spec in sys.argv[3:]:
    lam, om, th = (float(x) for x in spec.split())
    sel = h[(abs(h["lambdaSRGNN"] - lam) < 1e-6) & (abs(h["omega"] - om) < 2e-3) & (abs(h["theta"] - th) < 2e-2)]
    if len(sel) == 0: print("no index row for", spec)
    for _, r in sel.iterrows():
        hn = r["hashname"]
        name = "twobody-4He.%07.3fMeV-%06.2fdeg.srg%.2f.%s.h5" % (r["omega"], r["theta"], lam, hn[:16])
        fn = os.path.join(out, name)
        if not os.path.exists(fn):
            for b in BASES:
                try:
                    req = urllib.request.Request(b + hn + ".gz", headers={"User-Agent": "python-urllib"})
                    data = gzip.decompress(urllib.request.urlopen(req, timeout=120).read())
                    open(fn, "wb").write(data); break
                except Exception as e:
                    err = e
            else:
                print("failed", name, err); continue
        if hn not in known:
            open(lst, "a").write("%.2f %9.3f %7.2f %s %s\n" % (lam, r["omega"], r["theta"], hn, name)); known.add(hn)
        print(name, os.path.getsize(fn))
