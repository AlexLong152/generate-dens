"""Download the 4He one-nucleon density files (chiral SMS N4LO+ 450 MeV + N2LO 3NF) listed in the density index:
all SRG-evolved ones (lambda = 1.88 fm^-1, no back-transformation) and the bare ones up to OMEGAMAX.

  python -I download_4He.py INDEX.h5 OUTDIR [OMEGAMAX]
"""
import gzip, os, sys, urllib.request
import pandas as pd
BASES = ["https://juphoria-s3.fz-juelich.de/swift/v1/AUTH_bd11b0ed210848f59eb189f46faeb3a2/densitystore-beta/",
         "https://juphoria-s3.fz-juelich.de/swift/v1/AUTH_bd11b0ed210848f59eb189f46faeb3a2/densitystore/"]
idx, out = sys.argv[1], sys.argv[2]
omax = float(sys.argv[3]) if len(sys.argv) > 3 else 140.0
d = pd.read_hdf(idx, "densityfiles")
h = d[(d["Z"] == 2) & (d["N"] == 2) & (d["LambdaNN"] == 450) & (d["kind"] == "one") & (d["omega"] <= omax)]
rows = []
for _, r in h.iterrows():
    lam = float(r["lambdaSRGNN"])
    if lam not in (0.0, 1.88): continue
    name = "onebody-4He.%07.3fMeV-%06.2fdeg.srg%.2f.%s.h5" % (r["omega"], r["theta"], lam, r["hashname"][:16])
    rows.append((lam, r["omega"], r["theta"], r["hashname"], name))
with open(os.path.join(out, "files.txt"), "w") as f:
    for lam, om, th, hn, name in sorted(rows):
        f.write("%.2f %9.3f %7.2f %s %s\n" % (lam, om, th, hn, name))
        fn = os.path.join(out, name)
        if os.path.exists(fn): continue
        for b in BASES:
            try:
                req = urllib.request.Request(b + hn + ".gz", headers={"User-Agent": "python-urllib"})
                data = gzip.decompress(urllib.request.urlopen(req, timeout=30).read())
                open(fn, "wb").write(data); break
            except Exception as e:
                err = e
        else:
            print("failed", name, err)
print(len(rows), "entries,", len([x for x in os.listdir(out) if x.endswith(".h5")]), "files present")
