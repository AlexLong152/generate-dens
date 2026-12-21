#!/usr/bin/env python3
"""File a generated density, a Phi file or a result in the directory trees of the downloaded densities and of the
stored results, under the naming convention of the downloaded files.  Copies; never overwrites; every file is recorded
in GENERATED.md at the top of the nucleus directory.

Density in the layout of the downloaded files (denshash = sha256 of the file):

    file_generated.py density SRC NUC KIND ENERGY ANGLE LAMBDA SRG NTOTMAX OMEGAH VARIANT [--note TEXT]
    -> DENSITIES_ROOT/densities-NUC/{1N,2N,3N}densities/<E>MeV/[<theta>deg/]generated-VARIANT/
       KIND-NUC.EEEMeV-TTTdeg.dens-generated-VARIANT-chiralsmsN4LO+3nfN2LO-lambdaLLL-lambdaSRGx.xxxsetNtotmaxNNomegaHWW.denshash=SHA.v2.0.h5
       ('generated-VARIANT-' is the only difference to the name of a downloaded file; it marks every result as well)

    KIND = onebody | twobody | threebody; ENERGY, ANGLE = the rounded values of the file name; SRG in fm^-1 (0 = bare);
    NTOTMAX, OMEGAH = 0 for a calculation without oscillator basis; VARIANT = how it was generated (classic, inductive,
    evolved, back3N, ...).  The angle directory is used when <E>MeV/<theta>deg already exists, or with --angledir.
    --ext EXT replaces 'v2.0.h5' for a file that is not in the layout of the downloaded files (e.g. rho3.bin).

File in another format (name kept):

    file_generated.py raw SRC NUC N VARIANT [--subdir 60MeV] [--note TEXT]
    -> DENSITIES_ROOT/densities-NUC/<N>Ndensities/[SUBDIR/]generated-VARIANT/<name of SRC>      (VARIANT 'store' = store format)
    file_generated.py phi SRC NUC [--subdir 132MeV/60deg] [--note TEXT]
    -> DENSITIES_ROOT/densities-NUC/Phi/[SUBDIR/]<name of SRC>

Result of a reaction code (name kept unless --name: the output name is built from the name of the density file):

    file_generated.py result SRC NUC NBOD ENERGY SUBDIR [--log LOG --input IN] [--name NAME] [--kernel REV]
                      [--root COMPTON-RESULTS-FROM-DENSITIES] [--parent DIR] [--note TEXT]
    -> RESULTS_ROOT/ROOT/results-NUC/<NBOD>bod/<E>MeV/SUBDIR/<name of SRC>
       (--parent DIR: DIR/SUBDIR instead, for the result trees of the pion codes, whose levels differ per nucleus:
        DIR = the existing directory of the stored results of that kind, relative to RESULTS_ROOT/ROOT/results-NUC)

    With --log (standard output of the run) and --input (its input file) the filed file has the layout of the stored
    results, i.e. of run.twobodyvia2Ndensity: output of the code, log, 'Production date', 'Real Time used', input file.

    Kernel revision: a result of a kernel other than the original one ends in '.kernel=REV.dat' (REV = the newest
    entry of KERNEL.md in the kernel folder, e.g. 2026-12; 'dev' = built from uncommitted sources).  The label is taken
    from the line 'Kernel revision: REV' of the log, or from --kernel for a run of a binary that did not print it.

SUBDIR for results: generated-VARIANT for results from generated densities, kernel-REV for results of kernel revision
REV on downloaded densities.  Results never go to the directory of the stored results itself.

Environment: DENSITIES_ROOT = the folder that holds densities-NUC/ (default: the folder that contains this
repository); RESULTS_ROOT = the folder that holds ROOT/results-NUC/ (default: ~/Dropbox).
"""
import argparse
import datetime
import hashlib
import os
import re
import shutil
import socket
import sys
import tempfile

DENS_ROOT = os.environ.get("DENSITIES_ROOT") or os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
RESULT_ROOT = os.environ.get("RESULTS_ROOT") or os.path.expanduser("~/Dropbox")
FORCE_NAME = "chiralsmsN4LO+3nfN2LO"
NDIR = {"onebody": "1Ndensities", "twobody": "2Ndensities", "threebody": "3Ndensities"}


def sha256(path):
    """sha256 of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def read_text(path):
    """Content of a text file."""
    with open(path) as f:
        return f.read()


def density_name(kind, nuc, energy, angle, lam, srg, ntotmax, omegah, variant, sha, ext="v2.0.h5"):
    """Name of a downloaded file with 'generated-VARIANT-' after 'dens-'.  The reaction-code tools build the name of a
    result from the name of the density (runfolderTwobody.generate2BodOutputName), so the mark is in every result too;
    the parsers of tools/package/readDensity.py read the name unchanged."""
    for bad in ("lambda", "MeV", "deg", "body", "omegaH", "Ntotmax", "denshash", ".", "/"):
        if bad in variant:
            sys.exit(f"variant '{variant}' contains '{bad}', which the name parsers of readDensity.py split on")
    return (f"{kind}-{nuc}.{energy:03d}MeV-{angle:03d}deg.dens-generated-{variant}-{FORCE_NAME}-lambda{lam}-"
            f"lambdaSRG{srg:.3f}setNtotmax{ntotmax:02d}omegaH{omegah:02d}.denshash={sha}.{ext}")


def kernel_name(name, kernel, log):
    """Name of a result with the revision of the kernel that wrote it: '....kernel=REV.dat'; no label = the original
    kernel.  A kernel with a revision prints 'Kernel revision: REV' in its log; that line and --kernel must agree, and
    a log with the line needs no --kernel."""
    m = re.search(r"^\s*Kernel revision:\s*(\S+)", read_text(log), re.M) if log else None
    logged = m.group(1) if m else None
    if kernel and logged and kernel != logged:
        sys.exit(f"--kernel {kernel}, but the log says 'Kernel revision: {logged}'")
    kernel = kernel or logged or "original"
    if kernel == "dev":
        sys.exit("kernel revision 'dev' (built from uncommitted sources): such a result is not filed. "
                 "Commit, rebuild, rerun.")
    if not re.fullmatch(r"[A-Za-z0-9-]+", kernel):
        sys.exit(f"kernel revision '{kernel}': letters, digits and '-' only")
    m = re.search(r"\.kernel=([A-Za-z0-9-]+)\.dat$", name)
    if m:
        if m.group(1) != kernel:
            sys.exit(f"{name} is labelled kernel={m.group(1)}, the kernel is {kernel}")
        return name
    if kernel == "original":
        return name
    if not name.endswith(".dat"):
        sys.exit(f"{name}: a result name ends in .dat")
    return f"{name[:-4]}.kernel={kernel}.dat"


def assemble(raw, log, inp, out):
    """Write to out the result file in the layout of the stored results: raw output of the code, its standard output,
    production date, run time and input file (what run.twobodyvia2Ndensity appends).  The run time is the line
    '<label> <seconds> s' of /usr/bin/time at the end of the log if there is one, else mtime(raw) - mtime(inp)."""
    logtext = read_text(log)
    m = re.search(r"^\S+ ([0-9.]+) s\s*\Z", logtext, re.M)
    seconds = float(m.group(1)) if m else os.path.getmtime(raw) - os.path.getmtime(inp)
    if m:
        logtext = logtext[:m.start()]
    if "=" not in "".join(logtext.strip().splitlines()[:2]):     # readDensity._parseOldFormat stops at the first '='
        logtext = "\n " + "=" * 80 + "\n" + logtext
    stamp = datetime.datetime.fromtimestamp(os.path.getmtime(raw) - seconds).astimezone().isoformat(" ", "seconds")
    star = "*" * 50
    with open(out, "w") as f:
        f.write(read_text(raw) + logtext.rstrip("\n") + "\n" + f"Production date: {stamp}\n"
                f"Real Time used: {round(seconds)} seconds on host {socket.gethostname()}\n"
                f"{star}\n*********            INPUT FILE          *********\n{star}\n" + read_text(inp))


def put(src, destdir, name, manifest, note, sha=None, source=None):
    """Copy src to destdir/name unless an identical file is there; record it in the manifest.  Returns the path."""
    sha = sha or sha256(src)
    dest = os.path.join(destdir, name)
    if os.path.exists(dest):
        if sha256(dest) != sha:
            sys.exit(f"refused: {dest} exists with other contents")
    else:
        os.makedirs(destdir, exist_ok=True)
        shutil.copy2(src, dest)
        if sha256(dest) != sha:
            sys.exit(f"copy of {src} is damaged: {dest}")
    top = os.path.dirname(manifest)
    rel = os.path.relpath(dest, top)
    new = not os.path.exists(manifest)
    if new or rel not in read_text(manifest):
        with open(manifest, "a") as f:
            if new:
                f.write(f"# Generated files in `{os.path.basename(top)}`\n\n"
                        "Files written by our own codes (not downloaded), filed with `file_generated.py` of generate-dens."
                        " `denshash` in a name is the sha256 of the file.\n\n"
                        "| filed | file | sha256 | source | note |\n|---|---|---|---|---|\n")
            f.write(f"| {datetime.date.today()} | `{rel}` | `{sha}` | `{os.path.abspath(source or src)}` | {note} |\n")
    print(dest)
    return dest


def main():
    """Command line: density, raw, phi, result (syntax in the docstring of the module)."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("density")
    for a in ("src", "nuc", "kind"):
        d.add_argument(a)
    for a in ("energy", "angle", "lam"):
        d.add_argument(a, type=int)
    d.add_argument("srg", type=float)
    d.add_argument("ntotmax", type=int)
    d.add_argument("omegah", type=int)
    d.add_argument("variant")
    d.add_argument("--angledir", action="store_true")
    d.add_argument("--ext", default="v2.0.h5", help="v2.0.h5 = layout of the downloaded files; other formats: their own")
    r = sub.add_parser("raw")
    for a in ("src", "nuc", "n", "variant"):
        r.add_argument(a)
    f = sub.add_parser("phi")
    for a in ("src", "nuc"):
        f.add_argument(a)
    s = sub.add_parser("result")
    for a in ("src", "nuc", "nbod", "energy", "subdir"):
        s.add_argument(a)
    s.add_argument("--root", default="COMPTON-RESULTS-FROM-DENSITIES")
    s.add_argument("--log")
    s.add_argument("--input")
    s.add_argument("--name")
    s.add_argument("--parent")
    s.add_argument("--kernel", help="revision of the kernel that wrote the result (KERNEL.md of the kernel folder; what "
                   "'<executable> --kernel' prints).  Appended to the name as '.kernel=REV' unless it is 'original'")
    for q in (r, f):
        q.add_argument("--subdir", default="")
    for q in (d, r, f, s):
        q.add_argument("--note", default="")
    a = p.parse_args()
    if not os.path.isfile(a.src):
        sys.exit(f"no file {a.src}")

    if a.cmd == "result":
        top = os.path.join(RESULT_ROOT, a.root, f"results-{a.nuc}")
        if not a.subdir.strip("/"):
            sys.exit("results need a subdirectory: the directory of the stored results is not written to")
        destdir = os.path.join(top, f"{int(a.nbod)}bod", f"{int(a.energy)}MeV", a.subdir)
        if a.parent:
            if not os.path.isdir(os.path.join(top, a.parent)):
                sys.exit(f"no directory {os.path.join(top, a.parent)}")
            destdir = os.path.join(top, a.parent, a.subdir)
        name = kernel_name(a.name or os.path.basename(a.src), a.kernel, a.log)
        if bool(a.log) != bool(a.input):
            sys.exit("--log and --input go together")
        if os.path.getsize(a.src) == 0:
            sys.exit(f"{a.src} is empty: run not finished")
        if a.log:
            with tempfile.TemporaryDirectory() as tmp:
                full = os.path.join(tmp, name)
                assemble(a.src, a.log, a.input, full)
                put(full, destdir, name, os.path.join(top, "GENERATED.md"), a.note, source=a.src)
        else:
            put(a.src, destdir, name, os.path.join(top, "GENERATED.md"), a.note)
        return
    top = os.path.join(DENS_ROOT, f"densities-{a.nuc}")
    manifest = os.path.join(top, "GENERATED.md")
    if a.cmd == "phi":
        put(a.src, os.path.join(top, "Phi", a.subdir), os.path.basename(a.src), manifest, a.note)
    elif a.cmd == "raw":
        put(a.src, os.path.join(top, f"{int(a.n)}Ndensities", a.subdir, f"generated-{a.variant}"),
            os.path.basename(a.src), manifest, a.note)
    else:
        sha = sha256(a.src)
        edir = os.path.join(top, NDIR[a.kind], f"{a.energy}MeV")
        if a.angledir or os.path.isdir(os.path.join(edir, f"{a.angle}deg")):
            edir = os.path.join(edir, f"{a.angle}deg")
        put(a.src, os.path.join(edir, f"generated-{a.variant}"),
            density_name(a.kind, a.nuc, a.energy, a.angle, a.lam, a.srg, a.ntotmax, a.omegah, a.variant, sha, a.ext),
            manifest, a.note, sha)


if __name__ == "__main__":
    main()
