#!/usr/bin/env python3
"""Checks that a file of the three-nucleon SRG is complete and is the one wanted (run_srg_om.sh, run_freqconv.sh).

    check_srg3.py srg   FILE TWOJ PAR NMAX NLOW OMEGA LAMBDA [TWOT]
    check_srg3.py conv  FILE SOURCE NLOW OMEGA
    check_srg3.py force FILE TWOJ PAR NMAX OMEGA [CE]
    check_srg3.py potential FOLDER POT

srg    file of a3_srg_t: channel, N cut of the bare space, oscillator energy (MeV) and lambda (fm^-1) as given, evolved
       states stored for N <= NLOW or more.
conv   file of a3_freqconv, converted from SOURCE to OMEGA: channel, bare space, lambda and lowest bare eigenvalue as in
       SOURCE, rows for N <= NLOW or more, and the transformation if SOURCE is stored for its whole space.
force  matrix of a3_tnf.  The parameters are in a trailer, which files made before 21 Dec 2026 do not have: such a file
       is accepted if its size fits its dimension.  CE: the constant c_E.

potential  the files in FOLDER were made with the bare NN potential POT, as far as this is known: from the checksum
       (CRC-32) at the end of a file, or from BLOCKS.json, which ../../generateDens.py keeps in a folder.

In the other cases the size of the file must be the one that follows from its header.  Exit status 0: the file is accepted;
1: it is not, and one line of the output says why.  Only the header (and the trailer) is read.  The layouts are those of
../src/srg3file.f90 and ../../hobasis/src/a3_tnf.f90."""
import argparse
import glob
import json
import os
import struct
import sys
import zlib

E0_TOL = 1.0e-9       # MeV: the lowest bare eigenvalue of a converted file is copied from its source


class Refused(Exception):
    """The file is not the one wanted; the text is the reason."""


def read_bytes(path, offset, form):
    """Values of the struct format 'form' (little endian) at the byte 'offset' of the file."""
    n = struct.calcsize('<' + form)
    with open(path, 'rb') as f:
        f.seek(offset)
        data = f.read(n)
    if len(data) < n:
        raise Refused('incomplete: %d bytes, the header alone needs %d' % (os.path.getsize(path), offset + n))
    return struct.unpack('<' + form, data)


def srg_header(path):
    """Header of a file of a3_srg_t (version 1) or a3_freqconv (version 2) as a dictionary; tests the size of the file."""
    first = read_bytes(path, 0, 'i')[0]
    if first > 0:
        v = read_bytes(path, 0, '6i4d')
        nhead, version, omega_bare, ukind = 56, 1, v[6], 1
    elif first == -2:
        v = read_bytes(path, 4, '6i5di')
        nhead, version, omega_bare, ukind = 72, 2, v[10], v[11]
    else:
        raise Refused('not a file of the three-nucleon SRG (first word %d)' % first)
    h = dict(zip(('twoJ', 'par', 'nmax', 'nlow', 'd', 'dlow', 'omega', 'lambda', 'e0', 'e0_lambda'), v))
    h.update(version=version, omega_bare=omega_bare, ukind=ukind)
    if h['par'] not in (0, 1) or ukind not in (0, 1) or not 0 <= h['dlow'] <= h['d'] or not 0 <= h['nlow'] <= h['nmax']:
        raise Refused('its header has impossible values')
    # labels (4 integers per bare state), H and T between the stored states, the transformation
    want = nhead + 16 * h['d'] + 8 * (2 * h['dlow']**2 + ukind * h['dlow'] * h['d'])
    have = os.path.getsize(path)
    h.update(nn_crc=None, twoT=None)
    if have == want + 24:                                # trailer of srg3_write_source
        tag, crc, twot, _ = read_bytes(path, want, '8sq2i')
        if tag != b'NNPOT-c1':
            raise Refused('unknown trailer')
        h.update(nn_crc=crc, twoT=twot)
    elif have != want:
        raise Refused('%d bytes in place of the %d that follow from its header' % (have, want))
    return h


def crc32(path):
    """CRC-32 of a file, as file_crc32 of ../../faddeev/src/sysutil.f90."""
    crc = 0
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 22), b''):
            crc = zlib.crc32(block, crc)
    return crc


def folder_potential(folder):
    """CRC-32 of the bare NN potential of the set in a folder; None if neither its files nor BLOCKS.json name it.  Damaged
    files do not count: the run scripts make them again."""
    found = set()
    for path in glob.glob(os.path.join(folder, 'srg3_T[13]_J*.bin')):
        try:
            found.add(srg_header(path)['nn_crc'])
        except Refused:
            pass
    found.discard(None)
    if len(found) > 1:
        raise Refused('the files in %s were made with different NN potentials' % folder)
    path = os.path.join(folder, 'BLOCKS.json')
    if not found and os.path.isfile(path):
        with open(path) as f:
            found = {json.load(f).get('nn_potential', {}).get('crc32')} - {None}
    return found.pop() if found else None


def check_potential(a):
    """All files of a folder against the bare NN potential."""
    crc = folder_potential(a.file)
    if crc is not None and crc != crc32(a.potential):
        raise Refused('the set in %s was made with another NN potential than %s' % (a.file, a.potential))


def compare(what, have, want, tol=0):
    """Refuses the file if the value 'have' is not the wanted one."""
    if not abs(have - want) <= tol:
        raise Refused('%s is %.10g, not %.10g' % (what, have, want))


def check_srg(a):
    """File of a3_srg_t."""
    h = srg_header(a.file)
    if h['version'] != 1:
        raise Refused('it was converted from omega = %.10g MeV' % h['omega_bare'])
    compare('2 J', h['twoJ'], a.twoj)
    compare('the parity', h['par'], a.par)
    compare('omega', h['omega'], a.omega, 1.0e-9)
    compare('lambda', h['lambda'], a.lam, 1.0e-9)
    compare('the N cut', h['nmax'], a.nmax)
    if a.twot is not None and h['twoT'] is not None:
        compare('2 T', h['twoT'], a.twot)
    if h['nlow'] < a.nlow:
        raise Refused('the stored states end at N = %d, wanted %d' % (h['nlow'], a.nlow))


def check_conv(a):
    """File of a3_freqconv against its source."""
    h = srg_header(a.file)
    try:
        s = srg_header(a.source)
    except (Refused, OSError) as err:
        raise Refused('its source %s: %s' % (a.source, err))
    if h['version'] != 2:
        raise Refused('it is not a converted file')
    for key, what in (('twoJ', '2 J'), ('par', 'the parity'), ('nmax', 'the N cut of the bare states'),
                      ('d', 'the number of bare states')):
        compare(what, h[key], s[key])
    compare('omega', h['omega'], a.omega, 1.0e-9)
    compare('omega of the bare states', h['omega_bare'], s['omega'], 1.0e-9)
    compare('lambda', h['lambda'], s['lambda'], 1.0e-9)
    compare('the lowest bare eigenvalue', h['e0'], s['e0'], E0_TOL)
    if h['nn_crc'] != s['nn_crc']:
        raise Refused('its NN potential is not that of the source')
    if h['nlow'] < a.nlow:
        raise Refused('its states end at N = %d, wanted %d' % (h['nlow'], a.nlow))
    if h['ukind'] == 0 and s['nlow'] == s['nmax']:
        raise Refused('it has no transformation, but its source is stored for the whole space')


def check_force(a):
    """Matrix of a3_tnf, with or without the trailer."""
    d = read_bytes(a.file, 0, 'i')[0]
    if d <= 0:
        raise Refused('not a matrix of the three-nucleon force (dimension %d)' % d)
    have, matrix = os.path.getsize(a.file), 4 + 8 * d * d
    if have == matrix:
        return
    if have != matrix + 56:
        raise Refused('%d bytes in place of the %d (%d with the trailer) that follow from its dimension'
                      % (have, matrix, matrix + 56))
    tag, nmax, twoj, par, _, omega, ce, _, _ = read_bytes(a.file, matrix, '8s4i4d')
    if tag != b'TNF-par1':
        raise Refused('unknown trailer')
    compare('2 J', twoj, a.twoj)
    compare('the parity', par, a.par)
    compare('the N cut', nmax, a.nmax)
    compare('omega', omega, a.omega, 1.0e-9)
    if a.ce is not None:
        compare('c_E', ce, a.ce, 1.0e-9)


def main():
    """Reads the command line, checks the file, prints the reason if it is refused; returns the exit status."""
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    kinds = ap.add_subparsers(dest='kind', required=True)
    p = kinds.add_parser('srg', help='file of a3_srg_t')
    p.set_defaults(check=check_srg)
    p.add_argument('file')
    for name in ('twoj', 'par', 'nmax', 'nlow'):
        p.add_argument(name, type=int)
    p.add_argument('omega', type=float)
    p.add_argument('lam', type=float)
    p.add_argument('twot', type=int, nargs='?')
    p = kinds.add_parser('conv', help='file of a3_freqconv')
    p.set_defaults(check=check_conv)
    p.add_argument('file')
    p.add_argument('source')
    p.add_argument('nlow', type=int)
    p.add_argument('omega', type=float)
    p = kinds.add_parser('force', help='matrix of a3_tnf')
    p.set_defaults(check=check_force)
    p.add_argument('file')
    for name in ('twoj', 'par', 'nmax'):
        p.add_argument(name, type=int)
    p.add_argument('omega', type=float)
    p.add_argument('ce', type=float, nargs='?')
    p = kinds.add_parser('potential', help='bare NN potential of the files in a folder')
    p.set_defaults(check=check_potential)
    p.add_argument('file', metavar='folder')
    p.add_argument('potential')
    a = ap.parse_args()
    try:
        a.check(a)
    except (Refused, OSError) as err:
        print(err)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
