#!/usr/bin/env python
"""List candidate proton donors near a target atom, per frame.

Written for the question "what protonates the leaving nitrogen", which the
`scan` stage cannot answer: `monitor` takes atom PAIRS chosen in advance, so it
can only watch donors somebody already suspected.  This enumerates instead -
every O-H and N-H in the structure whose hydrogen comes within `--radius` of the
target - so a donor nobody listed can still show up.

Usage, from the run directory:

    python ../../mcube/docs/csr/donors_near.py protdft/scan_ringopen/scan_*.pdb
    python ../../mcube/docs/csr/donors_near.py --target C:1:N1x --radius 5.0 x.pdb

For each frame it prints one line per candidate, nearest hydrogen first:

    donor       the heavy atom carrying the hydrogen (chain:resseq:resname:name)
    H           the hydrogen's name
    H..T        hydrogen to target distance.  A transfer-ready contact is
                ~1.8-2.5 A; beyond ~3.5 A the proton would have to travel.
    D..T        donor heavy atom to target distance
    D-H..T      the hydrogen-bond angle at the hydrogen.  180 deg is linear and
                ideal; below ~120 deg the geometry is not a hydrogen bond at
                all, however short the contact.

A hydrogen is assigned to the nearest O or N within 1.25 A, so no residue
template or naming convention is needed and waters, hydroxide, substrate
hydroxyls and side chains are all treated alike.  Carbon-bound hydrogens are
ignored: they are not proton donors in this chemistry.

With --summary it prints one line per frame for the nearest donor only, which is
what you want across a scan.
"""
import argparse
import glob
import math
import os
import sys

DONOR_ELEMENTS = ('N', 'O')
MAX_XH = 1.25


def element_of(name, raw_element):
    """Element symbol, preferring columns 77-78 and falling back to the name."""
    if raw_element:
        return raw_element.strip().upper()
    stripped = name.strip()
    if stripped and stripped[0].isdigit():
        stripped = stripped[1:]
    return stripped[:1].upper()


def read_pdb(path):
    """[(chain, resseq, resname, name, element, xyz)] for ATOM/HETATM records."""
    out = []
    with open(path) as fh:
        for line in fh:
            if line[:6].strip() not in ('ATOM', 'HETATM'):
                continue
            name = line[12:16].strip()
            out.append((line[21],
                        line[22:26].strip(),
                        line[17:20].strip(),
                        name,
                        element_of(name, line[76:78] if len(line) > 77 else ''),
                        (float(line[30:38]),
                         float(line[38:46]),
                         float(line[46:54]))))
    return out


def dist(p, q):
    return math.sqrt((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
                     + (p[2] - q[2]) ** 2)


def angle(a, b, c):
    """Angle a-b-c in degrees."""
    u = (a[0] - b[0], a[1] - b[1], a[2] - b[2])
    v = (c[0] - b[0], c[1] - b[1], c[2] - b[2])
    nu = math.sqrt(sum(x * x for x in u))
    nv = math.sqrt(sum(x * x for x in v))
    if nu == 0 or nv == 0:
        return float('nan')
    cosine = sum(u[i] * v[i] for i in (0, 1, 2)) / (nu * nv)
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def parse_sel(text):
    parts = text.split(':')
    if len(parts) != 3:
        raise argparse.ArgumentTypeError(
            "selector must be CHAIN:RESSEQ:NAME, got %r" % text)
    return (parts[0], parts[1], parts[2])


def candidates(atoms, target_xyz, radius, target_key):
    """Donor contacts within `radius` of the target, nearest hydrogen first."""
    heavies = [a for a in atoms if a[4] in DONOR_ELEMENTS]
    hydrogens = [a for a in atoms if a[4] == 'H']

    found = []
    for h in hydrogens:
        d_ht = dist(h[5], target_xyz)
        if d_ht > radius:
            continue
        # the heavy atom this hydrogen belongs to
        best, best_d = None, None
        for heavy in heavies:
            d = dist(h[5], heavy[5])
            if d <= MAX_XH and (best_d is None or d < best_d):
                best, best_d = heavy, d
        if best is None:
            continue                      # carbon-bound, or a lone hydrogen
        if (best[0], best[1], best[3]) == target_key:
            continue                      # the target's own hydrogen
        found.append((d_ht,
                      "%s:%s:%s:%s" % (best[0], best[1], best[2], best[3]),
                      h[3],
                      dist(best[5], target_xyz),
                      angle(best[5], h[5], target_xyz)))
    found.sort()
    return found


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Candidate proton donors near a target atom.")
    ap.add_argument('pdb', nargs='+', help="PDB files, or a directory")
    ap.add_argument('--target', type=parse_sel, default=('C', '1', 'N1x'),
                    help="the atom that would receive the proton")
    ap.add_argument('--radius', type=float, default=4.0,
                    help="maximum hydrogen-to-target distance (A)")
    ap.add_argument('--top', type=int, default=6,
                    help="candidates printed per frame")
    ap.add_argument('--summary', action='store_true',
                    help="one line per frame, nearest donor only")
    args = ap.parse_args(argv)

    paths = []
    for item in args.pdb:
        if os.path.isdir(item):
            paths.extend(sorted(glob.glob(os.path.join(item, '*.pdb'))))
        else:
            paths.append(item)
    if not paths:
        ap.error("no PDB files found")

    if args.summary:
        print("%-16s %-22s %-5s %7s %7s %8s %6s" % (
            "frame", "nearest donor", "H", "H..T", "D..T", "D-H..T", "n<=r"))

    for path in paths:
        atoms = read_pdb(path)
        hit = [a for a in atoms
               if (a[0], a[1], a[3]) == args.target]
        if not hit:
            sys.stderr.write("%s: target %s not found\n"
                             % (os.path.basename(path), ':'.join(args.target)))
            continue
        found = candidates(atoms, hit[0][5], args.radius, args.target)

        if args.summary:
            if found:
                d_ht, donor, hname, d_dt, ang = found[0]
                print("%-16s %-22s %-5s %7.3f %7.3f %8.1f %6d" % (
                    os.path.basename(path)[:16], donor, hname,
                    d_ht, d_dt, ang, len(found)))
            else:
                print("%-16s %-22s %-5s %7s %7s %8s %6d" % (
                    os.path.basename(path)[:16], "-none within radius-", "-",
                    "-", "-", "-", 0))
            continue

        print("\n== %s   target %s   radius %.2f A   %d candidate(s)"
              % (os.path.basename(path), ':'.join(args.target),
                 args.radius, len(found)))
        print("   %-22s %-5s %7s %7s %8s" % ("donor", "H", "H..T", "D..T",
                                             "D-H..T"))
        for d_ht, donor, hname, d_dt, ang in found[:args.top]:
            print("   %-22s %-5s %7.3f %7.3f %8.1f"
                  % (donor, hname, d_ht, d_dt, ang))

    return 0


if __name__ == '__main__':
    sys.exit(main())
