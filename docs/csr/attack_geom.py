#!/usr/bin/env python
"""Measure the attack geometry of a nucleophile on an amide carbonyl, per frame.

The `scan` stage's `monitor` list takes atom PAIRS, so it can only record
distances.  Every criterion in `site.yaml`'s attack-geometry hypothesis that is
an ANGLE - the Nu-C=O approach angle (window 95-120 deg) and the out-of-plane
angle that says whether the nucleophile is over the carbon or beside the oxygen
- is therefore invisible along a scan.  This fills that gap.

Usage, from the run directory:

    python ../../mcube/docs/csr/attack_geom.py protdft/scan_attack/scan_*.pdb
    python ../../mcube/docs/csr/attack_geom.py some_minimum.pdb

Columns:
    Nu-C        the attack distance, nucleophile O to the carbonyl carbon
    Nu-C=O      the approach angle at the carbon.  Burgi-Dunitz is ~105 deg;
                `site.yaml`'s own window is 95-120.  Small means the
                nucleophile is beside the carbonyl oxygen, not over the carbon.
    oop         angle between the Nu->C vector and the amide plane.
                90 = straight over the carbon, along the pi* lobe.  0 = in the
                carbonyl's own plane, where there is no pi* to attack.
    sum(ang)    the three heavy-atom angles at the carbon.  360 = planar sp2,
                ~328 = tetrahedral sp3.  This is what makes an intermediate
                tetrahedral rather than merely close.
    Nu-Zn, O-Zn, C-N, Nu..O are reported alongside so the table stands alone.

Defaults name CSR-1's leg-1 atoms; override with the flags if they differ.
"""
import argparse
import glob
import math
import os
import sys


def read_pdb(path):
    """{(chain, resseq, name): (x, y, z)} for every ATOM/HETATM record."""
    atoms = {}
    with open(path) as fh:
        for line in fh:
            if line[:6].strip() in ('ATOM', 'HETATM'):
                key = (line[21], line[22:26].strip(), line[12:16].strip())
                atoms[key] = (float(line[30:38]),
                              float(line[38:46]),
                              float(line[46:54]))
    return atoms


def diff(p, q):
    return (p[0] - q[0], p[1] - q[1], p[2] - q[2])


def dot(p, q):
    return p[0] * q[0] + p[1] * q[1] + p[2] * q[2]


def cross(p, q):
    return (p[1] * q[2] - p[2] * q[1],
            p[2] * q[0] - p[0] * q[2],
            p[0] * q[1] - p[1] * q[0])


def norm(p):
    return math.sqrt(dot(p, p))


def angle(a, b, c):
    """Angle a-b-c in degrees."""
    u, v = diff(a, b), diff(c, b)
    cosine = dot(u, v) / (norm(u) * norm(v))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def parse_sel(text):
    """'C:2:O01' -> ('C', '2', 'O01')."""
    parts = text.split(':')
    if len(parts) != 3:
        raise argparse.ArgumentTypeError(
            "selector must be CHAIN:RESSEQ:NAME, got %r" % text)
    return (parts[0], parts[1], parts[2])


def third_substituent(atoms, carbon, carbon_key, exclude):
    """The heavy atom bonded to the carbonyl carbon that is not O or N.

    Found by distance inside the carbon's own residue rather than by name, so
    the script does not depend on a naming convention.
    """
    best, best_d = None, None
    for key, xyz in atoms.items():
        if key[0] != carbon_key[0] or key[1] != carbon_key[1]:
            continue
        if key in exclude or key[2][0] == 'H':
            continue
        d = norm(diff(xyz, carbon))
        if d < 1.75 and (best_d is None or d < best_d):
            best, best_d = xyz, d
    return best


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Attack geometry of a nucleophile on an amide carbonyl.")
    ap.add_argument('pdb', nargs='+',
                    help="PDB files, or a directory of scan_*.pdb")
    ap.add_argument('--nu', type=parse_sel, default=('C', '2', 'O01'),
                    help="nucleophile atom, CHAIN:RESSEQ:NAME")
    ap.add_argument('--carbon', type=parse_sel, default=('C', '1', 'C4x'),
                    help="carbonyl carbon under attack")
    ap.add_argument('--carbonyl-o', type=parse_sel, default=('C', '1', 'O2x'),
                    help="carbonyl oxygen")
    ap.add_argument('--leaving-n', type=parse_sel, default=('C', '1', 'N1x'),
                    help="leaving nitrogen")
    ap.add_argument('--metal', type=parse_sel, default=('B', '1', 'ZN'),
                    help="metal, for the Nu-M and O-M columns")
    args = ap.parse_args(argv)

    paths = []
    for item in args.pdb:
        if os.path.isdir(item):
            paths.extend(sorted(glob.glob(os.path.join(item, 'scan_*.pdb'))))
        else:
            paths.append(item)
    if not paths:
        ap.error("no PDB files found")

    print("%-14s %7s %7s %6s %8s %7s %7s %7s %7s" % (
        "frame", "Nu-C", "Nu-C=O", "oop", "sum(ang)",
        "Nu-M", "O-M", "C-N", "Nu..O"))
    print("%-14s %7s %7s %6s %8s %7s %7s %7s %7s" % (
        "", "A", "deg", "deg", "deg", "A", "A", "A", "A"))

    rows = 0
    for path in paths:
        atoms = read_pdb(path)
        try:
            nu = atoms[args.nu]
            carbon = atoms[args.carbon]
            oxy = atoms[args.carbonyl_o]
            nitro = atoms[args.leaving_n]
        except KeyError as exc:
            sys.stderr.write("%s: missing atom %s\n"
                             % (os.path.basename(path), exc))
            continue
        metal = atoms.get(args.metal)

        plane_normal = cross(diff(oxy, carbon), diff(nitro, carbon))
        approach = diff(nu, carbon)
        sine = abs(dot(approach, plane_normal)) / (norm(approach)
                                                   * norm(plane_normal))
        oop = math.degrees(math.asin(max(-1.0, min(1.0, sine))))

        third = third_substituent(
            atoms, carbon, args.carbon,
            {args.carbon, args.carbonyl_o, args.leaving_n})
        sum_ang = angle(oxy, carbon, nitro)
        if third is not None:
            sum_ang += angle(oxy, carbon, third) + angle(nitro, carbon, third)
        else:
            sum_ang = float('nan')

        print("%-14s %7.3f %7.1f %6.1f %8.1f %7s %7s %7.3f %7.3f" % (
            os.path.basename(path)[:14],
            norm(approach),
            angle(nu, carbon, oxy),
            oop,
            sum_ang,
            "%.3f" % norm(diff(metal, nu)) if metal else "-",
            "%.3f" % norm(diff(metal, oxy)) if metal else "-",
            norm(diff(carbon, nitro)),
            norm(diff(nu, oxy))))
        rows += 1

    if not rows:
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
