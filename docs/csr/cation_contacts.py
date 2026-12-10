#!/usr/bin/env python
"""Per-frame contacts from a residue's polar side-chain atoms to named targets.

Written for the question "what role do Arg90 and Lys226 play in positioning the
zinc and the substrate", which neither of the existing scripts answers and
which the `scan` stage's `monitor` list can only answer for pairs somebody
chose in advance.  `ringopen_d` monitors Lys226 on one substrate oxygen and
Arg90 on nothing at all, so a residue's grip can tighten or let go across 96
points with nothing recording it.

This enumerates the other way round: name the RESIDUES you care about and the
TARGET atoms they might be holding, and it reports every polar side-chain atom
of each residue against every target, per frame, plus the nearest one.

Usage, from the run directory:

    python ../../mcube/docs/csr/cation_contacts.py \\
        --residue A:90 --residue A:226 \\
        --target B:1:ZN --target C:1:O3x --target C:1:O4x \\
        protdft/scan_ringopen_d/scan_*.pdb

    python ../../mcube/docs/csr/cation_contacts.py --summary ... scan_*.pdb

A residue's polar side-chain atoms are every N and O in it except the backbone
`N`, `O` and `OXT`, found by name rather than from a residue template, so
arginine, lysine, aspartate, asparagine, serine, a substrate or a water are all
handled alike and no naming convention beyond PDB's own is assumed.

Per frame it prints, for each residue/target pair, the nearest polar atom and
its distance, and with `--all` every polar atom rather than the nearest.

`--summary` prints one line per residue/target pair over all frames:

    min/mean/max   the range of the contact
    range          max - min.  A small range across a scan in which the target
                   itself moves is what an ANCHOR looks like; a large one is a
                   contact that is made or broken along the coordinate.
    first/last     the two endpoints, so a monotone drift is visible as such
                   rather than hidden inside min and max.

Nothing here is specific to any protein: every selector comes from the command
line and there are no defaults.
"""
import argparse
import glob
import math
import os
import sys

BACKBONE = ('N', 'O', 'OXT')


def read_pdb(path):
    """{(chain, resseq, name): (x, y, z)} for every ATOM/HETATM record.

    The same reader as `attack_geom.py`, deliberately: one format assumption
    for the whole directory.
    """
    atoms = {}
    with open(path) as fh:
        for line in fh:
            if line[:6].strip() in ('ATOM', 'HETATM'):
                key = (line[21], line[22:26].strip(), line[12:16].strip())
                atoms[key] = (float(line[30:38]),
                              float(line[38:46]),
                              float(line[46:54]))
    return atoms


def distance(p, q):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(p, q)))


def parse_residue(text):
    """'A:90' -> ('A', '90')."""
    parts = text.split(':')
    if len(parts) != 2:
        raise argparse.ArgumentTypeError(
            "residue must be CHAIN:RESSEQ, got %r" % text)
    return (parts[0], parts[1])


def parse_target(text):
    """'B:1:ZN' -> ('B', '1', 'ZN')."""
    parts = text.split(':')
    if len(parts) != 3:
        raise argparse.ArgumentTypeError(
            "target must be CHAIN:RESSEQ:NAME, got %r" % text)
    return (parts[0], parts[1], parts[2])


def polar_atoms(atoms, residue):
    """The residue's polar side-chain atoms, as (name, xyz), in file order.

    Every N and O except the backbone `N`, `O` and `OXT`. Hydrogens are left
    out: this measures where a residue's donors SIT, and a heavy-atom contact
    is what positions something. `donors_near.py` is the script for hydrogens.
    """
    found = []
    for (chain, resseq, name), xyz in atoms.items():
        if (chain, resseq) != residue:
            continue
        if name in BACKBONE or name[0] not in ('N', 'O'):
            continue
        found.append((name, xyz))
    return found


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Per-frame contacts from residues' polar side-chain atoms "
                    "to named target atoms.")
    ap.add_argument('pdb', nargs='+', help="PDB files, or a glob")
    ap.add_argument('--residue', action='append', type=parse_residue,
                    required=True, metavar='CHAIN:RESSEQ',
                    help="a residue whose polar side-chain atoms to measure; "
                         "repeatable")
    ap.add_argument('--target', action='append', type=parse_target,
                    required=True, metavar='CHAIN:RESSEQ:NAME',
                    help="an atom they might be holding; repeatable")
    ap.add_argument('--summary', action='store_true',
                    help="one line per residue/target pair over all frames "
                         "instead of per-frame tables")
    ap.add_argument('--all', action='store_true',
                    help="every polar atom per pair, not only the nearest")
    args = ap.parse_args(argv)

    paths = []
    for pattern in args.pdb:
        hits = sorted(glob.glob(pattern)) if any(c in pattern for c in '*?[') \
            else [pattern]
        if not hits:
            print("no file matches %r" % pattern, file=sys.stderr)
            return 2
        paths.extend(hits)

    # pair -> list of (frame, nearest atom name, distance)
    series = {}
    for path in paths:
        atoms = read_pdb(path)
        frame = os.path.basename(path)
        rows = []
        for residue in args.residue:
            polar = polar_atoms(atoms, residue)
            if not polar:
                print("%s: residue %s:%s has no polar side-chain atom - check "
                      "the chain and number against the file"
                      % (frame, residue[0], residue[1]), file=sys.stderr)
                return 1
            for target in args.target:
                if target not in atoms:
                    print("%s: target %s not in this file"
                          % (frame, ':'.join(target)), file=sys.stderr)
                    return 1
                txyz = atoms[target]
                measured = sorted(((distance(xyz, txyz), name)
                                   for name, xyz in polar))
                label = "%s:%s -> %s" % (residue[0], residue[1],
                                         ':'.join(target))
                series.setdefault(label, []).append(
                    (frame, measured[0][1], measured[0][0]))
                shown = measured if args.all else measured[:1]
                for dist, name in shown:
                    rows.append((label, name, dist))
        if not args.summary:
            print("== %s" % frame)
            for label, name, dist in rows:
                print("   %-28s %-5s %7.3f" % (label, name, dist))

    if args.summary:
        print("%-28s %5s %8s %8s %8s %8s %8s %8s"
              % ("pair", "atom", "min", "mean", "max", "range",
                 "first", "last"))
        for label, points in series.items():
            values = [d for _, _, d in points]
            names = set(n for _, n, _ in points)
            atom = sorted(names)[0] if len(names) == 1 else "(%d)" % len(names)
            print("%-28s %5s %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f"
                  % (label, atom, min(values), sum(values) / len(values),
                     max(values), max(values) - min(values),
                     values[0], values[-1]))
        print("\n%d frame(s). `atom` is the nearest polar atom when it is the "
              "same one in every frame, else how many different atoms were "
              "nearest - which is itself a finding, because a contact that "
              "changes hands is not one contact." % len(paths))
    return 0


if __name__ == '__main__':
    sys.exit(main())
