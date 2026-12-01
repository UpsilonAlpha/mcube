#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Total formal charge of a QM region, counted from the atoms that are present.

    python region_charge.py <structure.pdb> A:88 A:92 B:1 C:1 C:2 ...
    python region_charge.py <structure.pdb> --region michaelis_rks   # from site.yaml

**Why this exists.** A `charge:` key set by hand is the one input that makes a
run converge on a plausible-looking wrong electronic state, and nothing
downstream notices. 365 wrote the mutant arm's sections with no charge for
exactly that reason, and this is how the number gets derived instead of guessed.

**Protonation is read off the structure, never off the residue name.** A PDB
writes `HIS` whichever tautomer it is, so the name cannot tell HID from HIE from
HIP; `ASP` cannot tell a carboxylate from a carboxylic acid. This decides each
case from the hydrogens actually in the file:

    HIS   HD1 and HE2 -> +1 (HIP)   HD1 only -> 0 (HID)   HE2 only -> 0 (HIE)
    ASP   HD2 present -> 0 (ASH)             absent -> -1
    GLU   HE2 present -> 0 (GLH)             absent -> -1
    LYS   three H on NZ -> +1                 fewer -> 0 (LYN)
    OH    our hydroxide residue, O01 + one H -> -1

A structure with **no hydrogens at all** cannot be read this way, and this
script says so and refuses rather than assuming neutral - which is the failure
it is written to prevent. Run it on a `preprocess_results/finalsystem.pdb`, not
on a bare crystal.

Residues whose charge it cannot justify are listed and the total is withheld.
"""
import sys
from collections import defaultdict

# Charges that do not depend on protonation state.
FIXED = {
    "ALA": 0, "GLY": 0, "SER": 0, "THR": 0, "PRO": 0, "VAL": 0, "LEU": 0,
    "ILE": 0, "MET": 0, "PHE": 0, "TYR": 0, "TRP": 0, "ASN": 0, "GLN": 0,
    "CYS": 0, "CYX": 0, "HOH": 0, "WAT": 0,
    "ZN": 2, "NA": 1, "CL": -1, "MG": 2, "CA": 2,
    # Meropenem as parameterised here is a zwitterion - the ring carboxylate is
    # anionic and the pyrrolidine nitrogen is protonated - so it is net neutral.
    # That is the `ligand_smiles` in the run config, not an assumption:
    # ...C(=O)[O-]... and ...[NH2+]...
    "MER": 0, "mer": 0,
}


def read(path):
    res = defaultdict(lambda: {"name": None, "atoms": []})
    with open(path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            try:
                rid = int(line[22:26])
            except ValueError:
                continue
            key = "%s:%d" % (line[21], rid)
            res[key]["name"] = line[17:20].strip()
            res[key]["atoms"].append(line[12:16].strip())
    return res


def charge_of(name, atoms):
    """(charge, reason) or (None, why not)."""
    names = set(atoms)
    if name in FIXED:
        return FIXED[name], "fixed for %s" % name
    # A charge that depends on protonation cannot be read from a residue with no
    # hydrogens modelled: "no HD2" then means "hydrogens absent", not "ionised".
    # Returning -1 there would be an assumption wearing a measurement's clothes,
    # which is the whole failure this script is against. Checked per residue
    # rather than per file, because a structure can carry hydrogens on a
    # transferred ligand and none on the protein - the mutant build does exactly
    # that, and a whole-file check passed it (366).
    if not any(a.startswith("H") for a in atoms):
        return None, ("%s has no hydrogens modelled, so its protonation state "
                      "cannot be read" % name)
    if name in ("HIS", "HID", "HIE", "HIP"):
        hd1, he2 = "HD1" in names, "HE2" in names
        if hd1 and he2:
            return 1, "HIP: both HD1 and HE2"
        if hd1:
            return 0, "HID: HD1 only, NE2 bare"
        if he2:
            return 0, "HIE: HE2 only, ND1 bare"
        return None, "histidine with neither HD1 nor HE2 - no hydrogens?"
    if name in ("ASP", "ASH"):
        return (0, "ASH: HD2 present") if "HD2" in names else (-1, "ionised: no HD2")
    if name in ("GLU", "GLH"):
        return (0, "GLH: HE2 present") if "HE2" in names else (-1, "ionised: no HE2")
    if name in ("LYS", "LYN"):
        n = sum(1 for a in atoms if a in ("HZ1", "HZ2", "HZ3"))
        if n == 3:
            return 1, "ammonium: three H on NZ"
        if n == 2:
            return 0, "LYN: two H on NZ"
        return None, "lysine with %d H on NZ - no hydrogens?" % n
    if name == "OH":
        n = sum(1 for a in atoms if a.startswith("H"))
        if n == 1:
            return -1, "hydroxide: one H on O01"
        return None, "`OH` residue with %d hydrogens, not 1" % n
    if name == "ARG":
        return 1, "guanidinium (ARG is cationic in ff14SB; no neutral variant here)"
    return None, "no rule for residue name %r" % name


def main(path, selectors):
    res = read(path)
    total, unknown, rows = 0, [], []
    hydrogens = sum(1 for v in res.values() for a in v["atoms"] if a.startswith("H"))
    if hydrogens == 0:
        raise SystemExit(
            "%s contains no hydrogens, so no protonation state can be read from "
            "it. Charges would have to be assumed, which is the mistake this "
            "script exists to prevent. Run it on a structure with hydrogens "
            "(preprocess_results/finalsystem.pdb)." % path)
    for sel in selectors:
        if sel not in res:
            unknown.append((sel, "not in the structure"))
            continue
        name, atoms = res[sel]["name"], res[sel]["atoms"]
        q, why = charge_of(name, atoms)
        if q is None:
            unknown.append(("%s %s" % (sel, name), why))
        else:
            total += q
            rows.append((sel, name, len(atoms), q, why))

    print("%-10s %-5s %6s %7s  %s" % ("selector", "res", "atoms", "charge", "why"))
    for sel, name, n, q, why in rows:
        print("%-10s %-5s %6d %+7d  %s" % (sel, name, n, q, why))
    atoms_total = sum(r[2] for r in rows)
    print("-" * 64)
    # A partial sum must not be printed as a TOTAL: it is a number that reads as
    # the answer and is not, and someone will quote it.
    print("%-10s %-5s %6d %+7d%s"
          % ("PARTIAL" if unknown else "TOTAL", "", atoms_total, total,
             "   <- NOT THE ANSWER, see below" if unknown else ""))
    if unknown:
        print("\nWITHHELD - %d residue(s) could not be justified:" % len(unknown))
        for sel, why in unknown:
            print("    %-18s %s" % (sel, why))
        raise SystemExit(1)
    print("\nEvery residue's charge is justified by the atoms present.")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2:])
