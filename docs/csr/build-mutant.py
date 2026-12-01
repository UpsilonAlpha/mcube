# -*- coding: utf-8 -*-
"""Build the mutant Michaelis complex by transferring the WT pose into it (¶363).

The mutant arm is `dmCSR_2metal.pdb`, the plain double mutant (¶277). This puts
meropenem and the nucleophile into it **from the wild-type complex**, by
superposition, and does not dock them.

**Why a transferred pose rather than a better one.** The WT pose sits 6.11 A
from 7UHI's experimental binding mode (¶247) and no better one has been
obtained. Docking the mutant independently would give it a *different* pose, and
then a WT-versus-mutant barrier difference would carry two variables - the
enzyme and the pose - which ¶323's rule says decides nothing. Transferring holds
the pose constant, so the pose error enters both arms and cancels in the
difference. The user's instruction, 2026-12-01: *"do the matched mutant pose
since we haven't been able to get a better pose"*. The absolute barriers inherit
the WT's pose limitation and must say so; the difference does not.

**Three numbering schemes are in play and none is assumed.** The mapping is
measured here by scanning offsets for the best residue-name agreement between
the two chain A sequences, and printed with its match rate. Measured: **ours - 1
= theirs, 257/259 (99.2%)**, and the two differences are **ours 93 GLN -> HIS**
and **ours 226 LYS -> HIS**. So in OUR numbering the double mutant is
**Q93H/K226H** - the second of which is the RQK lysine the thesis is about.
¶277's "Q121H, K254H" are BBL/depositor numbers for the same two residues.

**Output is written in OUR numbering**, so every selector that works on the WT
arm works here: `A:88:HIS`, `A:92:ASP`, `C:1:mer`, `C:2:OH`. The zincs are
renamed to our convention as well, which matters because the crystal's are
**inverted** relative to it:

    in the crystal file          in the output
    ZN B:1  Asp/His/His triad    **B:2  = Zn2**, the site the WT does not have
    ZN B:2  His88 + His164       **B:1  = Zn1**, the site the WT metal occupies

A `B:1:ZN` selector therefore means a *different metal* in the input and the
output. That inversion is the kind of thing that passes every check and gives a
wrong answer, so it is converted here once and never carried.

What this does NOT do: no waters are transferred. The crystal has none, and the
WT's ordered site waters came from its own solvation box, so they are not part
of "the pose" - the mutant gets its own solvent from `preprocess`. Nothing is
minimised or equilibrated: this writes a starting structure for the same MM ->
GFN2 -> scan sequence the WT arm ran, and the equilibration gate (state.md §4
item 3) still has to be passed on it.

    python build-mutant.py <wt_complex.pdb> <dmCSR_2metal.pdb> <out.pdb>

**Do NOT name the output `*_nowat.pdb`.** `.gitignore` ignores
`docs/csr/structures/*.pdb` but carries an exception,
`!docs/csr/structures/*_nowat.pdb`, and this repository is PUBLIC. The
input is an unpublished in-house crystal structure, so anything derived
from it matching that exception is published by the next commit. The
first run of this script was written as `dmcsr_mich_nowat.pdb` and caught
before it was staged (¶363).
"""
import sys

import numpy as np

AA3 = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER "
          "THR TRP TYR VAL HID HIE HIP".split())
# The transferred chemistry: the substrate and the nucleophile, nothing else.
TRANSFER_CHAIN = "C"
BACKBONE = ("N", "CA", "C", "O")

# The metal-site fit set: the catalytic zinc plus the only two ligands the two
# arms share. Asp92 is off the metal in the WT and ON Zn2 in the mutant, and
# Gln93/Lys226 are the substituted residues, so none of those three can enter a
# correspondence set - the two histidines and the metal are all there is.
FIT_METAL_RES = (88, 164)
FIT_METAL_ATOMS = ("CA", "CB", "CG", "ND1", "CD2", "CE1", "NE2")


def read_pdb(path):
    """Every ATOM/HETATM line, with its fields and its original text."""
    out = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            try:
                xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                rid = int(line[22:26])
            except ValueError:
                # Hybrid-36 residue numbers: only bulk water reaches them here,
                # and nothing this script does needs it.
                continue
            out.append({"line": line.rstrip("\n"), "name": line[12:16].strip(),
                        "res": line[17:20].strip(), "chain": line[21],
                        "resid": rid, "xyz": xyz})
    return out


def ca_sequence(atoms, chain="A"):
    return {a["resid"]: a["res"] for a in atoms
            if a["chain"] == chain and a["name"] == "CA" and a["res"] in AA3}


def measure_offset(ours, theirs):
    """(k, hits, compared) for the offset with the best residue-name agreement."""
    scored = []
    for k in range(-120, 121):
        compared = [r for r in ours if (r + k) in theirs]
        if len(compared) < 50:
            continue
        hits = sum(1 for r in compared if theirs[r + k] == ours[r])
        scored.append((hits, len(compared), k))
    if not scored:
        raise SystemExit("no offset aligns these two chains; check the inputs")
    scored.sort(reverse=True)
    hits, compared, k = scored[0]
    if hits / float(compared) < 0.90:
        raise SystemExit("best offset only agrees %d/%d - these are not the same "
                         "protein, or the alignment needs gaps" % (hits, compared))
    return k, hits, compared


def kabsch(mobile, target):
    """Rotation and translation taking `mobile` onto `target` (both N x 3)."""
    mc, tc = mobile.mean(axis=0), target.mean(axis=0)
    cov = (mobile - mc).T @ (target - tc)
    v, _, wt = np.linalg.svd(cov)
    if np.linalg.det(v @ wt) < 0:
        v[:, -1] *= -1
    rot = v @ wt
    return rot, tc - mc @ rot


def rmsd(a, b):
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


def pdb_line(template, name, res, chain, resid, xyz, serial):
    rec = "HETATM" if res not in AA3 else "ATOM  "
    elem = template[76:78] if len(template) >= 78 else " " + name[0]
    return ("%s%5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s"
            % (rec, serial % 100000, name[:4].ljust(4), res[:3].rjust(3), chain,
               resid, xyz[0], xyz[1], xyz[2], 1.00, 0.00, elem))


def near(atoms, centre, cut, skip_chain=None):
    c = np.array(centre)
    hits = []
    for a in atoms:
        if skip_chain and a["chain"] == skip_chain:
            continue
        d = float(np.linalg.norm(np.array(a["xyz"]) - c))
        if d <= cut:
            hits.append((d, "%s:%d:%s:%s" % (a["chain"], a["resid"], a["res"], a["name"])))
    hits.sort()
    return hits


def pick(atoms, chain, resid, name):
    for a in atoms:
        if a["chain"] == chain and a["resid"] == resid and a["name"] == name:
            return np.array(a["xyz"])
    return None


def assign_zincs(mut):
    """[(1|2, zinc atom, ligand labels)] for the crystal's two zincs.

    Decided by the aspartate contact, never by the file's own B:1/B:2, which are
    inverted relative to our convention (366 in the log). Zn2 is the site
    carrying the Asp/His/His triad; Zn1 is the two-histidine site the WT metal
    occupies.
    """
    zns = [a for a in mut if a["res"] == "ZN"]
    if len(zns) != 2:
        raise SystemExit("expected 2 zincs, found %d" % len(zns))
    tagged = []
    for z in zns:
        labels = [lab for d, lab in near(mut, z["xyz"], 2.8)
                  if lab.split(":")[3] not in BACKBONE and lab.split(":")[2] in AA3]
        tagged.append((2 if any(":ASP:" in l for l in labels) else 1, z, labels))
    tagged.sort(key=lambda t: t[0])
    if [t[0] for t in tagged] != [1, 2]:
        raise SystemExit("could not tell the two zinc sites apart by their "
                         "ligands; read them by hand before going further")
    return tagged


def fit_atoms(basis, wt, mut, ours, theirs, k, tagged):
    """(wt_coords, mut_coords, description) for the chosen superposition basis."""
    if basis == "pocket":
        pairs = [(r, r + k) for r in sorted(ours) if (r + k) in theirs]
        a = np.array([pick(wt, "A", r, "CA") for r, _ in pairs])
        b = np.array([pick(mut, "A", t, "CA") for _, t in pairs])
        return a, b, "%d aligned CA pairs (whole chain)" % len(pairs)

    wt_pts, mut_pts = [], []
    zn1 = [z for num, z, _ in tagged if num == 1][0]
    wt_zn = pick(wt, "B", 1, "ZN")
    if wt_zn is None:
        raise SystemExit("no WT zinc at B:1 to anchor a metal-site fit")
    wt_pts.append(wt_zn)
    mut_pts.append(np.array(zn1["xyz"]))
    for r in FIT_METAL_RES:
        for name in FIT_METAL_ATOMS:
            p = pick(wt, "A", r, name)
            q = pick(mut, "A", r + k, name)
            if p is not None and q is not None:
                wt_pts.append(p)
                mut_pts.append(q)
    if len(wt_pts) < 4:
        raise SystemExit("metal-site fit found only %d atoms" % len(wt_pts))
    return (np.array(wt_pts), np.array(mut_pts),
            "%d atoms: the zinc and the His%s side chains"
            % (len(wt_pts), "/His".join(str(r) for r in FIT_METAL_RES)))


def main(wt_path, mut_path, out_path, basis="metal"):
    wt, mut = read_pdb(wt_path), read_pdb(mut_path)
    ours, theirs = ca_sequence(wt), ca_sequence(mut)
    k, hits, compared = measure_offset(ours, theirs)
    print("Numbering, measured not assumed: ours %+d = theirs, agreeing on "
          "%d of %d aligned residues (%.1f%%)"
          % (k, hits, compared, 100.0 * hits / compared))
    diffs = [(r, ours[r], theirs[r + k]) for r in sorted(ours)
             if (r + k) in theirs and theirs[r + k] != ours[r]]
    print("The substitutions, in OUR numbering:")
    for r, a_, b_ in diffs:
        print("    %s%d%s" % (a_, r, b_))

    tagged = assign_zincs(mut)
    print("\nZinc assignment, from the ligands rather than the file's labels:")
    for num, z, labels in tagged:
        print("    out B:%d = crystal B:%d  <-  %s"
              % (num, z["resid"], ", ".join(l.split(":", 2)[2] for l in labels)))
    print("    Zn1-Zn2 %.2f A"
          % float(np.linalg.norm(np.array(tagged[0][1]["xyz"])
                                 - np.array(tagged[1][1]["xyz"]))))

    # The basis is a scientific choice, not a detail: see the module docstring.
    fa, fb, how = fit_atoms(basis, wt, mut, ours, theirs, k, tagged)
    rot, trans = kabsch(fa, fb)
    print("\nSuperposition basis: %s - %s" % (basis.upper(), how))
    print("    fit RMSD over its own atoms:        %.3f A" % rmsd(fa @ rot + trans, fb))

    # Whichever basis was used, report the other's agreement too, so the cost of
    # the choice is visible rather than implied.
    pairs = [(r, r + k) for r in sorted(ours) if (r + k) in theirs]
    wt_ca = np.array([pick(wt, "A", r, "CA") for r, _ in pairs])
    mut_ca = np.array([pick(mut, "A", t, "CA") for _, t in pairs])
    print("    whole-chain CA RMSD under this fit: %.3f A (%d pairs)"
          % (rmsd(wt_ca @ rot + trans, mut_ca), len(pairs)))

    # The site-only RMSD is reported separately, because a good global fit can
    # still misplace the pocket and the pocket is the whole point.
    site_ids = [88, 90, 92, 93, 164, 186, 225, 226]
    site = [(r, r + k) for r, t in pairs if r in site_ids]
    if site:
        a = np.array([pick(wt, "A", r, "CA") for r, _ in site])
        b = np.array([pick(mut, "A", t, "CA") for _, t in site])
        print("Active-site CA subset (%s): RMSD %.3f A"
              % (", ".join(str(r) for r, _ in site), rmsd(a @ rot + trans, b)))

    # ---- assemble: mutant protein renumbered to ours, zincs to our convention

    # The WT metal, transformed but NOT written: it says whether the two frames
    # really put the catalytic metal in the same place, which is the one thing a
    # CA RMSD cannot tell you and the pose depends on entirely.
    wt_zn = pick(wt, "B", 1, "ZN")
    if wt_zn is not None:
        probe = wt_zn @ rot + trans
        print("\nWT metal after superposition, against the crystal's two:")
        for num, z, _ in tagged:
            print("    to Zn%d  %6.3f A" % (num, float(np.linalg.norm(probe - np.array(z["xyz"])))))

    out, serial = [], 1
    for a in mut:
        if a["res"] == "ZN":
            continue
        if a["chain"] != "A":
            continue
        out.append(pdb_line(a["line"], a["name"], a["res"], "A",
                            a["resid"] - k, a["xyz"], serial))
        serial += 1
    for num, z, _ in tagged:
        out.append(pdb_line(z["line"], "ZN", "ZN", "B", num, z["xyz"], serial))
        serial += 1
    moved = []
    for a in wt:
        if a["chain"] != TRANSFER_CHAIN:
            continue
        xyz = (np.array(a["xyz"]) @ rot + trans).tolist()
        moved.append(dict(a, xyz=xyz, chain="C"))
        out.append(pdb_line(a["line"], a["name"], a["res"], "C",
                            a["resid"], xyz, serial))
        serial += 1
    if not moved:
        raise SystemExit("no chain %s atoms in %s to transfer" % (TRANSFER_CHAIN, wt_path))
    with open(out_path, "w") as fh:
        fh.write("REMARK   1 mutant Michaelis complex, WT pose transferred by "
                 "build-mutant.py\n")
        fh.write("REMARK   1 numbering is OURS; B:1 = Zn1 (2 His), B:2 = Zn2 "
                 "(Asp/His/His)\n")
        fh.write("\n".join(out) + "\nEND\n")
    print("\nWrote %s: %d protein atoms, 2 Zn, %d transferred (chain C)"
          % (out_path, serial - 3 - len(moved), len(moved)))

    # ---- what the transfer actually produced, which is the first measurement
    built = read_pdb(out_path)
    zn1 = pick(built, "B", 1, "ZN")
    zn2 = pick(built, "B", 2, "ZN")
    print("\nThe site this produced, measured on the output:")
    for label, (p, q) in {
        "Zn1-O01 (nucleophile)": (zn1, pick(built, "C", 2, "O01")),
        "Zn2-O01 (nucleophile)": (zn2, pick(built, "C", 2, "O01")),
        "Zn1-O2x (carbonyl)": (zn1, pick(built, "C", 1, "O2x")),
        "Zn2-O2x (carbonyl)": (zn2, pick(built, "C", 1, "O2x")),
        "Zn2-N1x (leaving N)": (zn2, pick(built, "C", 1, "N1x")),
        "Zn1-N1x (leaving N)": (zn1, pick(built, "C", 1, "N1x")),
        "O01-C4x (attack)": (pick(built, "C", 2, "O01"), pick(built, "C", 1, "C4x")),
    }.items():
        if p is None or q is None:
            print("    %-24s  (atom missing)" % label)
        else:
            print("    %-24s  %6.3f A" % (label, float(np.linalg.norm(p - q))))

    print("\nClashes under 2.0 A between the transferred chemistry and the mutant:")
    bad = 0
    for a in moved:
        for d, lab in near(built, a["xyz"], 2.0, skip_chain="C"):
            if d < 2.0:
                print("    %5.2f  C:%d:%s:%s  vs  %s"
                      % (d, a["resid"], a["res"], a["name"], lab))
                bad += 1
    print("    none" if not bad else "    %d contact(s) - read these before "
          "minimising; a clash onto Zn2 may be chemistry, not error" % bad)


if __name__ == "__main__":
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    basis = "metal"
    for f in (a for a in sys.argv[1:] if a.startswith("--basis=")):
        basis = f.split("=", 1)[1]
    if len(argv) != 3 or basis not in ("metal", "pocket"):
        raise SystemExit(__doc__)
    main(argv[0], argv[1], argv[2], basis=basis)
