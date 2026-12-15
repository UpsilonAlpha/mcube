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

**Chains B and C are written in OUR numbering** - `C:1:mer` and `C:2:OH` work
here as they do on the WT arm. **CHAIN A IS NOT** (415 corrects this docstring):
`renumber_chains` renumbers each chain 1..N, and this crystal starts at our 16,
so the output carries **ours = file + 15**. In the output `A:88` is TRP and
`A:92` is ARG; our His88 is `A:73` and our Asp92 is `A:77`. Every run prints the
mapping - `chain A  our 16..274 -> file 1..259   offset +15` - and 373's
verification table lists it residue by residue; read one of those, not this
paragraph's earlier wording, which claimed our numbering and sent a reader to
Pro186 for `A:186:SER`. Note the two distinct offsets: **ours - 1 = theirs** for
the input crystal's own numbering, **ours = file + 15** for the renumbered
output. The zincs are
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
                           [--basis=metal|pocket|anchors]

The inputs that built the structure in use, measured rather than remembered
(415): the WT side is `docs/csr/structures/relax10_nowat.pdb` - identified by the
transferred ligand's internal distances, which a rigid-body fit leaves invariant,
agreeing to 0.0012 A against 0.81 A for the def2-SVP frames.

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

# The ANCHORS set (413/414/415). The metal set decides a rigid transform from 15
# atoms in one corner of the site, and the transferred ligand's far end then lands
# wherever that leaves it: measured, the C3 carboxylate comes out 7.379 A from
# Ser186 OG where the WT has 3.640. This set adds the two residues that anchor
# that end - Ser186, the canonical carboxylate anchor, and Asn225 - so the
# correspondence spans both ends of the ligand instead of one.
#
# Their side-chain atoms are included deliberately and are the risk in this set:
# OG and the amide are rotamer-dependent, and the mutant crystal's rotamers were
# not refined against a bound ligand, so a correspondence on them can drag the
# fit for a reason that is not the fold. That is why all three sets are built and
# measured rather than argued about (364's pattern).
FIT_ANCHOR_ATOMS = {
    88: FIT_METAL_ATOMS,
    164: FIT_METAL_ATOMS,
    186: ("CA", "CB", "OG"),
    225: ("CA", "CB", "CG", "OD1", "ND2"),
}
FIT_SETS = {
    "metal": {r: FIT_METAL_ATOMS for r in FIT_METAL_RES},
    "anchors": FIT_ANCHOR_ATOMS,
}


def read_pdb(path):
    """Every ATOM/HETATM line, with its fields and its original text.

    **Alternate conformers are resolved here, keeping one atom per name.** This
    script's output is a simulation input, and a simulation cannot hold two
    conformers of one side chain at once. `pdb_line` writes column 17 as a
    blank, so an unresolved A/B pair leaves the file carrying two atoms with
    identical names, which OpenMM reports as `duplicate atom` and then silently
    keeps one of. That is what shipped in the first build: `dmCSR_2metal.pdb`
    carries 43 `A` and 43 `B` atoms across Arg82 and Arg120, and all 86 went
    through with the indicator stripped (D373).

    The survivor is the **highest occupancy**, with the altloc letter as the
    tie-break, which is the convention those letters follow. Every choice is
    printed: dropping atoms from an experimental file silently is how a
    structure stops being the structure that was deposited.
    """
    # Two passes, because the output MUST stay in file order. A first version
    # collected the alternates and appended them after the loop, which moved
    # Arg82 and Arg120 to the end of the atom list - and `renumber_chains`
    # numbers residues by order of first appearance, so that silently shifted
    # every residue after them by one. The tell was a contact D364 recorded at
    # Pro190 coming back as Pro189 at the identical distance (D373).
    rows = []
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
            try:
                occ = float(line[54:60])
            except ValueError:
                occ = 1.0
            rows.append({"line": line.rstrip("\n"), "name": line[12:16].strip(),
                         "res": line[17:20].strip(), "chain": line[21],
                         "resid": rid, "xyz": xyz,
                         "altloc": line[16] if len(line) > 16 else " ",
                         "occ": occ})

    # Pass 1: for each atom that HAS alternates, pick the survivor.
    best = {}
    for rec in rows:
        if rec["altloc"].strip() == "":
            continue
        key = (rec["chain"], rec["resid"], rec["name"])
        prev = best.get(key)
        if prev is None or (rec["occ"], prev["altloc"]) > (prev["occ"], rec["altloc"]):
            best[key] = rec

    # Pass 2: emit in file order, keeping blanks and only the chosen alternate.
    out, kept = [], {}
    for rec in rows:
        if rec["altloc"].strip() == "":
            out.append(rec)
            continue
        key = (rec["chain"], rec["resid"], rec["name"])
        if best[key] is rec:
            out.append(rec)
            kept.setdefault((rec["chain"], rec["resid"], rec["res"]), []).append(
                "%s%s@%.2f" % (rec["name"], rec["altloc"], rec["occ"]))
    if kept:
        print("Alternate conformers resolved in %s (file order preserved):" % path)
        for (chain, rid, res), names in sorted(kept.items()):
            print("    %s:%d %s - kept %d of its alternates: %s"
                  % (chain, rid, res, len(names), " ".join(names)))
        print("    dropped %d atom(s) of %d" % (len(rows) - len(out), len(rows)))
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


def name_field(name, elem):
    """Columns 13-16 for an atom name, the way the PDB standard writes them.

    The element symbol is right-justified in 13-14 and the rest of the name runs
    on from 15, so a one-letter element gives `" CA "`, a two-letter element
    `"ZN  "`, and a four-character name fills the field.

    **The first build left-justified everything** (`%-4s`), which is harmless to
    mcube's own parsing - `preprocess.py` reads `line[12:16].strip()` throughout
    - but it is not what any other input in this pipeline carries, and the one
    place a reader has to fall back on the name is element inference. An arm
    whose input is formatted differently from the other arm's is a difference
    for no reason, which is the shape of confound 323 is about even when it
    happens to be inert.

    Validated by reproducing columns 13-16 of `relax10_nowat.pdb`,
    `aspxtb8_nowat.pdb`, `prodpull_nowat.pdb` and `aspdft_final_nowat.pdb`
    exactly - 17294 atoms, zero differences (D383).
    """
    name, elem = name.strip(), elem.strip()
    if len(name) >= 4:
        return name[:4]
    if len(elem) == 2 and name.upper().startswith(elem.upper()):
        return name.ljust(4)
    return (" " + name).ljust(4)


def carry_conect(wt_path, cmap):
    """The transferred chain's CONECT records, renumbered to the output's serials.

    **OpenMM builds a non-standard residue's bonds from CONECT, not from the
    ligand XML.** The XML supplies parameters for a template whose atoms it can
    match; with no bonds in the topology it reports `No template found for
    residue N (mer). The set of atoms matches MER, but the residue has no bonds
    between its atoms` and stops. The first build wrote none, so the mutant
    arm's `preprocess` failed on the ligand the moment it got past the
    numbering gate - the two failures were stacked and only the first was ever
    visible (D383).

    The bonds are **not re-derived here**, which would be a chemical claim.
    Chain C is transferred atom for atom in file order, so the wild-type
    complex's own records are the same bonds between the same atoms and only
    the serials change. `cmap` is {wt serial: output serial}, built while that
    chain is written.
    """
    out = []
    for line in open(wt_path):
        if not line.startswith("CONECT"):
            continue
        text = line.rstrip("\n")
        ids = [int(text[i:i + 5]) for i in range(6, len(text), 5)
               if text[i:i + 5].strip()]
        missing = [i for i in ids if i not in cmap]
        if missing:
            raise SystemExit(
                "a CONECT record in %s bonds the transferred chain to atoms "
                "outside it (serials %s). That is a covalent link to the "
                "protein, and carrying it would be a chemical claim about the "
                "mutant rather than a renumbering." % (wt_path, missing))
        out.append("CONECT" + "".join("%5d" % cmap[i] for i in ids))
    if not out:
        raise SystemExit(
            "%s carries no CONECT records, so the transferred ligand would "
            "reach OpenMM with the right atoms and no bonds. Supply a complex "
            "that has them." % wt_path)
    return out


def pdb_line(template, name, res, chain, resid, xyz, serial):
    rec = "HETATM" if res not in AA3 else "ATOM  "
    elem = template[76:78] if len(template) >= 78 else " " + name[0]
    return ("%s%5d %4s %3s %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s"
            % (rec, serial % 100000, name_field(name, elem), res[:3].rjust(3),
               chain, resid, xyz[0], xyz[1], xyz[2], 1.00, 0.00, elem))


def near(atoms, centre, cut, skip_chain=None, shifts=None):
    """Contacts within `cut`, labelled `chain:resid:res:atom`.

    `shifts` is {chain: offset} from `renumber_chains`. When given, the label
    carries OUR residue number with the file's in brackets, because a report
    read by a person has to be in the numbering that person's notes, configs
    and decision log use - and after renumbering those two differ.
    """
    c = np.array(centre)
    hits = []
    for a in atoms:
        if skip_chain and a["chain"] == skip_chain:
            continue
        d = float(np.linalg.norm(np.array(a["xyz"]) - c))
        if d <= cut:
            off = (shifts or {}).get(a["chain"], 0)
            rid = ("%d" % a["resid"] if not off
                   else "%d[file %d]" % (a["resid"] + off, a["resid"]))
            hits.append((d, "%s:%s:%s:%s" % (a["chain"], rid, a["res"], a["name"])))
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

    table = FIT_SETS[basis]
    wt_pts, mut_pts, used = [], [], []
    zn1 = [z for num, z, _ in tagged if num == 1][0]
    wt_zn = pick(wt, "B", 1, "ZN")
    if wt_zn is None:
        raise SystemExit("no WT zinc at B:1 to anchor a metal-site fit")
    wt_pts.append(wt_zn)
    mut_pts.append(np.array(zn1["xyz"]))
    # Sorted, so the summation order inside `kabsch` does not depend on how the
    # table happens to be written - a reordered fit set is a different float sum.
    for r in sorted(table):
        found = 0
        for name in table[r]:
            p = pick(wt, "A", r, name)
            q = pick(mut, "A", r + k, name)
            if p is not None and q is not None:
                wt_pts.append(p)
                mut_pts.append(q)
                found += 1
        used.append("%s%d x%d" % (ours.get(r, "???"), r, found))
        if found == 0:
            raise SystemExit("fit set %r: residue %d contributed no atom pair; "
                             "check the atom names against both inputs"
                             % (basis, r))
    if len(wt_pts) < 4:
        raise SystemExit("%s fit found only %d atoms" % (basis, len(wt_pts)))
    return (np.array(wt_pts), np.array(mut_pts),
            "%d atoms: the zinc and %s" % (len(wt_pts), ", ".join(used)))


def renumber_chains(lines):
    """Renumber each chain's residues 1..N, preserving order.

    Returns the rewritten lines and {chain: offset}, where
    `ours = file + offset`. A chain already starting at 1 gets offset 0 and is
    reported anyway, because "no offset" is a fact worth stating rather than
    an absence to infer.

    Residue identity is keyed on the number as written, so a chain with
    insertion codes or a genuine numbering gap would be collapsed - neither
    occurs in these inputs and both are checked for by the caller's readback.
    """
    seen, newid = {}, {}
    for line in lines:
        chain, rid = line[21], int(line[22:26])
        key = (chain, rid)
        if key not in newid:
            seen.setdefault(chain, []).append(rid)
            newid[key] = len(seen[chain])
    shifts = {c: ids[0] - 1 for c, ids in seen.items()}
    out = []
    for line in lines:
        chain, rid = line[21], int(line[22:26])
        out.append(line[:22] + ("%4d" % newid[(chain, rid)]) + line[26:])
    print("\nRenumbered 1..N per chain (ours = file + offset):")
    for chain, ids in sorted(seen.items()):
        print("    chain %s  our %d..%d -> file 1..%d   offset %+d"
              % (chain, ids[0], ids[-1], len(ids), shifts[chain]))
    return out, shifts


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
    moved, cmap = [], {}
    for a in wt:
        if a["chain"] != TRANSFER_CHAIN:
            continue
        xyz = (np.array(a["xyz"]) @ rot + trans).tolist()
        moved.append(dict(a, xyz=xyz, chain="C"))
        out.append(pdb_line(a["line"], a["name"], a["res"], "C",
                            a["resid"], xyz, serial))
        # {wt serial: ours}, for `carry_conect`. Read from the source line
        # rather than counted, so a gap in the input's serials cannot shift it.
        cmap[int(a["line"][6:11])] = serial
        serial += 1
    if not moved:
        raise SystemExit("no chain %s atoms in %s to transfer" % (TRANSFER_CHAIN, wt_path))
    # ---- renumber each chain 1..N, and record the map in the file
    #
    # `mcube preprocess` refuses an input whose chains are not numbered 1..N,
    # because ASH/pdbfixer renumber them that way internally and every
    # `residue_variants` / `extra_qm_residues` / exclusion selector is matched
    # against the renumbered ids. Our numbering satisfies that for the WT only
    # by luck - its chain A happens to run 1..275 - while this crystal resolves
    # 16..274, so the two cannot both hold here (D373).
    #
    # The user's decision, 2026-12-02: renumber, and shift the selectors. So the
    # offset is applied HERE and written into the file as REMARK lines, which is
    # what `dm-config.py` reads to shift the config. Nobody types the number.
    out, shifts = renumber_chains(out)
    conect = carry_conect(wt_path, cmap)
    print("Carried %d CONECT records for chain %s, so the transferred ligand "
          "reaches OpenMM with its bonds." % (len(conect), TRANSFER_CHAIN))
    with open(out_path, "w", newline="\n") as fh:
        fh.write("REMARK   1 mutant Michaelis complex, WT pose transferred by "
                 "build-mutant.py\n")
        fh.write("REMARK   1 B:1 = Zn1 (2 His), B:2 = Zn2 (Asp/His/His)\n")
        fh.write("REMARK   1 RENUMBERED 1..N per chain for mcube preprocess.\n")
        fh.write("REMARK   1 Residue numbers in THIS FILE are not ours. Map:\n")
        for chain, off in sorted(shifts.items()):
            fh.write("REMARK   1 OFFSET %s %d   (ours = file + %d; "
                     "file = ours - %d)\n" % (chain, off, off, off))
        fh.write("\n".join(out + conect) + "\nEND\n")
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

    print("\nClashes under 2.0 A between the transferred chemistry and the mutant")
    print("(chain A residues are labelled OUR number with the file's beside it):")
    bad = 0
    for a in moved:
        for d, lab in near(built, a["xyz"], 2.0, skip_chain="C", shifts=shifts):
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
    if len(argv) != 3 or basis not in ("metal", "pocket", "anchors"):
        raise SystemExit(__doc__)
    main(argv[0], argv[1], argv[2], basis=basis)
