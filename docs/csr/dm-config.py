#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Write the mutant arm's run config from the wild type's, by copying it.

    python dm-config.py <CSR_mich/config.yaml> <CSR_dm> [--write]

Without `--write` it prints what it would change and touches nothing.

**Why a generator and not a hand-written config.** The mutant arm exists to be
compared with the WT arm, and a comparison with a second variable changed by
accident decides nothing (the standing rule, 323). Every inherited field -
force fields, cutoff, coordination force, timesteps, temperature, the ligand
parameters, the QM region machinery - must be the WT's *exactly*, and the only
way to guarantee that is to copy them rather than retype them. This script
copies the `preprocess`, `md` and `qmmm` blocks verbatim and applies a short,
printed list of differences. If the WT config changes, re-run it.

**Every `results:` block is dropped, and so is every `timestamp:`.** The
results are outputs of the WT's runs and would be read as this arm's by anything
that resolves a path from them. The timestamp is worse in a quiet way: copied
verbatim it says this arm's `preprocess` ran at the WT's date, on an arm where it
has not run at all, so the one field that records provenance would be the field
that lies about it.

## The differences, and why each one is needed

1. `preprocess.inputs.protein_pdb` -> the mutant Michaelis complex from
   `build-mutant.py` (metal-basis fit, 364). This is the only structural input
   and it is why the arm is matched: the pose is the WT's, transferred.

2. `preprocess.inputs.residue_variants.A` gains **93: HID** and **226: HID**.
   The double mutant is Q93H/K226H in our numbering (363, measured), and the
   crystal has **both new histidines coordinating Zn2 through NE2** - His93 NE2
   at 2.23 A, His226 NE2 at 2.34 A. A metal-facing NE2 must be bare, so the
   tautomer is HID (HD1 present), which is exactly how the WT's own metal
   histidines 88 and 164 are set. `require_his_variants: true` is left on, so
   preprocess refuses if either is missed rather than guessing.

3. `preprocess.inputs.remove_residues` drops **D:1:HOH**. The WT removed the
   zinc-bound crystal water; **the mutant crystal has no waters at all**, so the
   selector names nothing. Leaving it would be the 196 failure - a
   `remove_residues` selector written against an earlier build, which deletes by
   name and cannot be noticed by reading the output.

4. `preprocess.inputs.ligand_xmlfile` is repointed into the new directory, and
   the files to copy there are printed.

## What is deliberately NOT changed

`metals: [ZN]` is a list of element names, not of sites, so it already covers
two zincs - nothing to add. `cutoff: 3.0` and `coordination_force: 500.0` stay,
which is how the user's hard rule ("everything within 3 A restrained") reaches a
di-zinc site: `find_coordinators` detects both spheres and restrains both.

**And a trap that does not bite this arm.** 214 recorded that
`coordination_redetect` added its own `Zn-OD2 2.79` restraint on the WT, holding
Asp92 at both ends and spoiling the test of whether the carboxylate would
approach the metal. Here Asp92 **is** a Zn2 ligand at 1.92 A in the crystal, so
restraining it is the correct description rather than a confound. The WT caveat
must not be copied across with the config.

`charge: 0` is the LIGAND's charge (the SMILES is a zwitterion) and is unchanged.
**The QM-region charge for any later `qmmm`/`scan`/`sp` section is NOT set here
and must be derived atom by atom from the mutant region's composition** - it is
not the WT's +2, because the region gains a second Zn(2+) and loses Lys226's
ammonium. Deriving it is a separate job and guessing it is how a run converges on
the wrong electronic state.
"""
import copy
import sys
from pathlib import Path

import yaml

COPY_BLOCKS = ("preprocess", "md", "qmmm")
NEW_HIS = {93: "HID", 226: "HID"}
COMPLEX = "dmcsr_mich_metal.pdb"
DROP_RESIDUES = ("D:1:HOH",)
# Files the new directory needs beside the config, copied not regenerated so the
# ligand parameters are bit-identical across the two arms.
CARRY = ("openff_MER.xml", "hydroxide.xml", "run.slurm")


def strip_results(block):
    """Copy a block without the WT's outputs or the WT's run time."""
    out = copy.deepcopy(block)
    out.pop("results", None)
    out.pop("timestamp", None)
    return out


def main(wt_config, dest, write=False):
    wt_config, dest = Path(wt_config), Path(dest)
    data = yaml.safe_load(open(wt_config))
    missing = [b for b in COPY_BLOCKS if b not in data]
    if missing:
        raise SystemExit("%s has no %s block(s)" % (wt_config, ", ".join(missing)))

    out, changes = {}, []
    for name in COPY_BLOCKS:
        out[name] = strip_results(data[name])
        if "results" in data[name]:
            changes.append("%s: dropped its results block (the WT's outputs)" % name)
        if "timestamp" in data[name]:
            changes.append("%s: dropped its timestamp (%s, the WT's run, not this "
                           "arm's)" % (name, data[name]["timestamp"]))

    inputs = out["preprocess"].setdefault("inputs", {})

    was = inputs.get("protein_pdb")
    inputs["protein_pdb"] = (dest / COMPLEX).as_posix()
    changes.append("preprocess.protein_pdb: %s\n        -> %s" % (was, inputs["protein_pdb"]))

    variants = inputs.setdefault("residue_variants", {}).setdefault("A", {})
    for resid, tautomer in sorted(NEW_HIS.items()):
        if resid in variants:
            changes.append("preprocess.residue_variants A:%d already %s - left alone"
                           % (resid, variants[resid]))
        else:
            variants[resid] = tautomer
            changes.append("preprocess.residue_variants A:%d = %s  (new histidine, "
                           "NE2 faces Zn2)" % (resid, tautomer))

    removes = list(inputs.get("remove_residues") or [])
    kept = [r for r in removes if r not in DROP_RESIDUES]
    if kept != removes:
        inputs["remove_residues"] = kept
        changes.append("preprocess.remove_residues: dropped %s (no waters in the "
                       "mutant crystal)" % ", ".join(r for r in removes if r not in kept))
    if not kept:
        inputs.pop("remove_residues", None)

    if inputs.get("ligand_xmlfile"):
        inputs["ligand_xmlfile"] = (dest / Path(inputs["ligand_xmlfile"]).name).as_posix()
        changes.append("preprocess.ligand_xmlfile -> %s" % inputs["ligand_xmlfile"])

    print("Inherited verbatim from %s: %s" % (wt_config, ", ".join(COPY_BLOCKS)))
    print("\nDifferences applied (%d):" % len(changes))
    for c in changes:
        print("  - %s" % c)

    print("\nSanity readback of what preprocess will use:")
    for key in ("protein_pdb", "ligand_resname", "charge", "cutoff",
                "coordination_force", "metals", "forcefields",
                "require_his_variants", "skip_solvate", "remove_residues"):
        if key in inputs:
            print("    %-22s %s" % (key, inputs[key]))
    print("    %-22s %s" % ("residue_variants.A", inputs["residue_variants"]["A"]))

    target = dest / "config.yaml"
    if not write:
        print("\nDRY RUN - nothing written. Re-run with --write to create %s" % target)
        print("\nThen, before anything is submitted:")
        for f in CARRY:
            print("    cp %s %s/" % ((wt_config.parent / f).as_posix(), dest.as_posix()))
        print("    # and %s has to be copied up from the laptop by the user" % COMPLEX)
        return
    if target.exists():
        raise SystemExit("%s exists; refusing to overwrite a run's config" % target)
    dest.mkdir(parents=True, exist_ok=True)
    with open(target, "w") as fh:
        yaml.safe_dump(out, fh, sort_keys=False, default_flow_style=False)
    print("\nWrote %s" % target)


if __name__ == "__main__":
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(argv) != 2:
        raise SystemExit(__doc__)
    main(argv[0], argv[1], write="--write" in sys.argv[1:])
