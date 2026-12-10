---
type: observation
status: supported
evidence: ours
entries: [¶107, ¶111, ¶153, ¶197, ¶397, ¶398]
checked: [¶107, ¶111, ¶153, ¶197, ¶397, ¶398]
---

# Arg90 and Lys226 act at opposite ends of the site, so they do not jointly replace one charge

**¶398 CONFIRMS THIS ENERGETICALLY, WHERE IT PREVIOUSLY HAD ONLY GEOMETRY.** Ten
def2-SVP `sp` jobs deleted the four cations' MM point charges one at a time at
both ends of leg 2's proton-transfer step (`zero_charges_qm_only`, 98-atom
region, charge 0, 422 electrons, every deletion verified after the SCF). The
contributions, positive = raises the energy of the step:

      Arg90  **-10.630**      Lys226  **+6.632**      Gln93 -3.807   Arg229 +2.303

**Opposite signs on the same step.** Their sum is **-3.998**, so the set-wise
deletion ¶190 specified would have returned one modest number and hidden both -
which is why ¶395 ran the five conditions individually. ¶397 supplies the
geometry behind the signs: Arg90 NH1 closes **1.385 A** onto O01 in the step that
makes that oxygen anionic, while Lys226 NZ **retreats 0.361 A** from it and
tightens on the substrate carboxylate instead.

**What this does and does not extend.** It extends this node from "they stand at
opposite ends" to "they act in opposite directions", a stronger refutation of the
joint-charge reading. It does **not** reach the rate-limiting point: ¶398's arm A
moved the column maximum to i2=2 and no deletion was run there.

Measured in `QM_MM_opt_last.pdb` and carried in the log's central-hypothesis
block: **Arg90 NH1 is 4.41 A from the zinc** and 5.13 A from the nucleophile,
but **Lys226 NZ is 8.73 A from the zinc** and points at the substrate
carboxylate (4.80 A) instead. A Zn2 metal would sit ~3.5-4 A from Zn1, so the
two cations act at opposite ends of the site rather than jointly replacing one
charge.

And **Arg229 NH2 is 4.38 A from the substrate carboxylate and 6.61 A from the
leaving nitrogen** - closer than Lys226 on both counts - which means the
electrostatic role the hypothesis assigns to the RQK set may belong partly to a
residue outside it.

**This refutes the hypothesis as literally worded** ("together these two supply
the +2"), not the broader idea that cations substitute for Zn2
electrostatically. What it removes is the geometric picture of two cations
standing in for one ion at one position.

**Evidence class `ours`, and weakly held even within that.**
`retractions.md` section 4 lists exactly this: the two distances are called
"two measured caveats" in the document's most-read section, and they are **one
optimised frame of our own model, from a condemned lineage**. Lys226's position
is also pose-dependent - NZ to the nucleophile is inside 3.5 A in 10.3% of
frames in `eq5`, mean 4.93 A (¶197), against ¶191's retracted "100% of 5000
frames".

## Refutes
- [[rqk-cations-replace-zn2-electrostatically]]
