---
type: observation
status: supported
evidence: ours
entries: [¶347, ¶348, ¶349]
checked: [¶349]
---

# The waters near Zn1 on leg 1 are second shell, not ligands, and one hops out mid-scan

Two waters come within 3 Å of Zn1 in the reactant and neither is in the QM
region - `*qmreg_michrks` (`site.yaml`:471) has **no chain D entry at all**.
¶348 read that as a broken rule. **¶349 measured it and the region is fine.**

## Neither one coordinates

A coordinating water in this enzyme's own crystals:

    6NC5  HOH493 on the zinc      2.14 Å
    5AXO  water on Zn1            1.82 Å
    7UHI  M1 (real Michaelis)     no water at all (¶280)

Ours, over all 16 scan frames:

    D:3095   2.507 - 2.741 Å    never a bond; +0.37 Å longer than 6NC5
                                at its very closest
    D:3171   2.784 → 3.751 Å    LEAVES; nucleophile distance 4.08 → 5.82 Å

Inside ¶280's 2.6 Å cutoff the count is **zero in 13 of 16 frames**, one in the
last two. At the barrier top and at the intermediate only **one** of the two is
even inside 3 Å.

**This project had already settled the same question at the same distance**:
Asp92, *"at 2.80 Å it falls outside 2.5 and is left as the second-shell contact
the crystal says it is"*. So the coordination gate's 2.50 Å radius draws the
ligand boundary where the crystals put it, and no water belongs in the QM region
on this evidence.

## What is real: a discrete hop

`D:3171`'s steps along the scan are +0.007 to +0.069 Å everywhere except
**+0.574 Å between scan_09 and scan_10** - 4.9× the next largest - where it
leaves the second shell, two points before the maximum.

That is **Ryde's local-minima problem at close range**, and
[[the-barrier-is-scored-along-the-scan]]'s argument does not cover it: ¶344
shows the FAR field does not move with the reaction, and a water at 3 Å is not
far field.

**It is invisible in the energy.** The GFN2 profile's second differences run
+0.338 to +0.519 kcal/mol across the whole rising branch, then -0.082, **-1.332
at the hop**, -0.502, -1.507, **-2.010**, -1.455, -1.784. Values of that size are
normal either side of a turning point, so the hop is not resolvable; and Zn-O01,
Ser186 OG-O01 and Zn-O2x all run smooth through it.

So it cannot be shown to contaminate the barrier, and cannot be shown not to.
**It belongs in the paper as a limitation**, beside ¶308's "the maximum of a
driven scan is not a transition state".

## What this does not say

It does not explain `scan_15`'s -13.586 kcal/mol MM term. That is still open: no
per-residue MM decomposition exists, and `retractions.md`'s ¶333 entry is the
standing rule that a displacement measurement is not an energy attribution. It
is now *less* likely to be a QM-region defect, because the species that move are
not ligands.

It also says nothing about whether the second-shell water density around this
zinc is physical - the question ¶52, ¶191 and ¶256 each met from a different
direction.

## Supports
- [[the-barrier-is-scored-along-the-scan]]
