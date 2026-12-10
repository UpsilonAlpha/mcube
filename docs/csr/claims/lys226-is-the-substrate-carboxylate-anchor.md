---
type: observation
status: supported
evidence: ours
entries: [¶397]
checked: [¶397]
---

# Lys226 is the substrate's only carboxylate anchor, at 3.14-3.67 A across every structure of both legs

Measured over **112 optimised QM/MM structures** - all 96 `scan_ringopen_d`
frames and all 16 `scan_attack` frames - with `cation_contacts.py` (¶397):

    Lys226 NZ - substrate O4x    leg 1   3.441 - 3.625   range **0.184 A**
                                 leg 2   3.135 - 3.671   range **0.536 A**

**It is the only cation contact with the substrate inside 4 A anywhere on either
leg.** Over the same 96 frames, Arg229 NH1 is 5.462-5.849 A from O3x and
7.172-7.487 from O4x, Gln93 OE1 never comes inside 5.739 A of either, and Arg90
NH1 is 9.088-11.065 A away, at the other end of the molecule.

**The same ammonium holds Asp92 at the same time** - NZ-OD2 **2.632-2.752 A**
over leg 1 and **2.640-3.569** over leg 2, never breaking - so one side chain is
the substrate's anchor and the aspartate's restraint simultaneously, at two of
its own hydrogen bonds.

**This recovers ¶150's anchoring finding on a lineage that survives, and inverts
its ordering.** ¶150's 0.08 A clamp was retracted by ¶156 because all 45 of its
points descended from a docked pose 5.15 A from the experimental mode; these 112
structures are the QM/MM Michaelis lineage that produced both barriers. But ¶150
had **Arg229 closer than Lys226 in every structure**, and here Lys226 is closer by
**2.3 A** and Arg229 is not a contact. The two-cation clamp is gone; what replaces
it is a single-point anchor.

**Anchoring is not the same as catalysis, and ¶395 separates them.** Lys226's grip
tightens only 0.274 A into the barrier top (3.409 -> 3.135) while its
electrostatic contribution to that barrier is **+6.632 kcal/mol - it RAISES the
barrier**. The anchor is real and it is not what helps the chemistry.

**Caveat that travels with it:** all 112 structures descend from the one reactant
pose this project has, which is 6.11 A from 7UHI's mode, so this is a statement
about that pose's lineage. What makes it more than that is the range: a contact
held inside 0.54 A while the beta-lactam end goes from an intact amide to a
cleaved one, and a proton crosses, is behaving like an anchor rather than like an
inherited distance.

## Supports
- [[rqk-cations-replace-zn2-electrostatically]]
- [[lys226-occupies-the-zn2-site]]
- [[thesis-lys226-restrains-asp92-in-place-of-zn2]]

## Requires
- [[question-is-the-reactant-pose-experiment-anchored]]
