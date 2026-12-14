---
type: observation
status: supported
evidence: ours
entries: [¶380, ¶381, ¶394, ¶398, ¶399, ¶401, ¶402, ¶404]
checked: [¶380, ¶381, ¶394, ¶398, ¶402, ¶404]
---

# The formed acid protonates N1x by itself, once C4x-N1x opens past ~2.6 Å

Measured 2026-12-04 by reading the structures either side of the energy step
that ¶369 had called a failed coordinate, on `scan_ringopen_h` at i2=0:

    point   C4x-N1x    O01-H03    N1x-H03    GFN2 rel     H03 is on
    i1=9     2.5612     0.971      ~1.6       +47.881      **O01**
    i1=10    2.6806     3.606       1.007     **-22.739**  **N1x**

The water coordinate this grid was built to drive - `D:2550:H1` to `N1x` - is
**untouched at 2.5956 Å across both points**, so nothing in the scan asked for
this. The proton moved on its own, from the nucleophile-derived acid directly to
the leaving nitrogen, the moment the amide bond opened far enough, and the
system fell 70.6 kcal/mol doing it.

## Why this is the published route and not a surprise

Kalita et al., ACS Catal 2026, 16, 21177 test exactly this on **L1, a B3** -
**but on FAROPENEM, a penem, NOT on a carbapenem (¶399, `retractions.md`)** -
**and ¶401, reading it in full, finds hypothesis ii is NOT the mechanism they
conclude.** Its 14.7 ± 0.4 is real and under their 15.2 ceiling, but *"the direct
reaction of EI ... involves a large energy barrier; the second stage is
facilitated by diffusion of a water molecule into the active site"*, and the imine
route goes by a 6α-hydroxyethyl rotation at **6.3 ± 0.3**. Their answer is a bulk
water, agreeing with Tripathi & Nair on **meropenem** in NDM-1. So this node's
precedent is a route that was tested and set aside -
the same subclass - as their hypothesis ii: *"the formed C6-carboxylic acid
transfers its proton intramolecularly to N4"*, **ΔG‡ 14.7 ± 0.4 kcal/mol**,
below their stated ceiling of 15.2 from a kcat of 43.7 s⁻¹. Their transfer also
happens **after amide cleavage, with the O-C-N angle free**, which is the
condition this measurement reproduces: at C-N 2.5612 Å the proton has not moved,
at 2.6806 Å it has.

It also closes the geometric objection in both directions. ¶352 excluded this
proton because the O01-H03···N1x angle is **83.4°** while the ring is intact -
measured again here - and ¶357 retracted that because *"the four-membered ring
is what coordinate 1 breaks"*. **¶357's reasoning is confirmed and the surface
it was used to justify is not:** `ringopen_i`, which drives the proton's arrival
at N1x from short C-N, sends it to the substrate's C3 carboxylate instead and
never performs this transfer at any of its 72 points.

## ¶402: THIS DONOR WAS NEVER COMPARED WITH A WATER, AND THE SET IS SHORT BY TWO

**The identity is well measured and the choice was not a comparison.** ¶369's
water-relay surface **broke** rather than losing, and ¶380 showed the break was
this transfer. In three surfaces the candidate water `D:2550` sat in the QM
region 2.6 Å from N1x, free to move, and never moved - which is real evidence
for this node among **the waters we included**, and silent on the one both
meropenem papers conclude, a water that **diffuses in** and that no relaxed scan
on a fixed QM region can produce.

**Two untested candidates sit on our own metal, on the canonical positions.**
`HOH D:3095` lands 1.24 Å from 5B15's bridging water and 1.32/1.73 Å from
canonical Zn1 - the published donor's own position - and `HOH D:3171` lands
1.90/2.07 Å from canonical Zn2; both are metal ligands in ¶235's def2-SVP QM/MM
structure (2.24 and 2.09 Å) and both are 5.0 Å from N1x **in a reactant**, which
is where both papers' donors also start.

**And a third candidate is inside the substrate.** Meropenem's 6α-hydroxyethyl
is the nearest proton donor to N1x of anything in either local frame - 3.399 Å
(DFT QM/MM), 3.502 Å (NVT) - **nearer than H03 itself**. ¶352 excluded it on
the frozen-proton defect that ¶357 withdrew for H03 one table row above it, and
Kalita's cheapest branch is a rotation of that same substituent at
**6.3 ± 0.3 kcal/mol** (`retractions.md`,
[[question-what-protonates-the-leaving-nitrogen]]).

## What it does not say

**It is not a barrier.** The transfer appears between two grid points 0.12 Å
apart, so its own cost is bounded only by the spacing, and the 70.6 is a drop
across a state change rather than a profile. Everything here is **GFN2 on a
relaxed scan**, and GFN2's error on this system runs 0.3-14.5 kcal/mol (¶379).

**It does not make leg 2 viable.** Reaching C-N 2.68 Å with the proton still on
O01 costs **47.881 kcal/mol** on this row, flattening toward a plateau, against
`ringopen`'s independently measured 53.03 for the same chemistry from a
different input. So the donor question is answered and the **cost has moved
entirely onto the cleavage**, which is the step canonical B3 enzymes assist with
a second zinc that CSR-1 does not have.

**¶387: a surface for it is now WRITTEN - `ringopen_d`, C4x-N1x x O01-H03 on `ringopen_h`'s 132-atom surface, so its i2=0 row is the stepwise path and seven of that row's points already carry def2-SVP energies. Written and not yet gated; nothing submitted.** **Whether a concerted route is cheaper is unsampled.** Neither grid drives
`O01-H03` itself: `ringopen_i` drives arrival at N1x and finds the carboxylate,
`ringopen_h` drives a water. A surface in C4x-N1x against O01-H03 is what would
settle it.

**¶394: THAT SURFACE HAS NOW RUN, AND IT INVERTS THE ORDERING ABOVE.**
`ringopen_d` completed 2026-12-09. Driving `O01-H03` directly transfers H03 to
N1x at **C-N 1.4861 Å, the ring intact**, for **>= 20.60 kcal/mol**, and the
cleavage is then downhill with no interior maximum - against **>= 42.31** for
cleaving first on the same grid. **The donor in this node is confirmed; its
"once the ring opens" ordering is not required, and "the cost has moved entirely
onto the cleavage" is withdrawn** - see
[[protonating-n1x-first-is-cheaper-than-cleaving-first]] and `retractions.md`.
Both numbers are GFN2, so this is indicated, not established.

**¶398: the def2-SVP column is now in, and the ≥ 20.60 above is not the
barrier.** The column maximum moves to **i2=2 at 22.978 kcal/mol**, with the
proton-arrived structure 10.366 below it, and the saddle falls inside a 1.434 A
discontinuity between grid points. The donor and the ordering are unchanged -
the ordering still rests on GFN2 against GFN2, because nothing at DFT has ever
been computed on the cleavage-first column.

## ¶381: AND THE METAL RETREATS WHILE IT HAPPENS

The same row's monitors, C-N 1.486 → 2.800 Å:

    Zn-N1x      3.901 → **4.832** Å at the top, then 4.596 after the transfer
    Zn-O2x      1.851 → **2.305**, recovering to 2.007
    Lys226-N1x  5.405 → 5.451 → 5.387   never moves
    Asp92-N1x   5.137 → 5.166 → 5.122   never moves
    Ser186-N1x  4.876 → 5.551 → 5.635   recedes
    O01-C4x     1.446 → 1.346 → 1.255   the product acid forming, smoothly

**The single zinc moves 0.93 Å away from the leaving nitrogen as the bond
breaks**, and loosens its grip on the oxyanion as it goes. In L1 the *second*
zinc moves toward the nitrogen to assist. Nothing here substitutes: the Zn2
subsite holds Lys226, which stays 5.4 Å off at every point, reproducing ¶107 on
a third coordinate.

So the ~48 kcal/mol climb is the cost of separating charge with nothing to
stabilise it, and it is relieved only by the substrate's own proton arriving.
**That is the thesis's structural claim, measured** - and it makes the mutant
arm's prediction falsifiable: with a real Zn2 the retreat should not happen.

## ¶404: CONFIRMED BY THE SURFACE BUILT TO TEST ITS RIVAL, AND REPRODUCED

`ringopen_e` (job 34504745, finished 11 Dec 2026, **96/96 points converged**)
drives the **6α-hydroxyethyl's** proton, not this one, and leaves `O01-H03`
free for the first time on this grid. On its i2=0 row the acid transferred
**by itself**, before the rival coordinate had been moved at all:

    i1   C4x-N1x   H03···N1x   O01-C4x   rel kcal/mol
     9    2.5609     2.666      1.343       +32.107
    10    2.6806    **1.006**   1.250     **-23.493**   TRANSFERRED, unforced
    11    2.8000     1.008      1.249       -23.676

A **55.60 kcal/mol** drop, `H03···N1x` then **1.005-1.036 Å at all 85
remaining points**, and the rival donor sat free in the same QM region 3.5 Å
away throughout and never came closer than **2.631 Å** to the nitrogen
([[no-donor-reaches-the-leaving-nitrogen-along-the-ring-opening]]). ¶380 is
reproduced on an independent grid with a different second coordinate, under a
test designed to beat it.

**The first run-to-run reproduction in this project.** `e`'s i2=0 row and
`ringopen_d`'s i2=0 row are the same chemistry from the same input on the same
132-atom region, differing only in which bond is held at equilibrium while
C4x-N1x is driven. They agree to **≤ 0.110 kcal/mol at every one of points
0-9** (0.000 / 2.69 / 8.55 / 15.72 / 23.0 / 29.9 / 36.4 / 42.3 / 28.79 / 32.0),
reproducing even the mid-row relaxation at i1=8. That is also ¶207's
two-surfaces rule checked in the permissive direction: identical QM region,
subtractable energies, and the data agree.

**And it retro-diagnoses `ringopen_d`'s one failed point.** `d` (10, 0) is its
only non-converged point in that row - `+68.248`, `converged = False`, with
`O01-H03` pinned at 0.9731 Å and **`H03···N1x` collapsed to 1.334 Å regardless**;
(11, 0) then lands at +26.487 with the proton 1.618 Å out. `e` converges the same
point **91.74 kcal/mol lower** with H03 free. The restraint, not the method,
produced that failure - and at the same geometry on the same region, holding
`O01-H03` at 0.970 Å leaves the ring-opened species **50.16 kcal/mol** above the
one that lets the proton go.

**What this does not change.** ¶394's ordering stands: protonating first, at the
intact ring, is still the cheaper entry (≥ 20.60 against ≥ 42.29 here). ¶404 shows
the cleavage-first branch *also* terminates in this transfer once H03 is free -
not that it is the preferred one. All GFN2 (¶378/¶379); the **1.006 Å** is
geometry and is the part that carries the conclusion.

## Supports
- [[question-what-protonates-the-leaving-nitrogen]]

## Refutes
- [[the-metal-can-both-carry-the-nucleophile-and-stabilise-the-leaving-nitrogen]]

**Scope of that refutation.** It is measured on the `attackmin_w` lineage, where
the zinc keeps the nucleophile-derived oxygen and gives up the nitrogen rather
than holding both. ¶283's claim was made for the **crystal-derived pose**, which
has never been equilibrated, so this does not close that route - it shows the
dual role failing on the one surface where it has been driven.
