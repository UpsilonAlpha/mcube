---
type: observation
status: supported
evidence: ours
entries: [¶380]
checked: [¶380]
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

Kalita et al., ACS Catal 2026, 16, 21177, test exactly this on **L1, a B3** -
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

**Whether a concerted route is cheaper is unsampled.** Neither grid drives
`O01-H03` itself: `ringopen_i` drives arrival at N1x and finds the carboxylate,
`ringopen_h` drives a water. A surface in C4x-N1x against O01-H03 is what would
settle it.

## Supports
- [[question-what-protonates-the-leaving-nitrogen]]
