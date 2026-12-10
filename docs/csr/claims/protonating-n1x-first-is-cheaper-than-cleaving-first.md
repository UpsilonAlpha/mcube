---
type: observation
status: supported
evidence: ours
entries: [¶394, ¶398]
checked: [¶394, ¶398]
---

# Protonating N1x first costs half as much as cleaving first, and makes the cleavage barrierless

Measured 2026-12-09 on `scan_ringopen_d`, the 12 x 8 surface in **C4x-N1x
against O01-H03** that [[the-formed-acid-protonates-n1x-once-the-ring-opens]]
asked for in its own closing paragraph. Job 34328151, 96 points, 93 converged,
GFN2 on the 132-atom `*qmreg_michrks_w` region.

Down the **i1=0 column, where C4x-N1x is held at 1.4861 Å - the amide intact**:

    O01-H03    H03-N1x    GFN2 rel    H03 is on
     0.9703     2.465       0.00       O01
     1.2931     2.564      17.81       O01
     1.4545   **1.130**  **20.60**   **N1x**
     2.1000     1.029       5.98       N1x, a proper N-H

The proton crosses inside one 0.1614 Å step **at a closed ring**, and the i2=3
row then runs 20.60 -> -13.58 kcal/mol with **no interior maximum**: once N1x
carries the proton, the ring opens downhill.

    protonate then open    >= **20.60**
    open then protonate    >= **42.31** on this grid's own i2=0 row,
                           >= 47.88 on `ringopen_h`, >= 60.32 at def2-SVP

## Why it matters

Canonical di-zinc B3 generates N1x- and stabilises it on Zn2
([[canonical-b3-puts-the-carboxylate-and-the-leaving-nitrogen-on-the-same-metal]]),
and CSR-1 has no Zn2 ([[csr1-is-mono-zinc-with-zn2-vacant]]). **On this route
the anion is never formed**, so that job is bypassed rather than substituted.
The metal is correspondingly not asked to let go: **Zn-N1x is 3.901 Å at the
reactant and 3.651 Å at the top of the climb**, against the 3.901 -> 4.832
retreat ¶381 measured on the cleavage-first row.

**Asp92 and the second water are both idle here.** Asp92 OD1-H03 holds at
4.94-6.93 Å and OD2-H03 at 3.57-5.25 Å; `D:2550:H1`-N1x sits at 2.51-2.73 Å
and never moves. So this surface **cannot** speak to
[[question-does-restraining-asp92-lower-the-barrier]].

## What it does not say

**The ordering is not established, only indicated.** Both numbers are GFN2, and
¶384 measured GFN2 understating this same surface by **12.4 kcal/mol** at i1=9
(+47.881 against def2-SVP's +60.318). The comparison holds only if that error is
similar on both routes, which is what ¶384 showed it is not.

**¶398 RAN THAT MEASUREMENT AND IT DOES NOT SETTLE THE ORDERING - IT MOVES THE
MAXIMUM.** Three def2-SVP single points (34406720-22, wB97X-V/def2-SVP, same
132-atom region, charge 2, 520 electrons, referenced to `hbar00` under ¶393's
licence) complete the i1=0 column:

      i2   O01-H03   H03-N1x   def2-SVP      GFN2       diff
      0     0.9703    2.465      0.000      0.000     +0.000
      1     1.1317    2.525      1.079      3.723     -2.644
      2     1.2931    2.564   **22.978**   17.812     +5.166
      3     1.4545  **1.130**   12.612   **20.599**   -7.987

  * **The column maximum is i2=2, not i2=3**, and the proton-arrived structure
    sits **10.366 kcal/mol below it**. The table at the head of this node reads
    20.60 as the top of the climb; at def2-SVP it is not. i2=2 is the proton **in
    flight** (pulled off O01, not yet at N1x) and i2=3 is **arrived** - which is
    the shape a proton transfer should have, so GFN2's shape is the suspect one.
  * **So the ≥ 20.60 above is not this route's barrier, and 22.978 is not one
    either.** The i2 = 2->3 step crosses a **1.434 A discontinuity** in H03-N1x;
    the saddle lies inside that step, off the grid. This node's own "20.60 is a
    lower bound, not a barrier" was right, and is now right for a second reason.
  * **The ordering stands, still only indicated, and ¶398 does not improve it.**
    20.60 vs 42.31 is GFN2 against GFN2 on one grid and ¶398 touches neither
    number. **No def2-SVP point exists anywhere on the cleavage-first column**,
    so 22.978 may not be set against 42.31 - different levels. What can be said
    is that the largest GFN2 error measured on this surface (12.4) is smaller
    than the 21.7 GFN2 margin.
  * **And ¶384's error is not a direction.** Along this one column the def2-SVP
    minus GFN2 difference runs **-2.644, +5.166, -7.987** - both signs, so no
    offset corrects it, and it misranks two adjacent points by 10.4
    (`retractions.md`). The sentence above about "that error" having a size on
    this surface should be read as one measurement at one geometry.
  * **What was bought:** three points. The DFT shape is resolved for **i2 <= 3
    only**, as single points on GFN2-optimised geometries.

**20.60 is a lower bound**, not a barrier: the transfer falls inside one grid
step, there is no saddle optimisation, no frequencies and no IRC
([[no-reaction-coordinate-has-ever-been-computed]]). Unlike the refinement ¶386
withdrew, a finer grid **would** help here, because the event runs along the
coordinate this grid drives.

## Supports
- [[question-what-protonates-the-leaving-nitrogen]]
- [[thesis-mechanism-differs-from-canonical-b3]]
