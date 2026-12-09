---
type: observation
status: supported
evidence: ours
entries: [¶394]
checked: [¶394]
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
similar on both routes, which is what ¶384 showed it is not. def2-SVP on the
i1=0 column is the measurement that would settle it.

**20.60 is a lower bound**, not a barrier: the transfer falls inside one grid
step, there is no saddle optimisation, no frequencies and no IRC
([[no-reaction-coordinate-has-ever-been-computed]]). Unlike the refinement ¶386
withdrew, a finer grid **would** help here, because the event runs along the
coordinate this grid drives.

## Supports
- [[question-what-protonates-the-leaving-nitrogen]]
- [[thesis-mechanism-differs-from-canonical-b3]]
