---
type: observation
status: supported
evidence: ours
entries: [¶354, ¶404, ¶409, ¶432, ¶433]
checked: [¶433]
---

# The acid's proton reaches N1x only while D:2550 is in the QM region, and not at any of 96 points without it

Measured 2026-12-21 on `scan_ringopen_d129` (job 34954374, 495 min, all 96
points, **0 unconverged**) against `scan_ringopen_d`. The two surfaces are the
same 12 x 8 grid in C4x-N1x against O01-H03, the same driven coordinates, the
same twelve monitors, differing in exactly two declared keys: the QM region
(129 atoms, `*qmreg_michrks`, against 132, `*qmreg_michrks_w`) and the matching
start geometry (¶432).

    points where H03 is bonded to N1x (< 1.30 A)
      ringopen_d     132 atoms, water QM    70 of 96    min H03-N1x 1.004 A
      ringopen_d129  129 atoms, water MM     0 of 96    min H03-N1x 2.146 A

Down the i1=0 column, where the amide is held intact, the two agree within
~3 kcal/mol for three rows and then part:

    i2  O01-H03   132: rel / H03-N1x     129: rel / H03-N1x
     2    1.29     17.8  /  2.564         14.8  /  2.357
     3    1.45   **20.6** / **1.130**     32.1  /  2.260
     7    2.10      6.0  /  1.029         30.7  /  2.434

On 132 the proton crosses and the energy falls to 6.0. On 129 it never crosses
and the energy sits at ~31-33 across four rows, which is the cost of stretching
O-H with no acceptor reached and **not a barrier to anything**. No point on
either surface puts H03 on `O4x` or `O3x`, so ¶380's carboxylate relay is not
the alternative; the proton goes nowhere.

## The water's position is not what changed - its treatment is

    case                      O01-H03  H03-N1x  H03-O(wat)  O(wat)-N1x
    132 at transfer   i2=3     1.456   **1.130**   2.163       3.098
    129 same point    i2=3     1.454     2.260     5.081       3.043

`O(wat)-N1x` is **3.098 against 3.043** - the same place relative to the leaving
nitrogen to within 0.06 A whether the water is QM or MM. At the moment of
transfer the new N-H donates a **2.16 A** hydrogen bond to the water's oxygen.

**Hypothesis, not settled here:** electrostatics alone should favour the
transfer, since TIP3P's oxygen carries -0.834 at 3.0 A from a developing N-H+,
so the missing ingredient is the water's ability to reorganise - the
polarisation and charge-transfer part of that hydrogen bond - rather than its
field.

## A spectator as a donor is not a spectator as an acceptor

¶354 put `D:2550` in the region as *"the candidate proton donor"*. ¶404 measured
that it never donates - H1-N1x 2.388-2.923 A across all 96 points of
`ringopen_e`, never transferring - and ¶409 read that as a demonstrated
spectator and removed it, predicting its removal *"should move the barrier
little"*. **The measurement stands and the inference does not.** ¶409 also
justified going waterless with a measurement about the *metal* spheres, *"neither
metal carries a water inside 3.0 A"*, and `D:2550` was never in the region as a
metal ligand.

## The run validates itself against this project's earlier 129-atom work

Row i2=0, the proton held on O01, ends at **53.0 kcal/mol**; ¶369's `ringopen`,
the 129-atom 1D cleavage scan, gave **53.03** monotone. Same region, same number
to 0.03 kcal/mol, two different sections - so the 129-atom region is behaving as
it did before and the divergence is specific to the proton transfer.

## The water was never justified for this route (¶434)

The donor here is the catalytic hydroxide - `C:2` is `OH`, and
`ringopen_d`'s driven coordinate is `[C:2:O01, C:2:H03]`, ¶394's
*"nucleophile-derived hydroxyl's own proton"*. `D:2550` is a separate bulk
water and is not the donor on this surface.

It is in the region by **inheritance**. ¶354 created `*qmreg_michrks_w` as
*"the candidate proton donor for the leaving nitrogen"* for `ringopen_h`,
which drives the water's own proton, justified because *"MM cannot break an
O-H bond"*. `ringopen_d` changed the donor and kept the region, because its
`same_as` against `ringopen_h` excepts only `[atoms2, end2, points2,
monitor]` - **not `qm_residues`** - so the gate required the inherited
region. ¶354's reason is about a donor, and here the water does not donate.
**So this node records that the water is load-bearing, not that it belongs.**

## Narrowed to the transition region (¶436)

`acidmin129` and `acidmin132z` (jobs 34972172/34972173) re-minimised
`ringopen_d`'s transferred geometry with `D:2550` in **MM**, and both
converged with **H03-N1x 1.130 -> 1.004 A** and **C4x-N1x 1.4855 -> 2.69 A**:
the proton stays on the nitrogen and the ring opens spontaneously, with the
water classical. So **the product needs nothing from the water and neither
does the cleavage past it** - the whole requirement is in the region between,
which is also where ¶398 has def2-SVP and GFN2 disagreeing about the shape of
this step. The two runs agree to 0.008 A, so `D:3095` in QM rescued nothing
either: the requirement is not "an acceptor" in general.

## What this does not say

It does not say the transfer is physically impossible without that water - only
that it does not occur at GFN2 with the water held at MM. A real solvent shell
is not one water, and nothing here measures what a second or third would do.

It also does not touch the **def2-SVP** reading: ¶398 moved the column maximum
off i2=3 and showed the proton **in flight** at i2=2 is the top of the climb at
22.978 kcal/mol. Both surfaces here are GFN2 only.

## Supports
- [[question-what-protonates-the-leaving-nitrogen]]

## Supported by
- [[the-formed-acid-protonates-n1x-once-the-ring-opens]]
