---
type: claim
status: supported
entries: [¶235, ¶308, ¶332, ¶341, ¶344, ¶346, ¶347, ¶357, ¶367, ¶369, ¶370]
checked: [¶344, ¶347, ¶369]
---

# Leg 1's barrier is scored along the scan, and no freely optimised structure enters it

¶332 asked what environment the published barrier is scored in, and carried it as
an open decision for ten entries. **¶344 settled it by measuring where the
contaminating energy lives**, which is the one thing nobody had done: every
argument for freezing an outer region is an argument about *distance* from the
active site, and the distance had never been measured.

## The measurement

`docs/csr/shell_shift.py` on the two pairs that bracket the problem, 47,979 atoms
each, binned by distance from Zn1. `sum d²` is where the strain is:

    shell/Å       scan_00 → scan_11      scan_11 → saddle1 final
                  (chemistry moves)      (chemistry FIXED at 2.02 Å)
     0-3                  10.32                     0.00
     3-6                   5.11                     0.01
     6-8                   1.76                     0.18
    8-12                   0.75                   **1.55**
    12-16                  0.28                     0.03
    >16                   0.000                    0.000
    -------------------------------------------------------
    inside 6 Å              85%                     0.6%
    in 8-12 Å                4%                      88%

**Radially inverted.** The reaction moves the active site and decays outward; the
free optimisation moves a hydrophobic cluster 8.8-10.4 Å out - Trp21 0.517 Å,
Leu42 0.136, Phe18 0.105, Asn41 0.062 - while **every reacting atom holds under
0.031 Å**: the nucleophile 0.014, the zinc 0.010, His164 0.010, Ser186 0.017,
Asp92 0.027, His88 0.006. The 46,160 atoms beyond 16 Å moved exactly 0.000 Å in
both comparisons, which is the frozen set and an independent check that the atom
ordering is consistent.

## Why that settles it

The far field **does not move with the reaction**: at most 0.246 Å in the 8-12 Å
shell across the whole 1.60 Å change in the coordinate, against 1.657 Å inside
3 Å. So whatever MM strain it carries is the same at both ends of the scan and
**cancels in the difference by construction** - a displacement measurement, not
an assumption about cancellation. A free optimisation releases that strain at one
point only, which is the entire defect behind `saddle1` finishing 6.38 kcal/mol
below its own reactant ([[our-stage-energies-are-not-on-a-common-surface]]).

**¶347 TESTED THIS AND IT HELD.** The barrier's MM term came out
**-3.887 kcal/mol - 17.1% of the barrier, 14.6% of the QM term** - against
`saddle1`'s 18.41, which exceeded the barrier it sat in. And `shell_shift.py` on
scan_01 → scan_15, the pair ¶344 never measured, gives **96.2% of the squared
displacement inside 8 Å**, 3.1% in 8-12 Å, and exactly 0.000 Å beyond 16 Å -
the same radial shape as to the top, so the far field does not move with the
reaction anywhere on leg 1.

So the fix is to stop differencing a freely optimised point against a scan point,
not to freeze anything. A frozen-splice construction is what ¶332 itself flagged
as introducing its own bias, and it would be solving a problem the scan does not
have. ¶235 reached the same conclusion one stage down, choosing `actradius: 0`
because "the frozen term is a constant".

It also meets the literature on the literature's own terms. Ryde (JCTC 2017, 13,
5745) is explicit that the irrelevant term is the distant one; ours is 9-12 Å out.
Calixto (JCTC 2017, 13, 5486) measures the cost of freezing outside a 6.00 Å free
region at 0.8 kcal/mol average, 1.6 maximum, and the chemistry here is inside
6 Å while we free 8.

## What it specifies

    reactant      `scan_01`, -0.293 kcal/mol - the profile's own lowest point,
                  with `scan_00` scored too so the reference is visible
    maximum       `scan_12`, O01-C4x 1.8852 Å - **NOT `scan_11`** (¶367, ¶369)
    intermediate  `scan_15`, 0.561 kcal/mol at 1.45 Å, also `ringopen`'s input,
                  verified to 0.065 kcal/mol
    barrier       **24.535 kcal/mol** at wb97x-v/def2-SVP/MM (¶369, the four
                  jobs 34018940/41/42/43 that completed ¶347's grid), and
                  **30.133** at wb97x-v/def2-TZVPD (¶369, job 34026546), which
                  is `docs/qm-levels.md` step 4 and the publishable one
    not steeper   ¶347's "GFN2 gave 14.53, so DFT is 1.563× steeper" is
                  WITHDRAWN as a framing (`retractions.md`): GFN2 peaks at
                  scan_11 and DFT at scan_12, so a ratio of their maxima is a
                  ratio of two numbers measured at two different geometries
    reference     immaterial: 22.706 from `scan_01`, 22.739 from `scan_00`,
                  a 0.033 spread, and the GFN2 ordering flipped - the
                  reactant region is FLAT at DFT (¶347)
    level         identical across all four and therefore INHERITED, never
                  stated per section: a barrier is a difference

## What it costs, and what it retires

The barrier is a potential-energy barrier from **adiabatic mapping**, not a
saddle verified by frequencies: ¶308's "the maximum of a driven scan is not a
transition state" stands and becomes a limitation to state
([[no-reaction-coordinate-has-ever-been-computed]]). ¶308's "it is a total, not a
QM energy" is answered - that was ¶332's question. ¶308's "not quotable at this
level of theory" is what the single points are for.

Retired for leg 1: the `ts` stage, as the wrong instrument rather than an
unconverged run; the frozen-splice construction; and `qm-levels.md` step 3's DFT
re-optimisation of each stationary point, which is itself a free optimisation and
inherits the same defect. **That last is a departure from the documented sequence
and is stated as one.** Also retired, having already been withdrawn for other
reasons: ¶340's free reactant minimum and ¶342's reverse scan.

Unchanged: report a potential-energy barrier as one and **never set it beside a
free energy**. CphA's ~14 kcal/mol is a PMF, and Melia 2015 measures PE − FE at
6.3-13.2 kcal/mol in that same enzyme.

## What ¶347 leaves open

**¶347's 22.71 was measured off the maximum, and step 4 has now run.** The
def2-SVP grid was completed in ¶369 and the profile has a clean single top at
**`scan_12`, +24.535**, monotone up to it and monotone down after: scan_10
+19.933, scan_11 +22.706, **scan_12 +24.535**, scan_13 +22.955, scan_14 +19.844,
scan_15 +15.306. So 22.71 was a **lower bound** taken at GFN2's maximum rather
than DFT's, which is the ¶367 correction, and the two points ¶367 could only
mark provisional came back identical to their provisional values.

`docs/qm-levels.md` step 4 - single points at a larger basis - is therefore
closed: **30.133 kcal/mol at wb97x-v/def2-TZVPD**, `tz12` against `tz01`
(¶369). `tz11`'s 28.01 was the same off-maximum error one basis up, and the
+2.12 the top gained from scan_11 to scan_12 at def2-TZVPD tracks the +1.83 the
def2-SVP series gave for the identical move, which is the consistency check that
makes the pair believable rather than two separate numbers.

**And 30.133 is an UPPER bound, which has to be said whenever it is quoted.** It
is a DFT energy on a GFN2 geometry, and the two surfaces differ by 8.18-14.45
kcal/mol along this path - growing monotonically as the bond forms, so not an
offset that referencing removes (¶367, ¶369) - which means relaxing on the DFT
surface can only lower the top. Against it, the grid
spacing is 0.145 Å, so the true path maximum lies within ±0.0725 Å of scan_12
and is at least as high as measured - a smaller push the other way. "About 30,
upper-bounded" is the defensible statement; "30.133" alone is not.

**And the tetrahedral intermediate is a separate question from the barrier.**
`scan_15`'s MM term is **-13.586 kcal/mol, 88.8% of that point's total**, and the
movers are first-shell - the nucleophile 2.003 Å, a water 1.652 Å at 2.79 Å
from Zn1, Ser186 1.078, Asp92 0.962. That is Sun & Ryde's *other* branch:
chemistry described by MM. **¶349 tested that and it is NOT the explanation:**
the two waters involved are **second shell, not ligands** - never closer than
2.507 Å against 6NC5's crystal 2.14 Å, and one of them leaves the shell
entirely ([[the-waters-near-zn1-are-second-shell-not-ligands]]), so the QM region
needs no water and leg 1 needs no re-run. What ¶349 did find is a discrete
**0.574 Å hop** of that water between scan_09 and scan_10, invisible in the
energy profile: Ryde's local-minima problem at close range, which this node's
far-field argument does not cover, and which belongs in the paper as a
limitation. The MM term's origin is still a
question about the region and not about the barrier, since `scan_11`'s MM term is
3.9 rather than 13.6. The intermediate itself moves from 0.854 kcal/mol at GFN2
to **15.306** at DFT, its well below the top shrinking 13.676 → 7.400.

## What this does not say

It does not say the scan's points are relaxed - they are not, and `saddle1`
measured by how much. It says the unrelaxed part is far-field and common to them,
so it cancels.

**Leg 2 now HAS a barrier to score, which it did not when this node was
written.** `ringopen`'s monotonic 53.03 kcal/mol was the cost of an
un-neutralised amide anion along a coordinate that forbade the proton to move,
not the absence of a barrier (¶369). On `ringopen_i`'s surface - the same ring
opening with the proton free - the ridge is **+9.72 kcal/mol** above the relaxed
reactant basin at GFN2, and the ring-opening-first corner of that same surface
costs +52.67, reproducing `ringopen`'s own 53.03 to within 0.4 kcal/mol. Leg 2's
DFT pair `rbar11`/`rbar41` (¶370, jobs 34111732/33) is at
`wb97x-v/def2-svp` on the same region and charge, so it is directly comparable
with the +24.535 above. **Its bound runs the opposite way**: the ridge is one
grid point at 0.282 Å spacing, so leg 2's barrier is a LOWER bound while leg 1's
is an upper one, and a comparison that does not say so is not a comparison
([[question-what-protonates-the-leaving-nitrogen]]).

## What ¶351 adds: the number has a sign

The geometry along the scan is a real carbonyl addition - approach angle
40.4 → 107.3°, the scissile carbon pyramidalising past tetrahedral to 323.6°,
the zinc releasing the nucleophile and taking the oxyanion
([[the-driven-attack-reaches-a-burgi-dunitz-angle-and-a-tetrahedral-carbon]]).
So the path is the right path. But the hydroxide pays 2.8 Å of travel and 67° of
angle correction to get there, from a reactant whose body sits 6.11 Å from
7UHI's experimental mode, and that reorganisation is inside the barrier.

**The barrier is therefore an upper bound, not a central estimate** - for this
reason as well as the GFN2-geometry one above - which is consistent with ¶334
placing it at the top of Ryde's 24-study spread and above Lai 2025's NDM-1
18.62. (¶351 said this of 22.71; it holds of **24.535** and **30.133**, and
more strongly, since both are higher.) A better-anchored Michaelis complex should give a lower
barrier on the same mechanism.

## Supported by
- [[the-driven-attack-reaches-a-burgi-dunitz-angle-and-a-tetrahedral-carbon]]
- [[the-waters-near-zn1-are-second-shell-not-ligands]]
- [[far-field-environment-energy-is-not-part-of-the-barrier]]
- [[our-stage-energies-are-not-on-a-common-surface]]

## Supports
- [[no-reaction-coordinate-has-ever-been-computed]]
