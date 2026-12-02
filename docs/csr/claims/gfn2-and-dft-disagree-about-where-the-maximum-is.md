---
type: observation
status: supported
evidence: ours
entries: [¶188, ¶359, ¶361, ¶367, ¶369]
checked: [¶188, ¶198, ¶361, ¶369]
---

# GFN2-xTB and DFT disagree at this site, including about where the maximum is

Three independent measurements, on three different quantities. Any one of them
would be an argument; together they settle that **GFN2 energies are not
quotable here, while GFN2 geometries remain usable as a path to score with
DFT** - which is the architecture leg 1 and leg 2 both run on.

## 1. Along the reaction profile: 8.18 to 14.45 kcal/mol, and growing

Every `scan_attack` point scored at wb97x-v/def2-SVP against its own GFN2
energy, both relative to `scan_01` (¶367, ¶369):

    point     O01-C4x     GFN2        DFT      DFT - GFN2
    scan_00    3.6259    +0.293     -0.033        -0.33
    scan_01    3.4809     0.000      0.000         0.00
    scan_10    2.1752   +13.761    +19.933        +6.17
    scan_11    2.0302   +14.530    +22.706        +8.18
    scan_12    1.8852   +13.792    +24.535       +10.74
    scan_13    1.7401   +11.044    +22.955       +11.91
    scan_15    1.4500    +0.854    +15.306       +14.45

The discrepancy is not an offset - it **grows monotonically as the bond forms**,
which is why it cannot be cancelled by referencing.

## 2. The position of the maximum

**GFN2 peaks at `scan_11`; DFT peaks at `scan_12`.** The two methods do not
agree on which geometry is the top of the barrier. This is the measurement that
cost something: ¶347's 22.71 and ¶357's 28.01 were both taken at GFN2's maximum
and were therefore lower bounds, corrected in ¶367 and closed in ¶369
([[the-barrier-is-scored-along-the-scan]]).

It also kills a convenient framing. "GFN2 gave 14.53, so DFT is 1.563× steeper"
is withdrawn: a ratio of two maxima measured at two different geometries is not
a ratio of anything.

## 3. The O1x coordination change: dd = -5.92 kcal/mol

The cluster benchmark (P1, open since ¶9, built ¶188, read ¶361). Four
single points on the same two geometries, O1x on and off the zinc:

    GFN2   E_off - E_on   -14.668 kcal/mol
    DFT    E_off - E_on    -8.752 kcal/mol
    dd                     **-5.92**

**¶188's own sign convention was inverted and `retractions.md` records it.**
It read "negative dd means GFN2 stabilises the O1x-bound form, i.e. it
over-coordinates". The reverse is true: over-coordination makes dd **positive**
(toy case - GFN2 prefers `on` by 1.0, DFT by 0.5, so dd = +0.5). So the measured
**-5.92 means GFN2 UNDER-binds O1x**, and ¶188's reading of its own number
would have been the exact reverse of the truth.

Two further corrections this node depends on and does not repeat: the clusters
are **51 atoms, C15H25N5O5Zn, charge 0** (¶198), not ¶187/¶188's "net -1 with a
~15-atom substrate fragment"; and the individual brackets are **not** binding
energies and must not be quoted as such.

The consequence for `md_eq5`'s 97.9% O1x occupancy is that it is an **MM**
artefact: GFN2 does not hold O1x on the metal more tightly than DFT does, so
whatever put it there was the force field.
([[gfn2-overstates-the-metal-coordination-preference]],
[[question-does-gfn2-over-coordinate-the-zinc]])

## What this closes off

**Kalita et al.'s DFTB3 sampling protocol cannot be transplanted here.** Their
semiempirical layer reproduced their DFT reference to ~0.5 kcal/mol, which is
what licensed using it for sampling. Ours is out by 8-14 on the profile and
disagrees about the location of the top, so the same construction would not be
the same construction.

## What it does not say

It does not say GFN2's geometries are wrong - that is a separate question and
this measures energies on fixed geometries. It is the reason every quoted
barrier in this project is a DFT single point on a GFN2 path, and the reason
each one carries an upper-bound caveat: relaxing on the DFT surface can only
lower a top located on someone else's surface.

## Supports
- [[the-barrier-is-scored-along-the-scan]]
