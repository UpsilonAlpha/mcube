---
type: question
status: open
entries: [¶107, ¶191, ¶204, ¶207, ¶352, ¶353, ¶356, ¶357, ¶369, ¶370, ¶378, ¶379, ¶380, ¶394, ¶398, ¶399, ¶400, ¶401, ¶402, ¶403, ¶404, ¶405, ¶407]
checked: [¶107, ¶204, ¶352, ¶353, ¶356, ¶357, ¶369, ¶380, ¶394, ¶398, ¶402, ¶403, ¶404, ¶405, ¶407]
---

# What protonates the leaving nitrogen, with no Zn2 to stabilise it?

## ¶402: THE ACID WAS NEVER CHOSEN OVER A WATER, AND THE CANDIDATE SET IS SHORT
## BY TWO - ONE OF THEM INSIDE THE SUBSTRATE

**How the acid became the donor, from this project's own record.** ¶354 picked
`HOH D:2550` on a stated criterion and put it in QM (129 -> **132 atoms**).
¶369 then ran both hypotheses on the same grid shape: the acid's surface
converged 72/72 and the water relay's **broke** - a 70.6 kcal/mol step between
adjacent points 0.12 Å apart - and ¶369 recorded the right verdict,
*"untested, not refuted"*. ¶380 re-read that step and it **is** the acid
transferring, **with the water coordinate untouched at 2.5956 Å across both
points**. So the comparison never happened; the water grid's failure was the acid
firing unasked.

**That is better evidence than it sounds, and it is evidence about one thing
only.** In three surfaces the chosen donor water sat in the QM region, 2.6 Å
from N1x, free to move, and did not move. **Identity among the waters we
included: measured.** Completeness: not. No water-mediated route to N1x has a
computed barrier on this system - not a high one, not any - and the route both
meropenem papers conclude is a water that **diffuses in**, which a relaxed scan
on a fixed QM region cannot produce (¶207's fourth reason the field uses PMFs).
Every census we have is on a **reactant**; both papers put the donor's approach
in the **intermediate**, Kalita's waters going ~6 Å from Zn1 in ES to **~3 Å in
EI**.

**Two candidates that are in our own structures and have never been tested.**
Canonical metals carried into ¶235's def2-SVP QM/MM frame (two independent fits
agreeing to 0.485-0.502 Å):

  * **`HOH D:3095` is on the canonical donor's position.** 1.24 Å from 5B15's
    bridging water, 1.32/1.73 Å from canonical Zn1, and bound to our own metal
    at 2.24 Å. The node
    [[no-donor-reaches-the-leaving-nitrogen-along-the-ring-opening]] calls its
    arrival *"on the wrong side"*; in canonical coordinates it is the side
    Kalita's, Tripathi & Nair's and Das & Nair's donor water binds on. 5.01 Å
    from N1x **in the reactant**.
  * **`HOH D:3171` is on the canonical Zn2 position** (1.90/2.07 Å), also on the
    metal at 2.09 Å, 5.00 Å from N1x. Both waters survive the QM/MM
    optimisation, so neither is an MM artefact.

**And the nearest proton donor to N1x in both local frames is meropenem's own
6α-hydroxyethyl** - 3.399 Å at 103.8° (DFT QM/MM), 3.502 Å at 95.7° (NVT
endpoint) - **nearer than the nucleophile's own H03** (4.147 / 5.307), with
Lys226 outside 6 Å for the fifth time. ¶352 excluded that group in a parenthesis
*"(recedes 3.449 -> 4.024 Å)"*, which is the exact defect ¶353 flagged, ¶357
withdrew for H03 and ¶380 wrote up as *"'recedes' is the frozen proton"* - **one
table row above it, never applied to it** (`retractions.md`). Kalita's cheapest
branch of all is a **6α-hydroxyethyl rotation at 6.3 ± 0.3 kcal/mol**, on a
substituent meropenem shares, reaching Lisa's second anionic intermediate.

**¶403: THAT SURFACE RAN - `ringopen_e`, job 34504745; see ¶404 below for what
it found.** The user,
*"Yes, scan it"*. It is `ringopen_d` with **two keys changed** and the `require`
block says so: `same_as ringopen_d except [atoms2, monitor]`, which the gate
checked as *"13 keys compared, 2 differ"*. Same 132-atom region (**confirmed
`[INFO] QM atoms: 132`** in the job's own output), same input structure, same
columns (C4x-N1x 1.486 -> 2.800 Å, 12 points), same window - rows O1x-H5x 0.963
-> 2.100 Å in 8, stepping **0.1624 Å against `ringopen_d`'s 0.1614**. **The only
difference between the two surfaces is which proton is driven**, which makes
this the controlled comparison the acid never had.

**Fixed before the result arrives.** `end2` 2.10 brings the proton to ~1.65 Å of
an acceptor that starts **3.75 Å from the donor oxygen**, so a formed N-H is NOT
what this can show - reaching 1.0 Å would need `end2` ~2.75, which is ¶386's
rule broken. Below ~1.3 Å the transfer completes; 1.4-2.0 Å is a hydrogen bond
and no transfer; above ~2.5 Å the proton went elsewhere and the monitors say
where. **And `[C:2:H03, C:1:N1x]` is the validity control**: the acid transfers
by itself on the shared i2=0 row (¶380), so if it does so here this surface has
measured the acid again and says nothing about the hydroxyethyl. GFN2
throughout, so a shape and a ranking, never a barrier (¶378/¶379).

## ¶404: ONE CANDIDATE CLOSED, THE CONTROL FIRED, TWO WATERS STILL UNTESTED

`ringopen_e` finished 11 Dec 2026 in 6 h, **96/96 points converged** against
`ringopen_d`'s three failures on the same shape. Both pre-registered readings
returned, and they returned opposite answers:

- **The 6α-hydroxyethyl is OUT, now on the merits.** Minimum `H5x···N1x` over
  all 96 points **2.631 Å**; on the only row where the nitrogen is unprotonated,
  **3.462 → 3.726 Å and receding**; and at the far row the pulled proton has no
  acceptor at all (N1x 2.72, O01 3.00, O4x 4.47, O3x 6.03 Å). Pulling it off its
  oxygen costs **+38.84 kcal/mol monotonically with no turnover** - a dissociation,
  not a transfer.
- **The validity control fired: the acid transferred by itself**, on the shared
  i2=0 row, at C4x-N1x 2.6806 Å, `H03···N1x` 2.666 → **1.006 Å**, **-55.60
  kcal/mol**, with the rival free in the same region 3.5 Å away
  ([[the-formed-acid-protonates-n1x-once-the-ring-opens]]).
- **`HOH D:2550` untouched a fourth time**: `H1···N1x` 2.388-2.923 Å across all
  96 points, never shorter.

**The limitation is the pre-registered barrier reading.** `scan.py` walks the grid
serpentine, so the N-protonated branch found at (10, 0) was carried into every
later point: `H03···N1x` is 1.005-1.036 Å at all 84 points of rows 1-7, **including
at the closed ring**. Those rows therefore price the hydroxyethyl against an
already-protonated nitrogen, which is not the question. **The hypothesis is
refused on row 0 and on geometry, not on an energy** - and ¶403's declared hazard,
that `end2` 2.10 could not show a formed N-H, never bound, because the proton
never went that way.

**So this question is better supported and not answered.** ¶402 named two more
candidates, `HOH D:3095` on canonical Zn1's donor position and `HOH D:3171` on
canonical Zn2, and the gap that made them candidates: **no census of ours had
ever been taken in the intermediate**, where both meropenem papers put the
donor's approach. ¶405 closes that gap - see below.

## ¶405: THE CENSUS IN THE INTERMEDIATE EXCLUDES BOTH OF ¶402'S WATERS

Taken on `ringopen_d`'s i2=0 frames, where `O01-H03` is held and the nitrogen
therefore never gets a proton - the EI analogue - with `donors_near.py`'s
definitions verified first against its own recorded output on `scan_ringopen`
(all four rows of
[[no-donor-reaches-the-leaving-nitrogen-along-the-ring-opening]] reproduced to
the last digit). **No compute: the structures were already on disk.**

    C4x-N1x        1.486   2.083   2.322   2.561   2.800
    D:3095  O-N1x  5.092   5.415   5.562   5.514 **6.228**
    D:3095  O-Zn   2.516   2.567   2.546   3.097 **4.056**
    D:3171  O-N1x  6.528   6.740   6.863   8.908   8.458
    D:2550  O-N1x  3.156   3.033   3.013 **2.860** 2.875
    D:2550  H1-N1x 2.595   2.450   2.418 **2.399** 2.440

**`HOH D:3095` retreats 1.14 Å from the nitrogen and falls 1.54 Å off the metal
as the ring opens**, and never enters the 6 Å census in the intermediate at all;
`D:3171` is worse on every count. The water Ackerman & Gatti's criterion picked,
`D:2550`, is the nearest donor at **every** ring-opened frame and improves
monotonically - ¶352's reactant ranking reproduced where the papers take theirs.
¶402's metal distances for both waters were from the **aspartate** lineage, not
this one (`retractions.md`).

**What is left is not a scan.** The remaining candidate is the one both meropenem
papers actually conclude - **a bulk water that diffuses in** - and no relaxed scan
on a fixed QM region can produce it (¶207). Choosing which water to put in the
region *is* the assumption. `umbrella` and `metadynamics` are the instruments that
could, both already mcube stages, and that is a free-energy surface on 132 QM
atoms: weeks, not hours. **Five candidates eliminated is still not a donor
proven** - it is an intramolecular donor that works
([[the-formed-acid-protonates-n1x-once-the-ring-opens]]) and a solvent route
that has never been sampled.

## ¶401: KALITA READ IN FULL - THEIR ANSWER IS A DIFFUSING WATER, NOT HYPOTHESIS ii

All the numbers this node quotes are in the paper and correct (hypothesis i
**26.2 ± 0.7**, hypothesis ii **14.7 ± 0.4**, ceiling **15.2** from k_cat 43.7
s^-1), and its D120 reading is verbatim right. **But hypothesis ii is not what
they conclude:** *"the direct reaction of EI ... involves a large energy barrier;
the second stage is facilitated by **diffusion of a water molecule into the active
site**"*, and the imine branch goes by a 6α-hydroxyethyl rotation at **6.3 ± 0.3**,
cheaper than the 14.7. Waters sit ~6 Å from Zn1 in ES and **~3 Å in EI**.

**And it agrees with the meropenem literature.** *"in accordance with that
reported by Tripathi and Nair for the hydrolysis of meropenem by NDM-1, in which a
bulk water molecule coordinates to Zn1(2+) and protonates N4 in EI"*. **Two
papers, two enzymes, one answer**, and in both the donor water **binds a metal** -
which is the ¶352 candidate this question named and never pursued: *"the Zn1
coordination position the attack vacates ... where NDM-1's donor water binds"*,
with `HOH D:1902` improving 3.243 -> 2.502 Å and 111.6 -> 127.7° as the ring opens.

**So the donor question is NOT settled in our favour by this paper**, and the
intramolecular route is ours more than theirs. There is also a whole branch
missing from our record: Lisa's **second** anion, protonated at **C-2**, which
Kalita reaches by rotating the 6α-hydroxyethyl - a substituent **meropenem also
has**.

## ¶400: LISA 2017 READ IN FULL - THE ATTRIBUTION WAS WRONG, THE ROLE IS RIGHT

**"Rate-determining" and "rate-limiting" do not occur in Lisa 2017 at all**, so
this question's *"its decay is rate-determining (Lisa 2017; Das & Nair 2017)"* was
mis-attributed on both halves (¶353 had already withdrawn the Das & Nair half).
What the paper does say is that *"Protonation of EI1 is faster than protonation of
EI2 in all MβLs"* - which singles out neither decay as the bottleneck.

**Zn2's ROLE, however, is confirmed and is broader than this question assumed.**
Lisa assigns Zn2 three jobs, verbatim: *"playing a central role in substrate
binding"*, *"in providing electrostatic stabilisation for the negative charge of
**two** ring opened anionic intermediate species"*, and *"activating the proton
donor in one of the productive branches"*. **Two anionic intermediates, not one**
(EI1 = EI_WAT, N-protonated; EI2 = EI, C-2-protonated). So the vacant Zn2 costs
CSR-1 three functions, and this question is about the third.

**And the step Lisa calls slow in mononuclear enzymes is the ATTACK, for a reason
that does not apply to us.** *"The lack of accumulation of the Michaelis complex
in the reaction catalysed by bi-Zn(II) enzymes reveals that the step involving the
nucleophilic attack (ES → EI1) is faster in these enzymes compared to mono-Zn(II)
species"* - because *"the hydroxide moiety bound to the **Zn1** ion ... is lacking
in the mono-Zn(II) variants"*. **CSR-1 has Zn1.** Lisa's mononuclear enzymes are
all Zn2-occupied and it never considers a Zn1-occupied one, so the slow-attack
result does **not** transfer here, and leg 1's 24.535/30.133 is neither agreement
with it nor contradiction of it. Its substrate is **imipenem**; meropenem is
assayed once, on bi-Zn NDM-1.

## ¶398: THE DONOR IS UNCHANGED, BUT THE COST AND ITS LOCATION BOTH MOVE

The def2-SVP column ¶394 asked for has run (34406720-22). On the i1=0 column
the energies are **0.000 / 1.079 / 22.978 / 12.612** against GFN2's 0.000 /
3.723 / 17.812 / 20.599, so **the maximum is at i2=2 - the proton IN FLIGHT -
and the arrived structure sits 10.366 below it.** The transfer itself is
downhill from the top at DFT.

**For this question that is good news about the donor and bad news about the
number.** H03 from O01 is confirmed a third time, now at DFT. But the ≥ 20.60
this question has carried since ¶394 is not the route's barrier, and neither is
22.978: the i2 = 2->3 step crosses a **1.434 A discontinuity** in H03-N1x, so
the saddle is inside one grid step and off the grid
([[no-reaction-coordinate-has-ever-been-computed]]). **The protonate-first vs
cleave-first ordering is untouched and still GFN2-only** - no def2-SVP point
exists on the cleavage-first column - and ¶384's "GFN2 understates by 12.4" is
**not a direction**: on this column the error is -2.644, +5.166, -7.987
(`retractions.md`).

**And the thesis link in this question's last section now has a measurement
against it.** ¶398's charge deletion gives **Arg90 -10.630 and Lys226 +6.632
kcal/mol** on this step - opposite signs, so the two cations do not jointly
assist it, and the one that assists is the one 5-6 A away acting through space,
not the one anchoring the substrate.

## ¶394: AND THE ORDER IS THE OTHER WAY ROUND - THE PROTON GOES FIRST

¶380 closed by naming the one unsampled route: *"A surface in C4x-N1x against
O01-H03 is what would settle it."* `ringopen_d` is that surface and it completed
2026-12-09. **Driving `O01-H03` itself puts H03 on N1x at C-N 1.4861 Å - the
amide intact - for >= 20.60 kcal/mol, after which the ring opens with no
interior maximum.** Cleaving first costs >= 42.31 on the same grid.

**So the donor is confirmed and the cost attribution is inverted**: the price is
the protonation, not the cleavage, and it is less than half. See
[[protonating-n1x-first-is-cheaper-than-cleaving-first]] and `retractions.md`.
**Both numbers are GFN2**, which ¶384 measured understating this surface by
12.4 kcal/mol, so the ordering is indicated and not established.

## ¶380: THE ANSWER IS THE FORMED ACID, DIRECTLY, ONCE THE RING IS OPEN

**And it was already computed.** ¶369 read a 70.6 kcal/mol step on
`ringopen_h` as a failed coordinate and discarded the surface. The two
structures either side of it say otherwise: at i1=9 (C-N 2.5612 Å) H03 is on
O01 at 0.971 Å, at i1=10 (C-N 2.6806 Å) it is on **N1x at 1.007 Å** with
O01-H03 out at 3.606, and the water coordinate never moves. **The step is the
proton transfer**, unforced, exothermic, at the moment the amide opens - which
is Kalita's hypothesis ii on L1 exactly, including its requirement that
cleavage come first ([[the-formed-acid-protonates-n1x-once-the-ring-opens]]).

**The route this question's own `ringopen_i` computes is a different one.** H03
leaves O01 at the first step of coordinate 2 and lands on **O4x, meropenem's own
C3 carboxylate** (C6x-O3x 1.247, C6x-O4x 1.248 Å), where it stays for i2 = 1-3
before reaching N1x at i2=5. Fourteen grid points over i1 = 0, 1, 3, 6, 9, 11:
identical everywhere. So ¶369's preference between the two hypotheses is
inverted - see `retractions.md`.

**Neither grid tested its own hypothesis past row 0,** because the rows
propagate: `ringopen_h` at (i1=0, i2=1) already has H03 on N1x at C-N 1.486 Å.
Every row after the first drives a water proton at an already-protonated
nitrogen.

**What is still open, and it is now a sharper question.** The direct transfer
needs C-N ~2.68 Å, and reaching that with the proton still on O01 costs
**47.881 kcal/mol at GFN2** on an increment series that is flattening (5.91,
3.40, 1.98). So the donor is settled and **the cost is the cleavage, not the
protonation**. Whether a concerted route - proton leaving as the bond breaks -
is cheaper is unsampled: the rectangular grids drive either arrival at N1x
(which finds the carboxylate) or a water, never O01-H03 itself.

## ¶379: THE ROUTE AGREES WITH L1 AND THE **ORDER** DOES NOT

**[RETRACTED ¶380 - both halves. The route our grid computed is the carboxylate
relay, which no source proposes, and the published order is performed unforced
in our own `ringopen_h`. The "no Zn2, so the proton need not wait" inference
goes with it. Kept here because ¶380's correction is only legible beside it.]**

¶378 scored the whole of `ringopen_i`'s C4x-N1x 1.605 Å row at def2-SVP and the
transfer is **downhill by 9.609 kcal/mol over a ripple of 3.825** - essentially
free. Set against the one precedent that is the same chemistry in the same
subclass:

    Kalita 2026, L1 (B3)   intramolecular acid -> N4   ΔG‡ **14.7 ± 0.4**
      [**FAROPENEM, a penem** - ¶399. The barrier could not be found in
       anything readable, and the paper's own headline mechanism is a
       DIFFUSING WATER, not this transfer.]
                           **AFTER amide cleavage**, O-C-N angle free
    Das & Nair 2017, mero  bulk water W2 -> N          **after ring opening**
    Ackerman & Gatti, CphA Wat2 -> N                   **after ring opening**
    `ringopen_i` i1=1      H03 -> N1x, **ring intact**  downhill, ripple 3.8

**The route is literature-backed; the order is ours alone.** Every published
version of this step waits for the amide to break. ¶378's row is at C4x-N1x
1.605 Å with the ring still closed, which is the geometry this section's own
monitor calls *"the 1,3 geometry, 2.474 Å at the start"*.

**And the thesis predicts exactly that difference.** The published order exists
because the anionic intermediate is stabilised and accumulates, and what
stabilises it is **Zn2** - whose decay is rate-determining (Lisa 2017, Das &
Nair 2017). **CSR-1 has no Zn2.** With nothing to hold the anion, the proton has
no reason to wait, so "protonate first, then open downhill" is what a mono-zinc
B3 with an empty Zn2 subsite should do. That is this question's thesis link
turning into a prediction rather than a worry, and it is **kinetically
observable**: no accumulating anionic intermediate means no burst phase.

**The competing explanation is equally live and is not excluded.** A
GFN2-relaxed geometry on a 0.282 Å grid with no sampling can flatten a 1,3-shift
that is not flat, and ¶378's own numbers show GFN2 is **8.7 kcal/mol out** at
this row's product end.

**¶378 also puts a tension inside our own record.** ¶357 retracted ¶352's
exclusion of H03 on two grounds, and the second was that *"the four-membered
ring is what coordinate 1 breaks"* - i.e. the bad 79.6° angle fixes itself once
the ring opens. ¶378 finds the transfer already favourable at i1=1, **where the
ring has not opened**. So either the angle never gated this route, or the
i2=5 geometry is not the transfer it is being read as. ¶357's first ground - that
the angle was measured along a coordinate forbidding the proton to move - is
untouched either way.

**The discriminator is a geometry read and not a job.** This section already
monitors `C:2:O01 - C:1:N1x` and `B:1:ZN - C:1:N1x` at every grid point. If
O01···N1x stays near 2.47 Å across the row, the proton crosses a short strong
hydrogen bond and a low barrier is physical; if **O01-H03 has not lengthened
past ~1.6 Å by i2=5**, what was scored is not a completed transfer and the
-9.609 belongs to something else. **Blocked only on a live Bunya session** - the
code-server session that read the logs has since expired.

## ¶369: HYPOTHESIS ii IS NOW COMPUTED, AND IT IS THE ONE THAT RUNS

Both candidate routes were put on the same grid shape and only one produced a
readable surface.

    route                            surface            ridge (GFN2)
    ii  H03 -> N1x intramolecular    continuous,         **+9.72 kcal/mol**
        (`ringopen_i`, 129 QM at)    72/72 converged
    iii water relay -> N1x           70.6 kcal/mol step   NOT READABLE
        (`ringopen_h`, 132 QM at)    between adjacent
                                     grid points

On hypothesis ii's surface the minimum-energy path is **protonate N1x first,
then open the ring downhill**: the ridge stands +9.72 above the relaxed reactant
basin and the product sits **-14.02** below it. Opening the ring first costs
**+52.67** from the same reference, which reproduces `ringopen`'s independently
measured 53.03 to within 0.4 kcal/mol - so the surface is on the same footing as
the earlier 1D scan rather than a new one, and the 53.03 is confirmed as the
cost of forcing the wrong order.

Hypothesis iii is **untested, not refuted**: its coordinate failed. Two
adjacent points of `ringopen_h`, 0.12 Å apart at fixed H03-N1x 2.596 Å, differ
by 70.6 kcal/mol, so the system dropped into another state partway along the
first row and every row after it sits on that branch. A restrained scan cannot
change by 70 kcal/mol over 0.12 Å. Calling this "hypothesis iii has a high
barrier" would be ¶361's error exactly - asserting what the instrument's own
failure concealed. For contrast, `ringopen_i` ran the same grid shape with all
72 points converged and no step anywhere, so the construction is sound and the
failure is specific to the relay coordinate.

**The 9.72 is not quotable.** It is GFN2, which is out by 8.18-14.45 kcal/mol
along leg 1 and disagrees with DFT about where a maximum even sits. The DFT
pair `rbar11`
(basin) and `rbar41` (ridge) is submitted at `wb97x-v/def2-svp` on the same
region, charge and resources as leg 1's `bar` series, so leg 2's barrier will be
directly comparable with leg 1's +24.535 (¶370, jobs 34111732/33). Both
structures were checked to be the same 47979-atom system first.

**And the two legs' bounds run in opposite directions**, which any comparison
has to state: leg 1's is an UPPER bound (DFT energy on a GFN2 geometry), leg 2's
a LOWER one (the ridge is a single grid point at 0.282 Å spacing). A conclusion
that step 4 is rate-limiting needs a gap wider than that slack.

**This question therefore stays `open` but is no longer uncomputed.** What is
still missing is the DFT number, not a route.

**The candidate-set work below stands as written, and ¶369 explains why it read
the way it did.** Every donor it enumerated was located along a coordinate that
forbade the proton to move; hypothesis ii needed no donor at all.

**STILL OPEN, but ¶352 replaced guessing with a measured candidate set** -
enumerated with `donors_near.py` over both legs rather than monitored, so a donor
nobody had listed could still appear
([[no-donor-reaches-the-leaving-nitrogen-along-the-ring-opening]]).

**In:** `HOH D:1902`, the only contact that improves as the ring opens
(3.243 → 2.502 Å, 111.6 → 127.7°); `HOH D:2550`, nearest throughout but locked at
120°; **the Zn1 coordination position the attack vacates** (Zn-O01 1.782 → 2.361,
¶351), which is where NDM-1's donor water binds; and Ser186 OG-HG, which has the
best angle of anything near the nitrogen at 150.8° and stands 4.016 Å back.

**Out, by measurement:** meropenem's 6α-1-hydroxyethyl (recedes 3.449 → 4.024 Å);
and **Lys226, never inside 6 Å**, which reproduces the ¶107 exclusion below with a
different instrument on different structures.

**BACK IN, and ¶352's exclusion of it is RETRACTED (¶357):** the nucleophile's own
**H03**. ¶352 ruled it out at 2.460 Å and **79.6°** as *"geminal on C4x - a 1,3-shift
through a four-membered ring, and the geometry is intrinsic"*. Both halves fail.
The angle was read along `scan_ringopen`, a coordinate that forbids the proton to
move - the very defect ¶353 flagged for the candidate waters and did not apply
here - and the four-membered ring is **what coordinate 1 breaks**. Kalita et al.
(on **faropenem**, not a carbapenem - ¶399),
ACS Catal 2026, 16, 21177, test exactly this route on **L1, a B3**, as their
hypothesis ii: *"the formed C6-carboxylic acid transfers its proton
intramolecularly to N4"*, free energy barrier **14.7 ± 0.4 kcal/mol**, which they
say is *"below the ceiling of the reported kcat"* (15.2 kcal/mol from 43.7 s⁻¹).
In L1 the transfer happens **after** amide cleavage, with the O-C-N angle free.
`ringopen_i` drives it, and needs no donor water and no new QM region.

**And the aspartate relay is OUT on the literature, not in.** Kalita's hypothesis
i - D120 relaying to the nitrogen - is **26.2 ± 0.7 kcal/mol**, too high, and they
conclude D120 *"is unlikely to be the direct proton donor for N4 protonation"* and
instead *"positions the bridging hydroxide"*. ¶356 had adopted the opposite from
Ackerman & Gatti, which is **CphA, a B2**; that is retracted. Our Asp92 being
ionised is the right state for this step.

**The literature, for our own drug.** Das & Nair 2017 (PCCP, 10.1039/C6CP08769H)
find meropenem's donor is a **bulk water that diffuses in after ring opening and
coordinates Zn1**, and it is not placed by hand - *"All the crystal structure water
molecules were retained"*, 7990 waters in the box, W2 identified in the equilibrated
intermediate. Their Lys211 route is blocked by meropenem's bulky R2 group, and
Lys211 is the B1 carboxylate lysine, not our Lys226.

**A citation correction, ¶353.** This node previously gave meropenem's barriers as
20 / 25 / 9 and concluded "the cost is getting the water onto the metal". **The 25
and the 9 are cephalexin's**, from the Results block opening *"In order to study
the hydrolysis of cephalexin"*. The only barrier the paper states for meropenem is
**ES→EI1 = 20 kcal/mol**, identical for both drugs; its later steps exist only
inside Figure 3's image, and the paper makes **no rate-determining statement about
meropenem**. In a paper titled *"Substrate Protonation Mechanism is Drug
Dependent"*, a barrier quoted without the sentence naming the substrate is not a
citation. The donor identity and the blocked lysine route are main-text and stand.

**The method is now settled, ¶353, and it is a 2D relaxed scan.** Ackerman & Gatti
2013 (PLoS One 8:e55136, PMC3556986) do this step for **CphA - mono-zinc - with
biapenem, a carbapenem**, by *"a series of 2-dimensional QM/MM scans"* whose axes
are, verbatim, *"The C_BIA-O_BIA/WAT1, HN_BIA-N_BIA distances"*: nucleophilic
addition against **the proton arriving at the leaving nitrogen**. 92 QM atoms,
B3LYP/lacvp*, 12 kcal/mol, donor Wat2, fourteen ionisation states tested. They
state their own limit - *"there was no extensive sampling of the degrees of freedom
perpendicular to the reaction coordinates"* - which also makes them the precedent
for a mono-zinc carbapenem barrier reported as a scan maximum without frequencies.
`src/mcube/scan.py` already implements this, in the docstring's own words: a grid of
*"nucleophile-carbon distance x proton-acceptor distance, so that a proton transfer
coupled to bond formation is mapped instead of assumed"*.

**And the site matches on the one axis that matters.** B2's occupied site is the
*other* one (*"In B2 enzymes Site 1 is incomplete ... and only Site 2 is
occupied"*) and its nucleophile is not metal-bound, so B2 lends method, not
coordination chemistry. **Das & Nair's donor binds Zn1 - our site** - as the
nucleophile-derived oxygen leaves it, and ¶351 measured that same decoordination
here unforced (Zn-O01 1.782 → 2.361 Å)
([[the-driven-attack-reaches-a-burgi-dunitz-angle-and-a-tetrahedral-carbon]]).

**Read the measured candidate set with ¶353's caveat.** All three waters above were
located along `scan_ringopen`, a coordinate that **forbids the proton to move**, so
their angles are the solvent's response to a held anion rather than a verdict on
any donor - the same error ¶351 corrected when a 40.4° reactant angle became
107.3° under a driven coordinate. The donor is a hypothesis the grid tests.

**What makes it hard here, in one line:** NDM-1 stabilises the anion with Zn2 and
we have none, and along our own ring opening the single metal **moves away** from
the nitrogen, 3.899 → 5.064 Å.

**The half of the canonical mechanism CSR-1 most clearly lacks.** In di-zinc
B3 enzymes Zn2 stabilises the anionic nitrogen after ring opening; CSR-1's Zn2
is vacant. That intermediate is long-lived and its decay is rate-determining
(**attribution corrected ¶399**: the Das & Nair half is refuted by ¶353 below - that paper makes *no* rate-determining statement about meropenem - and the Lisa 2017 half is UNVERIFIED, two reviewers reporting those words do not occur in it; `retractions.md`), so whatever substitutes for Zn2 here is
load-bearing for the rate, not a detail.

**What is already excluded.** Lys226 cannot be the donor to N1x in any model
measured: NZ-N1x 4.71-6.92 A, mean 5.76, over all 50 frames of the `nacqm`
QM/MM trajectory, and it never comes near the leaving nitrogen (¶107). The one
MBL Lys proton-transfer study (Das & Nair 2017) is cephalexin only, runs through
a two-water chain that **meropenem's R2 group blocks**, and found no direct
Lys-to-N route even under a 30 kcal/mol bias.

**And nothing being positioned to protonate N1x in the Michaelis complex is the
expected result, not a defect** (¶107): three papers converge on a water that
arrives *after* ring opening, and on the anionic intermediate lasting long
enough for it to.

**What would settle it** (`state.md` section 5): step 3 computed as its own
scan/NEB, with the proton source treated as a hypothesis set rather than
chosen in advance. Blocked on plan item 6, which is blocked on the endpoint
([[no-usable-michaelis-complex-exists-yet]]).

**Why it is a question and not a claim.** The RQK hypothesis predicts a
*larger* effect here than on nucleophilic attack
([[rqk-cations-replace-zn2-electrostatically]]), which makes this the step
where the thesis is most testable - and the step with no computation behind it
at all.

## ¶407: THE SOLVENT ROUTE IS OUT OF SCOPE BY DECISION, NOT BY REFUTATION

The user, 2026-12-14, choosing between ¶406's three options: **"Leave it
unsampled"**. So this question keeps its `open` status with a stated boundary.

**Answered for our model:** the nucleophile-derived acid, which transfers
unforced and exothermically (¶404), with five candidate donors eliminated on
driven coordinates or in the intermediate (¶405).

**Not tested, and not refuted:** a bulk water that diffuses in - Das & Nair 2017's
result on **our own drug** by CPMD QM/MM metadynamics, and Kalita 2026's
conclusion for L1 by the adaptive string method. No measurement of ours bears on
it; every census and every surface here tests waters already in the QM region
(¶207). `umbrella` cannot bias the permutation-invariant coordination number such
a route needs and `metadynamics` is MM-only with channel CVs (¶406), so this is
also a tooling boundary, not only a budget one.

**This is a stated limitation of the work, not a planned check**, and it belongs
in the write-up in those words. The mutant arm shares the same boundary, so the
WT-vs-mutant comparison the paper rests on is unaffected either way.

## Supports
- [[thesis-mechanism-differs-from-canonical-b3]]
