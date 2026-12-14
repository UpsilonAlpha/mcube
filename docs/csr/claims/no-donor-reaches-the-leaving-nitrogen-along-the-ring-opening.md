---
type: observation
status: supported
evidence: ours
entries: [¶352, ¶369, ¶380, ¶402, ¶403, ¶404, ¶405]
checked: [¶352, ¶369, ¶402, ¶403, ¶404, ¶405]
---

# No proton donor reaches transfer geometry at the leaving nitrogen, on either leg

Enumerated rather than monitored, with `docs/csr/donors_near.py` on all sixteen
`scan_attack` and all twelve `scan_ringopen` frames: every O-H and N-H whose
hydrogen comes within 6 Å of `C:1:N1x`, with the **D-H···T angle**, which is what
separates a short contact from a hydrogen bond. The tool was verified first
against ¶281's recorded Ser186 OG-HG···O01 of 1.696 Å, which it returns at 170.7°.

    donor              along the ring opening            verdict
    HOH D:2550 H1      2.654 → 2.460 Å, 120.6 → 120.5°   nearest, never orients
    HOH D:1902 H1      3.243 → 2.502 Å, 111.6 → 127.7°   only one improving
    OH  O01   H03      2.460 → 3.090 Å,  79.5 →  93.9°   geminal, recedes
                       **¶380: "recedes" is the frozen proton. On
                       `ringopen_h`, where it is free, this proton
                       transfers to N1x unforced at C-N 2.6806 Å -
                       see [[the-formed-acid-protonates-n1x-once-the-ring-opens]]**
    mer O1x   H5x      3.449 → 4.024 Å, 107.5 → 104.1°   recedes
                       **¶402: SO IS THIS ONE, AND FOR THE SAME REASON
                       AS THE ROW ABOVE.** The correction ¶353/¶357/¶380
                       applied to H03 was never applied here, one row
                       down the same table. On both frames held
                       locally this group is the **nearest proton
                       donor to N1x of anything** - 3.399 Å at 103.8°
                       on `aspdft_final_nowat` (def2-SVP QM/MM) and
                       3.502 Å at 95.7° on `relax10_nowat` - nearer
                       than H03's own 4.147 / 5.307. And Kalita's
                       cheapest branch is a 6α-hydroxyethyl rotation
                       at **6.3 ± 0.3 kcal/mol**, on a substituent
                       meropenem shares. See `retractions.md`.
                       **¶404: TESTED ON ITS OWN DRIVEN COORDINATE
                       AND EXCLUDED ON THE MERITS.** `ringopen_e`
                       (job 34504745, 96/96 converged) drove
                       `O1x-H5x` against `C4x-N1x` on the acid's own
                       132-atom grid. The minimum `H5x···N1x` over
                       all 96 points is **2.631 Å**; on the only row
                       where N1x is unprotonated it is **3.462 →
                       3.726 Å and receding**, and the pulled proton
                       finds **no acceptor anywhere** - at the far
                       row its nearest are N1x 2.72, O01 3.00, O4x
                       4.47, O3x 6.03 Å. So the exclusion ¶352 made
                       for the wrong reason is now made for the
                       right one, and this row's original "recedes"
                       was right about the fact and wrong about the
                       warrant
    SER A:186 HG       4.016 Å at 150.8°, then leaves      right angle, too far
    LYS A:226 NZ       never within 6 Å                    excluded

**Nothing ever adopts a transfer geometry.** The closest contact is held at
120° across twelve frames; the best-improving one gains 0.74 Å and 16° and still
arrives at 127.7°.

## Three failures at the same step

Measured with `attack_geom.py` on the same frames:

- **The metal abandons the leaving nitrogen**, Zn···N1x **3.899 → 5.064 Å**. In
  NDM-1 that charge is stabilised by Zn2, which we do not have.
- **Both substrate oxygens leave the zinc between `scan_07` and `scan_08`**,
  Zn-O2x 1.930 → 2.162 and Zn-O01 2.324 → 2.560, so the oxyanion is not held as
  it forms.
- **A water does arrive at the metal and on the wrong side**: `HOH D:3095` closes
  to Zn-O **2.403 Å**, in from the 2.507-2.741 Å resting band
  ([[the-waters-near-zn1-are-second-shell-not-ligands]]), while sitting **5.052 Å
  from N1x**.
  **¶402: "THE WRONG SIDE" IS THE CANONICAL SIDE.** Carried into canonical
  coordinates this water is **1.24 Å** from 5B15's bridging water and **1.32 /
  1.73 Å** from canonical Zn1 - the position the donor water binds in Kalita, in
  Tripathi & Nair and in Das & Nair - and it is on our own metal at 2.24 Å in the
  def2-SVP QM/MM structure, not only transiently in a scan. The only thing
  against it is its distance from the nitrogen **in a reactant**, and both papers
  have their donor far away in the reactant too: Kalita's waters are ~6 Å from
  Zn1 in ES and **~3 Å in EI**. A second metal-bound water, `HOH D3171`, sits on
  the canonical **Zn2** position (1.90 / 2.07 Å) and is 5.00 Å from N1x.
  **Neither has ever been tested as the donor, and no census of ours has ever
  been taken in the intermediate.**
  **¶405: THE CENSUS IN THE INTERMEDIATE HAS NOW BEEN TAKEN, AND IT EXCLUDES
  BOTH.** On `ringopen_d`'s i2=0 frames, where H03 is held and the nitrogen never
  gets a proton, `D:3095` goes **O-N1x 5.092 → 6.228 Å and O-Zn 2.516 → 4.056 Å**
  as the ring opens - it retreats from the nitrogen *and leaves the metal* - and
  never enters the 6 Å census at all; `D:3171` runs O-N1x 6.528 → 8.458 Å and is
  never a ligand in this lineage. ¶402's 2.24 / 2.09 Å were measured on the
  **aspartate** lineage, not the one every scan runs on (`retractions.md`).
  `D:2550` is instead the nearest donor at every ring-opened frame, H1-N1x
  2.595 → **2.399** Å, with `D:1902` second (3.272 → 2.604 Å) - which is exactly
  the water Ackerman & Gatti's one-water criterion picked in ¶354, and exactly
  the ranking this node found on a reactant. **Done by reading structures already
  on disk; no compute.**

## Why this is the expected result and not a defect

For meropenem specifically, Das & Nair 2017 (PCCP, 10.1039/C6CP08769H) find the
donor is a **bulk water that diffuses into the site after ring opening and
coordinates Zn1**. A relaxed scan along C4x-N1x cannot produce a diffusing water,
so this confirms and extends ¶107's reading that nothing is positioned to
protonate N1x in the Michaelis complex.

**¶353 corrects the barriers this paragraph quoted.** It read "ring opening 20,
water diffusion plus Zn1 coordination 25, the proton transfer itself 9" as
meropenem's. **The 25 and the 9 are cephalexin's**; the only meropenem barrier in
the paper's text is ES→EI1 = 20 kcal/mol, stated as identical for both drugs. So
"the barriers say where the cost is" cannot be said for our drug from this paper -
its meropenem profile exists only inside Figure 3's image, and SI §17 is not on
arXiv at all. The donor identity, which is what this node rests on, is main-text
and unaffected.

**What ¶353 adds about this node's own measurements.** The candidate positions here
were all read along `scan_ringopen`, whose coordinate **forbids the proton to
move**. They are therefore the solvent's response to a held, un-neutralised anion,
and the angles in particular are not verdicts on any donor - ¶351's reactant angle
read 40.4° and corrected itself to 107.3° once driven. This node's finding stands
as what it says: **no donor reaches transfer geometry along a coordinate that does
not let it.** It does not establish that none can
([[a-2d-relaxed-scan-with-a-proton-coordinate-is-the-published-method]]).

**So `ringopen`'s monotonic climb to 53.03 kcal/mol is the cost of an
un-neutralised amide anion, not a barrier**, and its lack of an interior maximum
is not evidence that ring opening has none.

**¶369 confirmed that directly, on the same surface.** `ringopen_i` adds the
proton coordinate this node said was missing and nothing else - same region,
same 129 QM atoms. On it, the ring-opening-first corner costs **+52.67
kcal/mol**, reproducing the 53.03 above to within 0.4, while the path that lets
the proton move crosses at **+9.72**. The 53.03 was therefore measuring exactly
what this node predicted it was measuring: the price of holding an anion that
has nowhere to put its charge. And the donor turned out to be **none of the
candidates enumerated here** - it is the nucleophile's own H03, which this node
recorded as "geminal, recedes" because a coordinate that forbids the proton to
move necessarily shows it receding
([[question-what-protonates-the-leaving-nitrogen]]).

## What it does not say

It names no donor and computes no route. It is a candidate set with an exclusion
set, on one pose whose body is 6.11 Å from the experimental mode
([[aspxtb8-is-substrate-bound-but-not-a-near-attack-complex]]) and with no
sampling ([[no-crystal-derived-pose-has-ever-been-equilibrated]]), so the waters
named here are this frame's waters. ¶333's rule applies: a distance is not an
energy.

## Supports
- [[question-what-protonates-the-leaving-nitrogen]]
