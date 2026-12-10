---
type: observation
status: supported
evidence: ours
entries: [¶284, ¶402]
checked: [¶284, ¶402]
---

# Our single metal sits between the two canonical metal positions, and on top of the canonical nucleophile position

**¶402: REPRODUCED ON TWO FURTHER STRUCTURES, ONE OF THEM QM/MM AT DFT, AND
THE FIT'S RESOLUTION IS NOW MEASURED.** ¶284 had this on the crystal-derived
pose. Carrying the same two deposits in by the same method gives, on
`relax10_nowat` (10 ns restrained NVT) **1.87 / 1.77** and **1.76 / 2.04 Å**, and
on `aspdft_final_nowat` (¶235's def2-SVP QM/MM optimisation) **2.05 / 1.70** and
**1.91 / 1.92 Å**. The finding survives 10 ns of MD and a DFT optimisation
unchanged.

**And the two fits agree far better than either's own RMSD.** 7UHI and 5B15 are
independent enzymes at 32% identity, fitted separately (core 221/258 at 1.22 Å,
219/254 at 1.25 Å). In our frame their canonical positions land **0.502 Å**
apart (Zn1) and **0.485 Å** apart (Zn2). So the subsites are reproducible here
to half an ångström against a 3.17-3.58 Å separation: **a difference of ~1 Å
means nothing and one of 2 Å or more is real**, which is the grading every
reading off this fit now needs.

**¶402 ADDS A FOURTH CONSEQUENCE, AND IT IS THE ONE THAT MATTERS FOR THE THESIS.**
Our metal is six-coordinate at DFT - O01 1.91, `HOH D3171` 2.09, His164 NE2 2.09,
His88 NE2 2.14, `HOH D3095` 2.24, O2x 2.50 - and **its own ligands occupy both
canonical subsites**: `HOH D3095` lands **1.24 Å** from 5B15's bridging water and
1.32/1.73 from canonical Zn1, while `HOH D3171` lands **1.90/2.07 Å** from
canonical Zn2. Both waters survive the QM/MM optimisation, so this is not the
MM-coordination artefact diagnosed in ¶120, ¶130, ¶186 and ¶191. **One metal's
coordination sphere spans the positions two metals' ligands occupy in L1 and
SMB-1**, which is a stronger statement than "between them" and is the geometric
form of the rival node
[[the-metal-can-both-carry-the-nucleophile-and-stabilise-the-leaving-nitrogen]].

Canonical metals carried into our frame by the CA superpositions of
[[ser186-is-the-canonical-carboxylate-anchor]]:

    L1  (7UHI) Zn1  **1.87 Å** from our Zn      Zn2  **1.77 Å**     (Zn1-Zn2 = 3.17 Å)
    SMB-1 (5B15) Zn1  1.76 Å                      Zn2    2.04 Å

**Our metal is 1.8-2.0 Å from both members of a pair only 3.17 Å apart: it is
between them.** Two things follow.

**1. The Zn1/Zn2 label is about ligands, not position.** At this geometry the
difference between the two sites is smaller than the spread of the fit, which
is the quantitative form of the user's point (2026-11-14) that the Zn2/Zn1
distinction does not matter and what matters is what the metal binds. The
statement "CSR-1's metal is at Zn1" remains true as a statement about its donor
set (His88/His164, [[csr1-zn1-site-is-h-r-h]]); it is not a statement about
where in the site the ion sits.

**2. The canonical nucleophile position is where our metal is.** 5B15's bridging
water, carried across the same fit, lands **1.05 Å from our zinc** (His88 NE2
3.01, His164 NE2 2.51 from that point). A mono-zinc site that has moved into the
bridging position cannot also hold the bridging water, so the nucleophile has to
go elsewhere - which is why ¶283's free-position search was the right question
and why its answer has **no crystallographic precedent in this family**.
That is the weakest link in the proposed mechanism
([[a-free-zinc-site-puts-a-hydroxide-263-angstroms-over-the-scissile-carbon]]).

**3. It makes part of the pose's carboxylate contact a transfer artefact.** The
pose came from 7UHI, where O8 coordinates **Zn2** at 2.65 Å; our metal is 1.77 Å
from that Zn2, so O8 arriving at 1.847 Å from our metal follows from the
transfer. Carrying MX0 across by a global CA fit instead of ¶156's four-atom fit
moves it by mean **1.03 Å** (max 1.44) and gives Zn-O8 **2.75** / Zn-O1 3.82
against the stored 1.847 / 3.153 - the same arrangement, a looser metal contact.
See [[the-crystal-derived-pose-puts-the-carboxylate-on-the-metal]].

## Requires
- [[ser186-is-the-canonical-carboxylate-anchor]]
