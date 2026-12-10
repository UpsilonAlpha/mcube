---
type: claim
status: open
entries: [¶283, ¶401, ¶402]
---

# One zinc can carry the nucleophile and stabilise the leaving nitrogen at once, so neither cation is needed for the chemistry

**¶402: A FOURTH MEASUREMENT, AND IT IS GEOMETRIC RATHER THAN ENERGETIC.**
Carrying 7UHI's and 5B15's metals into ¶235's def2-SVP QM/MM frame and
enumerating every heavy atom within 3.0 Å of each canonical position:

    canonical Zn2 holds, in OUR structure      canonical Zn1 holds
      O2x carbonyl     **1.04 / 1.19 Å**        HOH D3095   1.32 / 1.73 Å
      our Zn             1.70 / 1.92            His164 NE2  1.67 / 1.22
      HOH D3171          1.90 / 2.07            our Zn      2.05 / 1.91
      O01 nucleophile    2.19 / 1.97            O1x (6α-OH) 2.93
      C4x scissile C     2.23 / 2.31            His88 NE2   3.15 / 2.83

**The single metal's own coordination sphere spans both subsites**: O01 and O2x
on it, `HOH D3095` on the canonical bridging-water position (**1.24 Å** from it),
`HOH D3171` on the canonical Zn2 position. That is this node's claim in
structural form - one ion doing what two ions' ligand sets do - and it is
measured at DFT rather than inferred from a pose.

**Two sharpenings against this node, both honest.** (1) In the canonical
Michaelis complex the carbonyl is on the **Zn1** side (7UHI's own frame: O1 2.533
Å from Zn1, 4.094 from Zn2); ours is 2.4 Å nearer **Zn2**. So the carbonyl half
of "both jobs" is being done from the wrong subsite, not from Zn1's.
(2) Canonical Zn2 is **3.40 Å** from our N1x against 7UHI's own Zn2-N1 of 2.671,
so **even a real Zn2 placed in our structure would not reach our leaving
nitrogen** at this geometry - but that gap is at the fit's resolution and is not
a finding.

**¶401: THIS IS THE LIVE RIVAL TO THE ROOT, AND THREE MEASUREMENTS NONE OF WHICH
WAS COLLECTED FOR IT NOW SUPPORT IT.** It has been `open` since ¶283 on a pose
that was never equilibrated; what has arrived since is on the live lineage:

  * **¶284: the metal sits ON the canonical nucleophile position.** 5B15's
    bridging water, carried across the same superposition, lands **1.05 Å** from
    our zinc, which is itself 1.87 Å from 7UHI's Zn1 and 1.77 Å from its Zn2 - a
    pair 3.17 Å apart ([[our-single-metal-sits-between-the-canonical-zn1-and-zn2-positions]]).
  * **¶394: Zn-N1x CLOSES to 3.651 Å at the top of the cheapest route**, where
    ¶381's cleavage-first row had it retreating to 4.832. Kalita's L1 has Zn2-N4
    going 2.78 -> **2.19 Å** across the TS, so our single metal **moves the right
    way and stops ~1.46 Å short**.
  * **¶397: the metal holds the carbonyl at 1.86-2.24 Å** in the live `mer`
    lineage while Arg90 NH1 is 5.140-6.547 Å away. **The table below's "polarises
    the carbonyl | Arg90 NH1 2.98" row is pose-bound and superseded** - in the
    direction that favours this node.

**And Kalita sharpens what "both jobs" would have to mean.** In B3 the nucleophile
*bridges* both metals (*"W1 bridges the two metal ions"*), Zn1 takes the
C6-carboxylate and Zn2 takes N4 **and** the C3-carboxylate, and *"to cross the TS,
both Zn(2+) ions need to approach their corresponding amide group coordinating
atoms"*. A single metal between the two positions would have to do in sequence what
two do at once. **That is a testable geometric claim and it is not a job for a
cation.**

In the crystal-derived pose the single metal is **3.254 Å from the leaving
nitrogen** - too long for a bond in the reactant, but positioned to close as the
ring opens. That is the role **Zn2** plays in canonical di-zinc B3, and the role
the single metal plays in CphA and GOB-18 in stabilising the anionic
intermediate.

And the same metal has a free coordination position putting a hydroxide **2.63 Å
over the scissile carbon at 83.6° out of the amide plane**
([[a-free-zinc-site-puts-a-hydroxide-263-angstroms-over-the-scissile-carbon]]).

**So one zinc does both jobs**, and the division of labour comes out as:

| role | canonical di-zinc B3 | CSR-1, this pose |
| --- | --- | --- |
| binds the substrate | Zn1 + Zn2 across the molecule | Zn - C3 carboxylate **1.847** |
| anchors that carboxylate | Ser221 / Thr223 | Ser186 OG **2.72 / 3.00** |
| polarises the carbonyl | Zn1 coordination | **Arg90 NH1 2.98** |
| carries the nucleophile | bridging hydroxide | the free Zn site, **2.63 from C1** |
| stabilises the leaving N | **Zn2** | the same zinc, **3.254** |

**Neither RQK cation is needed for the chemistry on this account.** Arg90 does
the polarisation and nothing else - it cannot reach N1
([[arg90-is-on-the-carbonyl-and-cannot-reach-the-leaving-nitrogen]]) - and
Lys226 has **no direct role in the bond-making and bond-breaking steps**,
which is consistent with it being busy holding
Asp92 ([[thesis-lys226-restrains-asp92-in-place-of-zn2]]).

That **sharpens** [[rqk-cations-replace-zn2-electrostatically]] rather than denting
it. That node already predicts the asymmetry - the cations anchor but cannot take
over the catalytic roles - and this measurement is where the line actually falls:
**Arg90 does the carbonyl polarisation, which is catalytic, and the metal does the
leaving-group stabilisation.** So the cations take over more than anchoring and
still not everything.

**"No direct role" is not "no impact on the chemistry", and the earlier wording
of this node overstated it.** Two indirect roles are real and neither is small:

1. **It keeps the enzyme mononuclear.** `refine_12` shows what a free Asp92
   does - it recruits a metal of its own at the M2 site and coordinates it at
   **2.13 Å**. If the salt bridge is what prevents that, it is the reason
   there is one metal rather than two, which is the entire premise of this
   mechanism ([[thesis-lys226-restrains-asp92-in-place-of-zn2]]).
2. **It is a second-shell electrostatic contribution.** A formal +1 at
   **5.04-5.28 Å** from the metal sits on a site that has to stabilise an
   anionic nucleophile and, on Lisa 2017-s account, an anionic intermediate.
   That shifts the hydroxide-s pKa and the intermediate-s energy without the
   lysine ever touching either.

So the honest statement is **no catalytic-step role, large structural and
electrostatic consequence** - and the second part is untested here, because
nothing in this work computes a pKa or an intermediate energy.

**Open, on three things.** The nucleophile position is empty space, not a
structure. Nothing is yet shown to protonate N1 - in this frame a water sits
2.565 Å away, but it belongs to the docked pose's solvation and its position
here is coincidental. And no crystal-derived pose has ever been solvated or
equilibrated ([[no-crystal-derived-pose-has-ever-been-equilibrated]]), which is
the one experiment that would test all of this at once.

**It is B1-like in the nucleophile, CphA/GOB-18-like in the metal's role and in
binding through the carboxylate, and novel in the arginine.** So it is a
composite rather than any of the three routes offered, and it does not require
the mechanism to be unprecedented in order to be new
([[the-novelty-is-a-monometallic-m1-site-with-two-histidines-and-an-arginine]]).

## Supports
- [[thesis-mechanism-differs-from-canonical-b3]]

## Requires
- [[the-crystal-derived-pose-puts-the-carboxylate-on-the-metal]]
- [[no-crystal-derived-pose-has-ever-been-equilibrated]]
