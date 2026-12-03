---
type: claim
status: open
entries: [¶197, ¶199, ¶200, ¶211, ¶216]
checked: [¶197, ¶199]
---

# Asp92 coordinating Zn1 interferes with hydrolysis

The mechanistic half of the thesis: it is what makes restraining the carboxylate
worth doing, rather than a structural curiosity.

**THERE ARE TWO MECHANISMS, NOT ONE - the second added 2026-12-03 (¶376).**
Until today this node argued only from crowding. But in **6DQH**, the one
deposit with a metal at Zn1 and the wild-type lysine, the carboxylate
**hydrogen-bonds the nucleophile**: Asp120 OD1 is **2.64 Å from HOH526**, which
is itself **2.03 Å from the zinc**
([[zinc-bound-crystal-holds-asp92-off-the-metal]], point 3). So Asp92 reaches
Zn1's inner sphere **through exactly one water**, and its second-shell position
is a functional one rather than a parking space.

That gives the claim a second and independent half. If the carboxylate moves on
to Zn1 it does not only crowd the metal - **it abandons the hydrogen bond that
orients the attacking water**, and it cannot do both jobs, because the H-bond
geometry requires it in the second shell. It also explains the literature
result that cuts hardest against the simple positional reading: IMP-1 loses
10^2-10^4-fold in kcat **with both zincs still bound**
([[asp120-mutants-lose-activity-in-b1-and-b3]]), which a pure
Zn2-positioning role cannot account for and a lost nucleophile H-bond can.

**And it sharpens the thesis.** Lys226's job is not to park the aspartate
anywhere off Zn1; it is to park it at **the specific second-shell position where
it touches the nucleophile**, which is the position 6DQH measures at 1.10 Å
resolution.

**The argument from crowding.** Zn1 must present a hydroxide to the substrate
carbonyl at an attacking angle. A five-coordinate Zn1 cannot
([[a-fifth-zinc-donor-closes-the-attack-angle]]): across three frames the attack
angle ran 39/56/68 deg against a 95-120 deg requirement, and the one frame where
the offending ligand left was rescued by a different fifth donor within the same
frame. Asp92 on the metal is such a fifth donor. In the QM/MM lineage where it is
on the metal, **Zn-Asp92 OD2 averages 1.93 A over 50 frames, 100% inside 2.5 A,
and the nucleophile is never poised** (O01-C4x mean 3.81 A, ¶211).

**The user ruled this true, 2026-11-06**, on a sharper mechanism than the node
had: the carboxylate makes the zinc **six-coordinate**, and a six-coordinate Zn1
has no open face for nucleophilic attack - which is the same argument the attack
angle data makes, stated in coordination number rather than in degrees. That
mechanism is recorded here and it is the right one to test. The status is **not**
flipped, for the reason in part 5, which arrived after the ruling.

**Why this is still `open`, in five parts.**

1. **The crowding was never measured with Asp92 as the fifth donor.** It was
   measured with the substrate's O1x and with Asn225. The inference that a
   carboxylate oxygen behaves the same way is reasonable and untested.
2. **The one frame that made the crowding look unavoidable has been
   overturned.** ¶198 argued the site keeps a fifth donor whatever is done,
   because Asn225 OD1 took the vacated site at 2.19 A; **¶200 measured Asn225
   leaving**, to 4.18 A closest and 5.86 A mean. So a four-coordinate sphere is
   not ruled out by anything measured, and the crowding may be an MM property
   rather than a property of the site.
3. **All of it is `ours`, and most of it is MM.** ¶211's own finding was that
   O1x-on-metal is an MM artefact that QM/MM does not reproduce. The same
   suspicion applies in reverse here: the Asp92 collapse is seen in QM/MM but in
   a lineage that started from an already-collapsed frame and had Lys226
   deprotonated, so one event had already happened at t=0.
4. **The literature does not contain this claim in either direction - restated
   2026-12-03 (¶374) because it was taken to.**
   [[asp120-mutants-lose-activity-in-b1-and-b3]] measures the cost of
   **removing** the aspartate - 10- to 10^4-fold in kcat across B1 and B3 - and
   the published explanation is that the residue positions **Zn2**. **No
   published study puts Asp120 ON Zn1**, because in every other MBL a Zn2 is
   holding it; that is precisely why CSR-1 is the only enzyme where the question
   arises. So the literature establishes that this carboxylate's *position* is
   worth a large factor in rate, which is why the claim matters, and it supplies
   no evidence for or against the claim itself. **It has to be demonstrated, not
   cited.**

5. **The subclass mutagenesis does NOT refute this claim, and the `refutes`
   edge is REMOVED - corrected 2026-12-03 (¶374).** The edge came from
   [[restoring-the-zn2-site-drastically-improves-catalysis]] on the reading that
   the Q121H/K226H mutant makes Asp92 a true bridging ligand and is nonetheless
   better. **Measured in that construct, Asp92 is 1.92 Å from Zn2 and ~4.4 Å
   from Zn1 - it is OFF Zn1, not on it.** A variant in which the carboxylate is
   parked away from Zn1 and catalysis is good is *consistent* with this claim
   and cannot be a counter-example to it. The edge was a category error: it
   treated "the aspartate on a metal" and "the aspartate on Zn1" as the same
   state. What the Krco result **does** refute is the recollection the
   2026-11-06 ruling partly rested on - that CSR enzymes lose activity when the
   aspartate is given a metal to bridge; the published record says the opposite,
   and that half stays refuted on the thesis node, where it belongs. And **no
   Asp120 mutant of CSR-1 or of SPR-1 appears in either Pedroso et al. or the
   Krco review**, so the gain-on-removal half is not in the deposited
   literature at all.

**What would settle it, and what changed on 2026-12-03 (¶374).** A barrier
computed with Asp92 off the metal and again with it on, in the same system at
the same level ([[question-does-restraining-asp92-lower-the-barrier]], route 1).
**The instrument now exists**, where that question node was written when no
reaction coordinate had ever been run: leg 1's attack barrier is computed on
this system at wb97x-v/def2-tzvpd, ~30 kcal/mol upper-bounded (`state.md` §4z).
What is missing is a **second reactant**: this project has no Michaelis complex
with Asp92 on Zn1 **and** the substrate still bound. ¶232's `aspqm2` has the
chelate but its complex dissociates (Zn-O2x 4.32 Å mean, attack coordinate
5.6-6.2 Å), so nothing energetic may be taken from it.

**It has to be constructed, and ¶375 corrects ¶374 on whether that is allowed.**
¶374 called it restraint laundering; it is not. Laundering is ¶68/¶71's specific
failure - *a chosen restraint in one run becoming a detected one in the next* -
and §2a's objection is to presenting an actuated structure as the enzyme's
resting state. **Neither applies to a declared counterfactual**, and route 1 of
[[question-does-restraining-asp92-lower-the-barrier]] always specified a
*restrained* reference state in its own words. The conditions are that the
restraint is declared, **symmetric across both arms**, carried with
`coordination_redetect: false` so it can never be re-detected, and reported as a
counterfactual rather than as a populated state.

**What it does cost, with a known sign.** Holding a carboxylate on a zinc
against the surface stores strain that enters the barrier of the Asp92-on arm,
so a barrier raised by the restraint and a barrier raised by the chemistry are
not separable from one number. The alternative is to put the actuator on the
**substrate** instead - restrain Zn-O2x, which the user's 3 Å coordination rule
already licenses, and let Asp92 chelate freely as it did in ¶232 - so the state
under study is found rather than imposed (¶193: a constraint is not for the
molecule under study). Which of the two is the design decision still open.

## Requires
- [[question-does-restraining-asp92-lower-the-barrier]]

## Supports
- [[thesis-lys226-restrains-asp92-in-place-of-zn2]]

## Supported by
- [[a-fifth-zinc-donor-closes-the-attack-angle]]
- [[our-models-put-asp92-on-the-zinc]]

