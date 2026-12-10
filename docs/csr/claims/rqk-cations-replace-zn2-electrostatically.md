---
type: thesis
status: open
entries: [¶107, ¶111, ¶148, ¶150, ¶156, ¶190, ¶394, ¶395]
checked: [¶107, ¶111, ¶150, ¶395]
---

# The RQK cations supply electrostatically what the absent Zn2 would have provided

**THE ROOT OF THIS MAP since 2026-12-10 (¶396, the user's decision: "Yes,
reroot it").** It replaces [[thesis-lys226-restrains-asp92-in-place-of-zn2]],
which it entails and which is kept as a claim, and it is the hypothesis this
project has called central since ¶107.

**What the root asserts, stated apart from ¶107's wording below, because the two
are not the same and the difference is refuted.** The root is: *cations at the
vacant Zn2's ligand positions substitute electrostatically for the missing
metal - well enough to bind substrate, not well enough to turn it over.* The
root is **NOT** ¶107's literal *"between them supply the +2"*, which is a
geometric picture of two cations standing in for one ion at one position.
[[arg90-and-lys226-act-at-opposite-ends-of-the-site]] is a `supported`
refutation of exactly that reading, and says in its own words that what it
removes is "the geometric picture of two cations standing in for one ion at one
position", leaving "the broader idea that cations substitute for Zn2
electrostatically" standing. **The `Refuted by` edge below is kept for that
reason, and the joint-charge reading must not come back.**

**Why this root rather than the lysine one.** The lysine thesis is narrower - it
is one mechanism by which one of these cations substitutes, a *positioning* job -
and ¶285 left it untestable on the structural record: measured in place, the
aspartate is **4.20 Å** from the M1 metal in 6NC5 and **4.12** in `refine_16`,
both lysine-free, against **4.28** in 6DQH, which has the lysine. The lysine
makes no measurable difference to the distance its own thesis is about, and the
decisive structure - lysine absent **and** the M2 site empty - does not exist.
That node's own conclusion is that it "is untestable on the current structural
record", and a root that cannot be tested cannot organise a map. **This root has
its decisive test RUNNING**: ¶395's ten `sp` jobs (34406723-32) decompose Arg90,
Gln93, Lys226 and Arg229 at both ends of leg 2, which is the measurement ¶190
specified and nothing has ever supplied the geometry for until now.

The project's central hypothesis (¶107): Arg90 and Lys226, both monovalent
cations at metal-ligand positions, between them supply the +2 the absent Zn2
would have carried - taking over Zn2's **substrate-anchoring** role while being
unable to take over its **catalytic** roles, depressing the nucleophile's pKa
and stabilising the anionic nitrogen. That asymmetry would explain broad
spectrum binding with poor turnover, and it predicts a larger effect on ring
opening than on nucleophilic attack.

**Status is `open` and the support is thin, all of it ours.** The anchoring
contact does not hold over time - Lys226 NZ to the C3 carboxylate at 2.61 A in
`nacqm`, opening to 4.26 A at closest over the next 50 ps of the same
continuous trajectory, with no other cation taking over (¶111 qualifying
¶107). The two cations sit at opposite ends of the site rather than acting
jointly ([[arg90-and-lys226-act-at-opposite-ends-of-the-site]]). The contacts
that did look like a clamp - 0.08 A over 45 points - are a property of one
docked pose 5.15 A from the only experimental Michaelis complex (¶150/¶155
retracted by ¶156). And ¶190's charge-deletion decomposition, which is the test
that would quantify it, has never been run, because the deletions must be run at
**both** ends of a reaction coordinate that does not exist
([[no-reaction-coordinate-has-ever-been-computed]]).

**¶395 CORRECTS THE PARAGRAPH THAT STOOD HERE, AND THE DECOMPOSITION IS NOW
RUNNING.** What stood here was: *"What it is not blocked on: the method. All four
of R, Q, K and Arg229 are in MM as of ¶190 precisely so the set can be decomposed
as one."* **That is false, and ¶190's own first paragraph says so:** charge
deletion cannot reach a residue that is already quantum, Arg90 and Lys226 were
inside the QM region in **all eleven systems**, and *"of the four cations around
the site only Gln93 (-0.87 kcal/mol) and Arg229 (+44.34) were ever measurable"*.
¶190 *decided* to move the two cations out and wrote `charge: 0` onto nine
PRODUCT-lineage sections; **¶191 killed that lineage** and the live `michrk*`
family never received the decision, so `*qmreg_michrks_w` still carries
`90: ARG, 226: LYS`. There were **two** blockers and this node named one. The
paragraph was quoted to the user on 2026-12-09 as evidence the test was
unblocked, before ¶190 itself was read - see `retractions.md` on ¶190.

**¶395 removes both blockers.** `ringopen_d` supplies the two ends of a
coordinate ¶190 required, and a new region `michaelis_s_w` (`*qmreg_michrks_w`
minus Arg90 and Lys226, **charge 0**) puts all four cations in MM at last. Ten
`sp` jobs (**34406723-32**, 2026-12-10) delete Arg90, Gln93, Lys226 and Arg229
one at a time by `zero_charges_qm_only` at the reactant (+0.000) and at the
maximum (+20.599). **Pre-registered:** this node predicts Arg90 and Lys226
LOWER the barrier, negative and large; ¶394 predicts both read ~0. Positive means
the residue raises it. The caveat travels with the number - deleting a point
charge measures a field, not an interaction, and omits the polarisation a
quantum cation would have had at Lys226's 2.8-3.0 A from a QM aspartate.

**¶394 has already taken one leg off the prediction above, and it is this node's
own leg.** The hypothesis is that the cations fail to stabilise **the anionic
nitrogen**. On the cheapest route **no anionic nitrogen is ever formed** - the
proton arrives at C-N 1.4861 A with the amide intact
([[protonating-n1x-first-is-cheaper-than-cleaving-first]]) - so there is nothing
there for a cation to fail at, and neither cation participates in the
rate-limiting step. The *"depressing the nucleophile's pKa"* half is untouched.
The broad-binding-poor-turnover asymmetry survives only if the remaining cost
sits somewhere these measurements can see, and ¶394 also inverts the node's
closing prediction: on the numbers we have, **attack** is the higher barrier
(24.535/30.133) and ring opening the lower (>=20.599), not the other way round.

## Supports
- [[thesis-mechanism-differs-from-canonical-b3]]

## Supported by
- [[thesis-lys226-restrains-asp92-in-place-of-zn2]]
- [[arg90-stands-at-the-third-zn1-ligand-position]]
- [[lys226-occupies-the-zn2-site]]

## Requires
- [[canonical-b3-mechanism-is-dizinc-hydroxide]]
- [[csr1-is-mono-zinc-with-zn2-vacant]]
- [[csr1-zinc-sits-at-zn1]]
- [[csr1-hydrolyses-meropenem]]
- [[lys226-occupies-the-zn2-site]]
- [[lys226-is-cationic-in-the-resting-enzyme]]
- [[the-truncated-form-is-the-one-modelled]]

## Refuted by
- [[arg90-and-lys226-act-at-opposite-ends-of-the-site]]
