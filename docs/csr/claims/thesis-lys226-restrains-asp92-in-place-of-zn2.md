---
type: claim
status: open
entries: [¶216, ¶22, ¶40, ¶107, ¶178, ¶209, ¶214]
checked: [¶40, ¶107, ¶178]
---

# Lys226 replaces Zn2's POSITIONING role in CSR-1, holding Asp92 off Zn1 - which is what lets a mono-zinc B3 hydrolyse at all

**Wording, ¶266.** This said "the bridging aspartate" until 2026-11-14.
Asp92 (BBL **120**) is a **terminal Zn2 ligand** - 2.06 A to Zn2 against 4.42 A
to Zn1 in our dmCSR-1 file, 2.27 against 4.78 in 7UHI - so it bridges nothing,
and the literature gives it a positional role rather than a bridging one. The
residue that *is* between the two sites is **Ser186 (BBL 214)**, equidistant at
4.06/4.13 A and the closest non-ligand side chain to the Zn-Zn midpoint; the
project calls that one the **intersite Ser**, and the aspartate installed there
by the lab's S214D mutant the **intersite Asp**. The claim below is unchanged -
only the label is.

**DEMOTED FROM ROOT TO CLAIM, 2026-12-10 (¶396, the user's decision).** The
root of this map is now [[rqk-cations-replace-zn2-electrostatically]], the
project's central hypothesis since ¶107, which this claim supports as one
specific mechanism: the lysine is the Zn2-position cation doing a **positioning**
job rather than a charge-supplying one. This node was itself the root from
2026-11-06, having replaced the broader
[[thesis-mechanism-differs-from-canonical-b3]], which it entails and which is
also kept as a claim.

**The reason for the demotion is already in this node, in the ¶285 block below**,
and it is not a retraction. The lysine makes **no measurable difference** to the
Asp-to-M1 distance - 4.20 and 4.12 Å without it, 4.28 with it - the decisive
structure does not exist, and this node's own conclusion is that the thesis "is
untestable on the current structural record". A root that cannot be tested
cannot organise a map; the broader hypothesis can be and is being tested (¶395),
so it takes the root and this becomes the claim beneath it. **What is unchanged:**
the structural half is still measured at 1.10 Å resolution, the causal verb is
still the open question, and [[question-does-restraining-asp92-lower-the-barrier]]
is still the named gap. **One consequence to watch:** this node's `Requires`
list is no longer the *thesis's* premise set, so check 3 stops enforcing it and
only check 3b will, once this node is `supported`. The premises did not become
less load-bearing; the validator just watches them less closely.

**The argument in one line.** Canonical B3 enzymes hold Asp92's carboxylate on a
second zinc at ~2.1 A, which parks it ~4 A from Zn1 and leaves Zn1's sphere free
for the nucleophile and the substrate carbonyl
([[asp-zn1-distances-are-set-by-the-zn2-ion]]). CSR-1 has no Zn2
([[csr1-is-mono-zinc-with-zn2-vacant]]). In its place a lysine ammonium holds the
same carboxylate by a salt bridge
([[lys226-salt-bridges-asp92-in-wild-type-crystals]]), performing the one
structural job the missing metal did. Without that restraint the carboxylate
falls onto Zn1, where it is a fifth donor, and a five-coordinate Zn1 cannot
present the nucleophile at an attacking angle
([[asp92-on-zn1-interferes-with-hydrolysis]]). So the lysine is not a spare
cation near a vacancy - it is what makes the enzyme work.

**Status is `open`, and the specific thing that is open is the verb.** Every
structural half of this is measured in a deposited crystal. The claim that the
restraint *allows activity* is causal, and nothing computed yet separates it
from a correlation: no reaction coordinate has ever been run
([[no-reaction-coordinate-has-ever-been-computed]]), so there is no barrier with
and without the restraint to compare.
[[question-does-restraining-asp92-lower-the-barrier]] is that gap, named.

**Three ways this thesis could be wrong**, kept here so they are not lost:

1. The restraint could be real and incidental - Asp92 might sit off Zn1 for
   reasons that have nothing to do with the lysine, which is testable by the
   Lys226 charge-deletion already scoped in plan item 9.
2. Asp92-on-Zn1 might not actually cost anything. Our evidence that a fifth
   donor closes the attack angle is MM-only and was measured with *other* fifth
   donors ([[a-fifth-zinc-donor-closes-the-attack-angle]]).
3. The literature's reading of the aspartate is different from ours
   ([[asp120-mutants-lose-activity-in-b1-and-b3]]): in IMP-1, Asp120 mutants
   lose 10^2-10^4-fold in kcat *with both zincs still bound*, so the residue
   does something past positioning a metal. If that something is what CSR-1's
   lysine cannot supply, the thesis is incomplete rather than wrong.

**The blind-prediction protocol (¶178) applies.** The kinetics exist, are
withheld, and the computed mechanism goes in the log before they are released.

**Standing refutation of the causal clause, 2026-11-06 (¶216).** The structural
half - the lysine occupies the Zn2 site and holds the carboxylate out of the
metal's reach - is measured at 1.10 Å resolution in a metal-bound crystal
([[zinc-bound-crystal-holds-asp92-off-the-metal]]) and is in good shape. The
clause *"allowing for MBL activity"* was refuted as stated by
[[restoring-the-zn2-site-drastically-improves-catalysis]]: giving Asp92 a real
Zn2 to bridge makes the enzyme **much better**, not worse, so the lysine cannot
be what makes CSR-1 work well. It held the carboxylate in the second shell,
hydrogen-bonding the nucleophilic water at 2.64 Å in 6DQH.

**THE CLAUSE IS REWORDED 2026-12-03 (¶374, the user's formulation), AND THE
REWORDING DISSOLVES THAT REFUTATION WITHOUT WEAKENING THE THESIS.** The
aspartate's affinity is for **Zn2**, and the structural job is to **park it
there, away from Zn1**. Canonical B3 parks it on a metal at ~2.1 Å; CSR-1 has no
Zn2 and parks it on an ammonium at ~2.8 Å. Measured in one crystal on 2026-12-03,
`dmCSR_2metal.pdb`: Asp92 (file Asp91) is **1.92 Å from Zn2 and ~4.4 Å from
Zn1**. A metal parks it better than an ammonium **and** does Zn2's own catalytic
work on the leaving nitrogen, so restoring Zn2 improving catalysis is exactly
what this wording predicts. **The Krco result is therefore a BOUND, not a
counter-example: the stand-in is real and it is inferior.** The `refutes` edge is
kept, because what it refutes is any claim that the lysine makes CSR-1 a *good*
lactamase - on the published mutagenesis it is part of what makes it poor, and
that reading must not come back.

**What the rewording does NOT fix.** The verb is still untested - nothing
computed separates the restraint from a correlation - and the conjunct that
carries the mechanism, [[asp92-on-zn1-interferes-with-hydrolysis]], is still
`open` and is the user's stated priority (2026-12-03): proving it is what
justifies the R-Q-K site existing at all. ¶232 is the standing reason not to
assume it: GFN2 chelated Asp92 onto the zinc at 2.10 Å, 78% occupancy, **while
the salt bridge held at 2.87 Å mean** - a carboxylate has two oxygens, so the
bridge does not geometrically exclude coordination.

## Requires
- [[canonical-b3-mechanism-is-dizinc-hydroxide]]
- [[csr1-is-mono-zinc-with-zn2-vacant]]
- [[csr1-zinc-sits-at-zn1]]
- [[csr1-hydrolyses-meropenem]]
- [[lys226-occupies-the-zn2-site]]
- [[lys226-is-cationic-in-the-resting-enzyme]]
- [[asp92-on-zn1-interferes-with-hydrolysis]]
- [[the-truncated-form-is-the-one-modelled]]
- [[question-does-restraining-asp92-lower-the-barrier]]

**¶285: no existing structure can test this, and the reason is now exact.**
Measured in place, the aspartate is **4.20 Å** from the M1 metal in 6NC5 and
**4.12** in `refine_16`, both lysine-free, and **4.28** in 6DQH, which has the
lysine ([[the-zn2-aspartate-is-42-angstroms-from-the-m1-metal-with-or-without-the-lysine]]).
The lysine therefore makes **no measurable difference** to the distance - but
that is not a refutation, because in both lysine-free structures the aspartate
is held out by an **M2 metal it is coordinating at 1.95-2.13 Å**, which does
the restraining job in the lysine-s absence. The decisive structure would have
the lysine absent **and** the M2 site empty, and it does not exist: `refine_12`
has the M2 metal, `refine_16` and 6NC5 have it, 6DQH has the lysine, and the
wild-type deposits are apo.

**So this thesis is untestable on the current structural record**, and the
argument should lean on what it predicts instead - that a free Asp92 recruits
its own metal, which `refine_12` shows at **2.13 Å** - rather than on the
Asp-to-M1 distance, which the lysine does not control.

## Supports
- [[rqk-cations-replace-zn2-electrostatically]]
- [[thesis-mechanism-differs-from-canonical-b3]]

## Supported by
- [[lys226-salt-bridges-asp92-in-wild-type-crystals]]
- [[engineered-zn2-holds-asp92-at-195-angstrom]]
- [[asp-zn1-distances-are-set-by-the-zn2-ion]]
- [[asp92-is-a-zn2-ligand-in-b3-structures]]
- [[asp120-mutants-lose-activity-in-b1-and-b3]]
- [[mutant-and-double-mutant-kinetics]]
