---
type: observation
status: supported
evidence: ours
entries: [¶283, ¶397]
checked: [¶283, ¶397]
---

# Arg90 sits on the carbonyl oxygen, anti to the leaving nitrogen, and cannot stabilise it

**¶397 NARROWS THIS NODE, AND THE HALF THAT GOES IS THE TITLE'S FIRST CLAUSE.**
The 2.984 A contact below is measured on the **crystal-derived pose**, whose
ligand is 7UHI's MX0 and whose atoms are therefore named `O1`/`N1`. In that pose
¶283 itself records **Zn-O1 = 3.153 A**: the carbonyl is **off the metal**, which
is why an arginine can hold it at 2.98. In the QM/MM Michaelis lineage that
produced both barriers - whose ligand is `mer`, with the `*x` names - the **metal**
holds the carbonyl at **1.86-2.24 A** and Arg90 NH1 is **5.140-6.547 A** from it
across the route, 3.776-6.547 over all 96 frames. Its actual substrate contact
there is **O1x at 3.243-4.582 A**. The two are alternative descriptions of the
same site and only one of them has a barrier attached, so **"carbonyl
polarisation" must not be quoted as Arg90's role in this enzyme** - see
`retractions.md`.

**The negative half is CONFIRMED and is now much better supported.** Arg90 cannot
reach the leaving nitrogen: NH1-N1x is **6.990-7.786 A** across all 112
structures of both legs, never once inside 6.9 A.

**And ¶397 replaces the role this node assigned with a measured one.** On the four
frames of the route, Arg90 NH1 closes on **O01** from 6.606 to **5.221 A** in the
single step where H03 leaves that oxygen and makes it anionic, while retreating
1.362 A from O2x. That is through-space stabilisation of developing charge, it is
¶395's **-10.630 kcal/mol**, and it is not a contact: 5.2 A is Arg90's closest
approach to O01 anywhere. See [[neither-cation-coordinates-the-zinc]] and
[[lys226-is-the-substrate-carboxylate-anchor]].

Measured in the crystal-derived pose:

    Arg90 NH1 - N1  **5.282**     - O1  **2.984**
    Arg90 NE  - N1    6.518       - O1    4.272
    Arg90 NH2 - N1    7.508       - O1    5.189
    (O1...N1 inside the amide = 2.363)

**The guanidinium approaches the amide from the oxygen end, 2.3 Å past the
oxygen on the far side from the nitrogen.** No rotation of that side chain
reaches N1 while keeping the carbonyl contact, because O1 and N1 are at opposite
ends of the amide and Arg90 is already committed to one of them.

So the arginine's role is **carbonyl polarisation**, not leaving-group
stabilisation - the two jobs a second zinc does in canonical di-zinc B3 split,
and the arginine takes only the first.

**Lys226 is on the nitrogen's side but far:** NZ - N1 **5.830**, NZ - O1 7.427.
Its rotamer comes from the actuator lineage and is untested
([[lys226-is-too-far-to-stabilise-the-oxyanion-or-the-leaving-nitrogen]]), so
this is the one number that could still move - but 5.83 Å is a long way to come.

**This SUPPORTS the central hypothesis rather than denting it, and extends it.**
[[rqk-cations-replace-zn2-electrostatically]] already predicts exactly this
asymmetry - that the cations take over Zn2-s substrate-anchoring role "while being
unable to take over its catalytic roles ... stabilising the anionic nitrogen". The
measurement is consistent with that prediction: Arg90 is 5.282 Å from N1 and cannot stabilise
it.

**What it extends:** Arg90 is not only anchoring. At **2.98 Å on the lactam
carbonyl** it is doing a catalytic job - polarising the carbonyl, which canonical B3
does by coordinating it to Zn1 - so the asymmetry is sharper than "anchoring yes,
catalysis no". It is **polarisation yes, leaving-group stabilisation no**, and the
metal covers the second
([[the-metal-can-both-carry-the-nucleophile-and-stabilise-the-leaving-nitrogen]]).

**¶285: the rotamer this rests on is verified against a crystal.** The worry
was that these numbers come from a side chain our own simulations placed.
Carrying 6NC5-s Arg89 into our frame puts every guanidinium atom within
**0.65 Å** of ours and NH1 within **0.33 Å**, giving NH1-O1 **2.88** against
our 2.98, and the conserved Asp125 salt bridge and Tyr192 hydrogen bond are
reproduced to 0.2 Å ([[our-arg90-sits-where-the-crystal-arginine-sits]]). So
the carbonyl contact is robust to the rotamer; what is **not** verified is the
ligand oxygen it points at.

## Supports
- [[rqk-cations-replace-zn2-electrostatically]]
- [[the-metal-can-both-carry-the-nucleophile-and-stabilise-the-leaving-nitrogen]]
