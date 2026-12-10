---
type: observation
status: supported
evidence: experimental
entries: [¶284, ¶285, ¶399]
checked: [¶284, ¶399]
---

# Neither aspartate coordinates the M1 metal in either of our original crystals

**¶399 CORRECTS THIS NODE AND CUTS ITS SECOND CLAIM OFF.** The title used to
continue *"...and in the wild-type frame the Zn2 aspartate is CLOSER when the
lysine is present"*, on a **3.00 A** distance read from a metal **superposed**
out of 6NC5 into metal-free 6DN4. **¶285 withdrew that number and that
conclusion**; measured in place the distance is **4.20 A** (6NC5), **4.12**
(`refine_16`), **4.28** (6DQH) - see
[[the-zn2-aspartate-is-42-angstroms-from-the-m1-metal-with-or-without-the-lysine]].
It is the same instrument ¶184 was voided for. The withdrawal had been recorded
only in that other node's prose, with no entry in `retractions.md` and no edge
here, so **the validator passed the contradiction for five weeks**; ¶284 is now
indexed and the `Refuted by` edge is below.

**Why there is no `refutes` edge here, which ¶399 tried first and removed.** With
the withdrawn half struck, the two nodes **agree** - both put the aspartate
4.1-4.3 Å from the M1 metal - so check 2 firing on that edge was reporting a
contradiction that no longer exists. What was actually missing was the INDEX ROW:
¶284 is now in `retractions.md` and in this node's `checked`, so check 4 carries
it. An edge records a live disagreement; a retraction records a dead claim.

**What this node asserts now** is only the in-place measurement, which is sound:
in both originals **neither aspartate coordinates the M1 metal**, and where a
canonical M2 exists it takes a metal of its own at 2.06-2.13 A.

Our two PHENIX originals ([[only-two-of-our-in-house-files-are-originals]]),
numbered ours minus 14, counted at a 3.4 Å listing radius:

    dmCSR_mutant_2metal_refine_16.pdb
      M1 (ZN B2)  His150 NE2 2.05, His74 NE2 2.23, HOH 1.98 / 2.01 / 2.29
                  **Asp78 OD1 4.12**   (our Asp92, the Zn2 aspartate)
                  **Asp172 OD2 4.13**  (our Ser186, mutated to Asp)
                  Arg76 NH1 3.67
      M2 (ZN B1)  Asp78 OD2 2.06, His79 2.11, His212 2.18, HOH 2.03 / 2.43 / 2.51
                  Asp172 OD2 4.06

    dmCSR_mutant_1metal_refine_12.pdb
      single metal at **M2**: Asp78 OD2 2.13, His79 2.22, His212 2.12, HOH 2.07 / 2.16 / 2.38
                  **Asp172 OD2 4.23**, His74 NE2 4.03

**These are lysine-free structures** (K226H), and in them the Zn2 aspartate is
4.12 Å from the M1 metal. It does not coordinate it, approach it, or sit in its
second shell; where a canonical M2 exists it takes a metal of its own at 2.13 Å
([[whenever-a-canonical-m2-exists-the-metal-takes-m2]]).

**~~In the wild type it is closer, not further.~~ WITHDRAWN - ¶285, indexed in
`retractions.md` by ¶399. The numbers below come from a SUPERPOSED metal and
are kept only so the correction is legible.** 6NC5 superposed onto metal-free
wild-type **6DN4** - the same protein, **core 257/258, RMSD 0.55 Å** - places
the M1 metal at:

    His192 NE2 1.87, His116 NE2 2.61, **Asp120 OD2 3.00**, Arg118 NH1 3.66,
    Asp120 OD1 4.12, Lys254 NZ 4.39, Ser214 OG 5.03

**~~3.00 Å with the lysine present, 4.12 Å with it gone.~~ VOID.** The 3.00 Å is
a superposition artefact (¶285); in place it is **4.20 Å**, and the aspartate is
**4.1-4.3 Å from the M1 metal with or without the lysine**, which is the real
answer to [[question-how-far-is-asp92-from-zn1-in-wild-type-csr1]]. The
proposition that the aspartate swings onto the metal in the lysine's absence is
**still not supported** - nothing has ever measured it closer than 4.12 Å - but it
is not refuted *by this comparison*, which does not exist.

**The confound, which no existing structure removes.** The second metal in
`refine_16` is itself engineered - `Q93H`/`K226H` restore the DHH set
([[zn2-ligand-set-restored-by-q93h-k226h]]) - so what holds Asp78 at 4.12 Å may
be that metal rather than the absence of the lysine. A lysine-free, single-M1-
metal CSR-1 crystal does not exist.

## Refutes
- [[asp92-is-a-zn1-ligand-in-our-models]]

## Supports
- [[asp92-is-never-a-zn1-ligand-in-b3-structures]]
- [[zinc-bound-crystal-holds-asp92-off-the-metal]]
