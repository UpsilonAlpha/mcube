---
type: observation
status: supported
evidence: literature
entries: [¶353, ¶356]
checked: [¶353, ¶356]
---

# A 2D relaxed scan with a proton coordinate is the published method for the protonation step, and mcube already has it

The question of what protonates the leaving nitrogen has a method answer in the
literature, in a system closer to ours than any other paper we hold.

## The precedent

**Ackerman & Gatti 2013**, PLoS One 8, e55136 (10.1371/journal.pone.0055136,
PMC3556986): **CphA, a subclass B2 enzyme, which is mono-zinc, with biapenem, a
carbapenem.** The method, verbatim, is *"a series of 2-dimensional QM/MM scans to
generate the potential energy surfaces (PESs)"*, and the coordinates, verbatim:

> "The C_BIA-O_BIA/WAT1, HN_BIA-N_BIA distances were used as the scanning
> coordinates."

One axis is the nucleophile approaching the carbonyl carbon. **The other is the
proton arriving at the leaving nitrogen**, and the Methods give it atom by atom
as the `N4_BIA-HN4_BIA` bond, *"the H-N bond that forms when N4_BIA is
protonated"*. QM region up to **92 atoms**, B3LYP/lacvp*, OPLS-AA (2005), atoms
beyond 24 A frozen and 22-24 A restrained at 25 kcal/mol; **fourteen**
ionisation-state combinations tested rather than assumed.

**The donor is Wat2, and it is a RELAY, not a terminal donor.** Simulation 3
transfers a proton *"from Wat2 to biapenem N4, and from Asp120 to Wat2"*, and
Wat2 is *"the water molecule hydrogen bonded to Asp120 and loosely coordinated
to Zn2+"* - which is also the only water their 92-atom QM region contains. So
the precedent is **one water in QM, the donor, hydrogen bonded to the active-site
carboxylate.** 356 measured that geometry here and D:2550 has it (H2 to Asp92
OD2, 1.892 A at 157.2 deg, H1 to N1x at 2.652 A); D:1902, 352's named fallback,
has no Asp92 contact within 4 A and no Zn1 within 6, so it is not the analogue
and was refused for the QM region on that basis.

**Their barriers, by step, because 355 quoted the wrong one** (see
`retractions.md`): first step RS -> INT N4 is **dG+ 13.66 kcal/mol**; the ~12
kcal/mol is the **ring opening**, RS to ionised PS with N4 still unprotonated,
a potential energy; and their **largest** barrier is the N4 protonation itself,
**dG+ 28.73 kcal/mol**. A barrier near 28 is therefore published for this
enzyme, and dG+ 28.73 implies k ~ 5e-9 1/s, nine orders below CphA's turnover -
so the method's own bias is large and they state the absence of FEP.

Three things match at once - **mono-zinc**, **carbapenem**, and a method this
repository implements. No other paper in our record matches more than one.

## It is NOT the precedent 344's departure needs

353 and 355 said it was, and that is **retracted** (356, `retractions.md`).
Ackerman & Gatti refined their transition states by **quadratic synchronous
transit and confirmed a single negative frequency**, then verified each one by
**IRC forward and reverse**. They did the vibrational analysis; our leg 1 has
none. So 344's skip of `qm-levels.md` step 3 and the retirement of the `ts`
stage for leg 1 keep whatever merit they have on their own grounds and lose this
citation ([[the-barrier-is-scored-along-the-scan]]).

The limitation they DO declare is a different one, and it is one we share:

> "there was no extensive sampling of the degrees of freedom perpendicular to the
> reaction coordinates."

Their free energies are also end-point values, *"not ... a free-energy
perturbation (FEP)"*, which is what makes their dG+ 28.73 compatible with being
nine orders of magnitude slower than CphA really is.

## mcube needs no new code

`src/mcube/scan.py`'s docstring, unprompted by this question and predating it:

> "a second distance (`atoms2`, `start2`, `end2`, `points2`) makes a grid, e.g.
> nucleophile-carbon distance x proton-acceptor distance, so that a proton transfer
> coupled to bond formation is mapped instead of assumed."

And a 2D grid has already run in this project: `michaelis2d` (site.yaml:1146),
with `atoms2: [B:1:ZN, A:92:OD1]` over five rows.

Everything a section needs is an existing key: `atoms: [C:1:C4x, C:1:N1x]` (the
`ringopen` coordinate, unchanged, so the two are comparable in shape),
`atoms2: [D:<w>:H1, C:1:N1x]`, a **new QM-region anchor** carrying the donor water
(129 to 132 atoms - one water, as the precedent has), and `rigid_water: false`,
already set on `ringopen` and now load-bearing because the donor must reorient.

**Not `extra_qm_residues`, and 353 had this wrong.** `resolve_qm_region`
(`src/mcube/qmmm.py:90`) returns on `qm_residues` **before it reads
`extra_qm_residues`**, so setting both leaves the water in MM; and where
`extra_qm_residues` is read it adds to the **preprocess** region, not to
`*qmreg_michrks`. A QM/MM scan with the donor in MM cannot move a proton, but it
converges and writes a normal-looking profile - a silent wrong answer. The fix is
a new region anchor. `build_qm_region` (`preprocess.py:1411`) matches chain and
resid only, so the residue name is documentation; a water is not an amino acid, so
it enters whole and boundary-excluded, with no link atom.

**The surface is therefore NOT `ringopen`'s.** One water in the QM region makes
this a different surface, so energies from the grid **cannot be subtracted from**
leg 1's barrier (22.71 when written, **24.535** since ¶369) or `ringopen`'s
53.03 - that is the two-surfaces bug (207), and the
only defence is to declare it. The grid still answers its own question, because
*"does the proton come over, and is the step concerted or stepwise"* is read off
the SHAPE of the surface and needs no external reference. The total barrier from
the Michaelis complex does need leg 1 re-run on this region.

**`charge: 2` is unchanged, and that is a check rather than bookkeeping.** A
neutral water added to a charge-2 region leaves it at 2; at the far corner of the
grid the water is hydroxide (-1) and the anionic nitrogen a neutral amine, so the
net holds at **every** grid point and one charge key is valid across the whole
surface. Had the charge changed along either axis, a single 2D scan would have been
the wrong instrument outright.

## What it does not settle

Which water. Three candidates were measured
([[no-donor-reaches-the-leaving-nitrogen-along-the-ring-opening]]) and each does
half the job, but all three were located along a coordinate that forbids the proton
to move, so the grid tests the donor rather than inheriting it. By measurement the
first is **D:2550**, 2.654 A H..N1x at the tetrahedral intermediate.

It does not touch the pose (6.11 A from 7UHI's mode), the single snapshot, or the
absence of QM/MM MD on leg 1
([[no-crystal-derived-pose-has-ever-been-equilibrated]]).

## The alternative, and why it is not the template

**Das & Nair 2017** (10.1039/C6CP08769H) do the same step for **our drug** by CPMD
plane-wave metadynamics - PBE, 25 Ry, 0.125 fs, 700 a.u. fictitious mass, W2 itself
promoted to QM. It is the better physics and the stronger claim, and its collective
variables are in **SI section 8, which the arXiv posting does not carry**. Its
value to us is the mechanism and the site, not a protocol we could follow:
its donor binds **Zn1, the site we have**, as the nucleophile-derived oxygen leaves
it - the decoordination 351 measured here unforced.

**Kandhan 2026** (10.1002/pro.70633, PMC13182265) is a negative control: donor at
**Zn2**, which we lack, no reaction coordinate at all, endpoint restraints only, and
**no transition state, frequencies or barriers**.

## Supports
- [[question-what-protonates-the-leaving-nitrogen]]
- [[the-barrier-is-scored-along-the-scan]]
