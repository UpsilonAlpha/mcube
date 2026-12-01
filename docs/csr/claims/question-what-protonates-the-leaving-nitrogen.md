---
type: question
status: open
entries: [¶107, ¶191, ¶204, ¶207, ¶352, ¶353, ¶356, ¶357]
checked: [¶107, ¶204, ¶352, ¶353, ¶356, ¶357]
---

# What protonates the leaving nitrogen, with no Zn2 to stabilise it?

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
here - and the four-membered ring is **what coordinate 1 breaks**. Kalita et al.,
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
(Lisa 2017; Das & Nair 2017), so whatever substitutes for Zn2 here is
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

## Supports
- [[thesis-mechanism-differs-from-canonical-b3]]
