---
type: question
status: open
entries: [¶107, ¶191, ¶204, ¶207]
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

**Out, by measurement:** the nucleophile's own H03 (2.460 Å but **79.6°**, geminal
on C4x - a 1,3-shift through a four-membered ring, and the geometry is intrinsic);
meropenem's 6α-1-hydroxyethyl (recedes 3.449 → 4.024 Å); and **Lys226, never
inside 6 Å**, which reproduces the ¶107 exclusion below with a different
instrument on different structures.

**The literature, for our own drug.** Das & Nair 2017 (PCCP, 10.1039/C6CP08769H)
find meropenem's donor is a **bulk water that diffuses in after ring opening and
coordinates Zn1**, with barriers 20 for ring opening, **25 for the water's
diffusion and Zn1 binding** and only 9 for the transfer - so the cost is getting
the water onto the metal. Their Lys211 route is blocked by meropenem's bulky R2
group, and Lys211 is the B1 carboxylate lysine, not our Lys226.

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
