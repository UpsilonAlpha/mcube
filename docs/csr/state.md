# CSR-1: current state and plan

**This file is the single source of truth for what is true now.** The decision
log (`../csr-decision-log.md`) is append-only history: it records how each
conclusion was reached, including the ones later overturned, and it is 210
entries long. Reading it end to end to find the current value of something is
how the same facts get rediscovered, and how a contradiction can sit unnoticed
for a week (see *Contradictions caught late* below).

**The rule.** When something changes, the log gets a new entry **and this file
is edited in place**. A log entry that changes a settled fact or a plan item
without editing this file is incomplete. Status words here are
`settled` / `measured, open` / `void` / `not started` / `in flight`, and
nothing else.

Last updated: 2026-11-07.

---

## 1. Settled facts

**HARD RULE, the user 2026-12-22: *"any coordinating water or residue should be in the QM/MM region"*.** With the existing two - *"we don't use classical MD for coordination"* and *"the only thing that needs to be restrained are coordinating atoms in the metal's direct environment - roughly 3 angstroms"* - a coordinating species is **QM**, restrained if it must be held, and never left to MM. **The mutant arm satisfies it:** every N/O/S within 3.0 A of either zinc in `dmxtb`'s optimised structure is inside `*qmreg_dm` (¶435). **The wild-type arm does not, and never has:** `D:3095` is on Zn1 at **2.68 / 2.510 / 2.516 / 2.860 A** at `aspxtb` / `attackmin` / `attackmin_w` / `ringopen_d scan_03_00`, and is MM in `*qmreg_michrks` and `*qmreg_michrks_w` alike - so every WT barrier this project has, the **22.978** def2-SVP column included, rests on a structure with a classical water on the QM zinc. ¶409 excluded it on this project's own 2.50 A criterion, missing by **0.016 A** at `attackmin`, and it is not a far-field spectator either: **O...O01 2.738 A**, a direct hydrogen bond to the nucleophile. `*qmreg_michrks_z` exists now (129 + `D:3095`, charge still 2) so the ¶435 test can run in a compliant form, **but redoing the WT chain on it is not decided and is the user's call** - it would void the barrier lineage and its DFT column.

**AND THE RULE HAS NOW PAID FOR ITSELF, MEASURED (¶436):** `D:3095`-Zn1 went **2.826 -> 2.271 A**, a **0.55 A contraction**, when the only change was moving that water from MM to QM on the same starting structure (`acidmin129` against `acidmin132z`). So MM was holding a first-shell water about half an angstrom too far out. It changed the metal's water and **nothing about the proton** - the two runs agree to 0.008 A on every reaction coordinate - so the rule's effect is real and local, and ¶435's test did not depend on it.

**THE WATER DECISION IS SEPARATE FROM THE RULE, AND IT IS SETTLED (¶437).** The user, 2026-12-22: *"why not just keep the water in the QM region? it's clearly involved"* - **agreed, and it is the branch that preserves the 22.978 lineage rather than voiding it**, because `*qmreg_michrks_w` is already what `ringopen_d` and its def2-SVP column run on. So keeping `D:2550` is declining ¶409's change, not making one. `ringopen_d129` is retired as a baseline: its 96 points are the measurement that settles the question (¶433) and nothing downstream reads them. **The mutant's counterpart is `D:3029`** - O-N1x **3.593** against the WT `D:2550`'s **3.158**, metal-bound in neither arm - so the matched regions become WT `*qmreg_michrks` + `D:2550` (132, +2, unchanged) against mutant `*qmreg_dm` + `D:3029` (**139, +3**), the added water neutral in both. Matched **by role**, not by count, which is ¶409's own standard. **And `D:3029` is ¶425's crash water:** its H1 ended 0.033 A from `A:211:HE1`, and ¶425 already listed putting it in QM as one of three repairs. In `dmxtb`'s converged reactant it is **not** coordinating (4.101 / 4.542 A from the metals, 6.992 from `A:211:HE1`), so the acceptor role is the justification and removing the crash mode is free. **What this does NOT close is `D:3095`:** the rule still puts it in the WT region, making that **135 atoms**, which `ringopen_d` is not on - so the water decision saves the DFT column and the coordination rule still threatens it, and the 135-atom rebuild remains the user's call. The mutant needs no equivalent, the second zinc having taken that site. **Caveat for the next region written:** these files carry ~14,600 waters and residue numbers past the four-digit PDB field do not parse; `D:2550`/`D:3029`/`D:3095` all resolve, but `build_qm_region` drops an unmatched residue **silently**. **No region changed yet.**

**SUBMITTED, AND THE RULE'S SECOND VIOLATION FOUND (¶438).** `dmxtb139` is **job 34972503**, running: `*qmreg_dm` + `D:3029` at 139 atoms, charge +3, the same `md_dmeq2` frame `dmxtb` read, one key differing from `dmxtb` and declared, checked against `config.yaml`'s own copy. The water was verified on **that input frame** and not on `dmxtb`'s output: O-N1x **3.547 A**, next nearest water 5.352. **But auditing that frame for the rule found `A:170` (Asp185) BIDENTATE ON Zn1 AT 2.080 / 2.389 A, IN MM** - closer than the bridging hydroxide, the only violation in either metal's shell (Zn2 is entirely QM). It was excluded deliberately (¶323, ¶421: *"a fact about the MM frame... the QM zinc is free to leave it"*) **and it did leave** - ¶435 found no Asp185 on Zn1 in `dmxtb`'s optimised structure. **That conclusion was produced by MM about a species 2.08 A from a QM zinc**, which is what ¶436 measured the cost of (`D:3095`, 0.55 A). It is **strictly worse than the WT's `D:3095`**: a charged bidentate carboxylate rather than a neutral water, half an angstrom closer, **and it moves the QM charge to +2 from +3**, so it is no quiet region tweak. **Not acted on** - it collides with ¶323, with the matched-arms standard, and with *"Hold qmreg_dm"*. **The rule has now turned up exactly one unaddressed first-shell MM species per arm - `D:3095` on the WT, `A:170` on the mutant - neither touched by the water decision, both the user's call.**

**AND THAT LAST SENTENCE IS WRONG - IT IS ONE, NOT TWO (¶439).** `dmxtb139` converged in **61 steps**: ¶431's three numbers all hold (Zn1-Zn2 4.051 -> **4.076**, hydroxide still bridging 2.005 / 2.092, attack 3.246 -> **3.120**), so the 136-atom description was **not** leaning on the MM water and ¶431 stands. ¶438 read Asp185 against a 3.0 A cutoff; the exact numbers are **MM 2.080 / 2.389, `dmxtb` 3.161 / 3.415, `dmxtb139` 2.986 / 3.320** - so **QM/MM ejects it by ~1.1 A and keeps it out on both region sizes**, and ¶438's "bidentate on Zn1 and in MM" describes the MD frame, not either converged structure. The two cases are opposite failures: **`D:3095` the QM description keeps in the first shell and MM mis-places within it** (2.826 -> 2.271, so leaving it MM corrupts the converged structure), while **Asp185 MM puts in the first shell and QM/MM throws out** (so the converged structure is already right). **The mutant arm therefore does NOT need Asp185 in QM** and ¶438's twin-of-`D:3095` framing is withdrawn. What Asp185 does cost is the **MD leg** - every structure this arm inherits from `md_dmeq2` starts with a carboxylate 1.1 A too close to the metal, which is *"we don't use classical MD for coordination"* earning its keep again, and is ¶427's equilibration gap in a new costume. **No QM region fixes that.** The WT's `D:3095` question stands exactly as ¶435/¶436 left it.

**AND THAT QUESTION IS NOT A QUESTION (¶440).** Asked *"what is there to settle?"*, I read the two `acidmin` outputs atom by atom - keyed on serial, atom order confirmed identical - and the answer is **almost nothing**: of **47,979 atoms**, moving `D:3095` from MM to QM moves **1 past 0.5 A** (the water's own O, 0.681), **4 past 0.25** (its own H's plus an Arg90 hydrogen at 0.272) and **18 past 0.10** (Zn1 0.191, Asp92 OD1 0.176). The reaction coordinates already agreed to 0.008 A. **So the 0.55 A contraction was the water displacing itself**, and ¶437 and ¶439 both reported it as a standing threat to the 22.978 column without ever asking what else moved - one read of two files already on disk. **The rule applies going forward; `aspxtb` -> `attackmin` -> `attackmin_w` -> `ringopen_d` and the def2-SVP column stand, and the 135-atom rebuild is NOT needed.** Caveat, not a question: measured at `actradius: 0` where the barrier runs use 8 - but at 8 A the MM water can relax too, which narrows the gap rather than widening it, and ¶342 applies. **Nothing is waiting on a decision; the mutant barrier route is unblocked.**

**AND IT IS NOW BUILT AND RUNNING (¶441).** Five sections mirroring the WT chain step for step: `dmxtb8` / `dmattack` / `dmattackmin` / `dmattackmin_w` / `dmringopen_d`, with **`dmxtb8` submitted as job 34972658**. **The WT changes region twice** (Ser186 at `attack`, `D:2550` at `attackmin_w`) and I had that wrong from memory - `aspxtb`/`aspxtb8` run **124** atoms, not 129 - so reading the file was load-bearing. **The mutant changes it once**, `*qmreg_dm` already carrying Ser186 as `A:171`, which is why ¶409 paired 129 with 136 rather than 124 with 136; the water still enters immediately before the ring-opening grid, the same point in the mechanism. **`dmxtb139` is deliberately off the route** (running from it would change region as well as arm at every waterless step, ¶323). All five verified locally with every differing key declared, and `pdb_file` moves with `qm_residues` at the one region change. **`dmattack` carries a `same_as` that `attack` itself lacks.** The monitor rows are **translated, not copied**: Asp92 -> `A:77`, Ser186 -> `A:171`, `D:2550` -> `D:3029`, and **WT `A:226:NZ` has no counterpart** because the mutant's 226 is a histidine whose `NE2` coordinates Zn2 - so both its nitrogens are tracked, `ND1` for the free one and `NE2` for the bound one, with Zn2 and Zn1-Zn2 throughout. All 16 selectors confirmed present before submitting. **Caveat on the record early:** `dmattack` mirrors `end: 1.45` / `points: 16`, but the reactants differ in attack distance (3.673 WT against 3.246), so the step size differs (~0.148 against ~0.112) - a consequence of the enzymes, not a setup choice. **The chain is strictly sequential**, so nothing further can even be gated until `dmxtb8` lands, and at 8 A that is a **~3 h** job rather than 8 minutes.

**STEP 2 OF 6 DONE (¶442).** `dmxtb8` converged at step **99** (446 active / 136 QM, ~14 min, confirming ¶441's rate correction not ¶20's figure). **The reactant survives the 8 A active region:** Zn1-Zn2 4.051 -> **3.947** (no fusion), the hydroxide bridging **more** symmetrically at 1.997 / 2.017 against 1.982 / 2.120, attack 3.246 -> **3.191**, amide untouched at 1.367. Energies not comparable with `dmxtb` (446 movable against 136). **And Asp185 went FURTHER out - 3.161 -> 3.513, 3.415 -> 3.792 - which is the sharpest of the three looks**, because `actradius: 8` left it MM, inside the active region and free to return; it receded another 0.35 A instead. ¶438's alarm is closed three ways. `D:3029` drifted to O-Zn1 3.786, still far outside coordination and still the nearest water to N1x, so ¶437's basis is unchanged. **`dmattack` gated (9 selectors resolved, including `A:211:ND1`/`NE2` to distinct atoms) and submitted as job 34972965.** Its `same_as` reads the **site file, not `config.yaml`** - correct rather than a slip, since `attack` has never run in `CSR_dm`: **cross-arm `same_as` can only ever be template-deep**, and the gate says so plainly.

**STEP 3 OF 6, AND THE FIRST BARRIER COMPARISON (¶443).** `dmattack` completed in **4870 s** with **16/16 converged**. **Mutant attack barrier 18.46 kcal/mol against the WT's 14.53, both peaking at the same 2.030 A, and the tetrahedral intermediate 6.38 against 0.85** - so the mutant attacks uphill by ~3.9 more and lands ~5.5 higher, with the transition state in the same place. **This comparison is legitimate and the ¶207 objection does not land:** a barrier height is an **intra-surface** quantity, each number referenced to its own scan's own minimum on its own Hamiltonian, nothing differenced across the two regions - which is exactly what ¶409 licensed in pairing 129 with 136. **BUT the mutant's surface has a cusp the WT's does not.** Across points 10->11 the **hydroxide leaves Zn2** (2.396 -> 3.507) and **the metals separate 4.252 -> 5.172 A**, with the energy dropping 4.19 in one step, where the WT's peak is smoothly rounded. Chemically sensible - O01 becomes a substrate-bound alkoxide and cannot bridge - but **the scan crossed a basin boundary, so 18.46 is a LOWER BOUND**: the true saddle is off-grid and can only be higher. **The honest claim is "at least 3.9 higher", and the two numbers are not equally well determined.** A `neb`/`ts` saddle search is what would settle it; not proposed, since ¶342 applies until the rest of the chain says whether this step is rate-determining. **`dmattackmin` submitted as job 34974066** (`same_as dmxtb8` read from `config.yaml`, the strong form, 1 key differing) **to test whether the non-bridged basin `scan_15` sits in is a real minimum at all**.

**IT IS REAL, AND A GATE LIMIT CAME WITH IT (¶444).** `dmattackmin` converged in 29 steps and **moved every distance by less than 0.01 A** - constraint released, geometry unchanged - so the post-cusp basin is a **true minimum** and ¶443's scan tail is not suspect. **The mutant's tetrahedral intermediate is a mono-zinc alkoxide:** C-O formed at 1.450, alkoxide on **Zn1 alone** (2.086) with **Zn2 3.594 away**, metals **5.199 A** apart, amide lengthened to 1.488, and **Zn2 swapped jobs** onto the substrate carboxylate (O4x 1.958) with His226 tightening (NE2 1.971). **Zn2 is NOT stabilising the leaving nitrogen here** - Zn2-N1x recedes 2.922 -> **3.658** - which bears against the live rival `the-metal-can-both-carry-the-nucleophile-and-stabilise-the-leaving-nitrogen` for this arm at this step; `dmringopen_d` has a `B:2:ZN / C:1:N1x` row to see whether it returns. **And a limit found by checking rather than assuming: a clean `same_as` does NOT imply comparable energies.** `dmattackmin` ran **452** active atoms against `dmxtb8`/`dmattack`'s **446** - a strict superset, the metals separating having pulled six more atoms inside the 8 A sphere - so the relaxed intermediate **cannot** be quoted against the reactant, and the 2.63 kcal/mol I was about to write is not available. **The active set is computed from `actradius` plus the structure, not stated in the config, so no `require` block can catch this.** ¶443's profile is untouched (446 throughout). **The same trap sits in the WT chain** at `attackmin`-after-`aspxtb8`; not chased, but any future WT geomopt-against-scan difference must check it. **`dmattackmin_w` submitted as job 34974302** - the step where the water joins, 136 -> 139. Note `D:3029` has drifted to **3.976 A** from N1x, against the WT `D:2550`'s 3.158, so **whether it is even positioned for the transfer is now a question rather than an assumption**.

**AND THAT QUESTION WAS ASKED THE WRONG WAY ROUND (¶445).** `dmattackmin_w` converged in **68 steps**; adding `D:3029` to the region moved the framework under 0.1 A and the breaking bond not at all, so ¶444's mono-zinc alkoxide stands (Zn1-Zn2 5.195, C4x-N1x 1.490, Zn2 still off the nitrogen at 3.786). Energies not comparable with `dmattackmin` - 136 QM against 139, ¶207 proper - and note the active count is **452 in both**, the sort of coincidence that invites a careless reader to difference them. **I measured water-to-nitrogen, saw 3.976 -> 4.280, and was drafting "the mutant's water has drifted out of position". Wrong premise:** ¶436 established the WT water stabilises the **in-flight proton H03**, not N1x. Measured properly the picture inverts - **water-O...H03 4.461 (WT) against 2.985 (mutant), water-O...O01 4.603 against 2.671, water-O...N1x 3.158 against 4.280** - so **the two arms' waters sit at opposite ends of the proton's path**: the WT's waits at the destination, the mutant's is already at the origin. **And the mutant's proton starts closer to its target**, H03...N1x **2.253** against 2.464, on an otherwise near-identical intermediate. Which arrangement favours transfer is **not readable off a static geometry** - the grid measures it. **`dmringopen_d` submitted as job 34974500**, 15 selectors resolved, cross-arm `same_as` template-deep, 96 points ~8 h. It must answer: does H03 reach N1x at all (WT was 70/96 with the water, 0/96 without); does **Zn2 return to the leaving nitrogen** as the ring opens, the direct test of the ¶283 rival; and the ring-opening barrier. **The route is now fully submitted.**

**Our own structure, added to the record 2026-11-06 (¶217).** `dmCSR-1 S214D`,
**1.27 Å** (one Zn) and **1.47 Å** (two Zn), at
`University/Undergrad/Honours/SCIE4481/bioinformatic_data/MM/Structure/CSR/dmCSR_mutant_{1,2}metal_refine_*.pdb`,
numbering BBL **−42**. **The single zinc sits at Zn2** (Asp78 OD2 2.13, His79
2.12, His212 2.18 — the DHH set), and **Zn1 is only 0.53 occupied** even in the
two-metal form; the manuscript attributes Zn1 binding to the presence of
substrate. It is the double mutant, so **it contains no Lys226 and is not a
wild-type reference** — but it confirms in-house that an available Zn2 ligand set
takes the carboxylate at ~2.1 Å. Accession still pending.

**THE TWO-METAL OCCUPANCY SPLIT, MEASURED 2026-12-03 (¶374).** In
`dmCSR_2metal.pdb` the **restored D-H-H Zn2 site is 1.00 occupied** (Asp91 OD2
1.92, His92 NE2 2.23, His225 NE2 2.34 - the Q93H/K226H histidines in our
numbering) and the **native H-R-H Zn1 site is 0.53** (His163 NE2 2.10, His87 NE2
2.20); `refine_16` is identical and its one-metal form keeps only the Zn2 metal.
So the 0.53 at Zn1 is measured against a *full* engineered Zn2, not against a
vacancy, and **a restored Zn2 outcompetes the native Zn1 for the first
equivalent of zinc** - evidence that CSR-1's Zn1 site is intrinsically a poor
binder. In the WT frame the 1.00 metal's only contact under 3 Å is **Lys254 NZ
at 1.98 Å**, impossible, which re-confirms the pasted pair below. **No occupancy
figure in these files is a wild-type measurement; cite 6DQH instead.**

**¶277 EXTENDS THIS: that directory holds the WHOLE PANEL, and the two files named here are the LEAST useful of it.** Identified by pairwise sequence alignment of chain A rather than by filename:

    CSR_truncated_2metal.pdb            WT CSR-1          46-303   P 32 2 1
    dmCSR_2metal.pdb                    dmCSR-1 (plain)   15-273   P 21 21 21
    dmCSR_mutant_2metal_refine_16.pdb   dmCSR-1 S214D     10-259   P 21 21 21

WT -> plain dm is **TWO** substitutions (Q121H, K254H), ratio 0.9865; plain dm -> S214D is **ONE** (S214D), ratio 0.9784. So we hold the wild type, the double mutant AND its aspartate variant, each one or two residues from the next - a controlled ladder, in-house.

**THE ZINCS IN THESE FILES ARE ONE PASTED PAIR.** The `ZN` records in the WT and plain-dm files are **byte-identical** - same serials, coordinates, occupancies (1.00 / 0.53) and B-factors (14.90 / 11.89) - in two crystals of different space groups. The pair is native to the **double mutant**: in the WT frame the full-occupancy one has no D/H/H triad to sit on and lands 1.98 Å from Lys254 NZ. **So ¶216/¶217 STAND - no wild-type CSR-1 structure we hold has an experimental metal.** Do not read the WT file as a metal-bound wild type.

**But its PROTEIN frame supersedes 6DQH, and the WT arm now starts there (¶277).** 1996 ANISOU records, wild type at every site position (HIS116 ARG118 ASP120 GLN121 HIS192 SER214 LYS254 LYS263), **zero reverts** against 6DQH's R118H, and no crystallisation phosphate against 6DQH's (¶276). With the metal at the two-histidine site it gives **Asp120 OD1 4.67 / OD2 5.14 / CG 5.36** and the salt bridge at **2.83** - matching 6DQH's experimental 4.28 / 5.14 / 5.15 / 2.79 to within 0.4 Å, OD2 identical. That agreement is what distinguishes this graft from the one ¶216 voided: it manufactures no contact and leaves the carboxylate OUTSIDE the 3 Å restraint radius, so the Asp92 problem does not re-enter through the starting frame. **The one quantity the graft cannot certify is N-Zn-N: 117.2 deg here against 105.4 (plain dm) and 102.2 (S214D) at byte-identical metal coordinates**, so the 12 deg is the protein's and the wild-type site is apo-open.**

**¶279 WITHDRAWS THIS WHOLE PARAGRAPH'S RECOMMENDATION.** `CSR_truncated_2metal.pdb` is **not an original**: only two files in that directory carry PHENIX refinement records (`dmCSR_mutant_1metal_refine_12`, `dmCSR_mutant_2metal_refine_16`, both dmCSR-1 **S214D**), and the rest hold **four different `CRYST1` cells while sharing one set of zinc coordinates** - so the whole directory was superposed into a common frame with the metals harmonised, `AIM1_*` included. The one-metal zinc record (occ 0.70, B 9.03) is `refine_12`'s, so **the wild-type files' single zinc is the S214D mutant's zinc.** The WT protein coordinates are still a real refinement, but the file is a derivative and nothing else about it can be verified without the original. **So ¶216/¶217 stand and 6DQH is NOT superseded.** There is no original for wild-type CSR-1 and none for the plain double mutant in that directory; for those the deposits are the only originals.

**MUTANT ARM = `dmCSR_2metal.pdb`, the PLAIN double mutant, not S214D (¶277).** Two substitutions from our WT file, Ser214 intact so the intersite serine is held constant and the M2 site is the only variable, and its metals are the real ones. S214D is confounded by construction (removes the serine AND installs a carboxylate) and its phenotype is not one thing; it keeps a cheaper structural arm for later.

**NUMBERING, settled from our own crystals (¶277, answering ¶261).** The WT file has LYS at **both 254 and 263**, and the one the double mutant replaces with histidine is **254**, by alignment; the serine S214D replaces is **214**, by alignment. So ours are **S214 / K254**, and the manuscript's `K263H` does not name this file's lysine. ¶261 asked which of `S214D` and `K263H` is not BBL; the answer is **`K263H`**. To be put to the lab with the alignment attached.

**THREE TRAPS IN THAT DIRECTORY (¶277).** (1) The atom named `ZN1` is this project's **Zn2** and `ZN2` is its **Zn1** - every file here labels them the opposite way round. (2) The `*_1metal` files keep a DIFFERENT metal (occ 0.70, B 9.03) which in the WT frame sits on **Lys254, not in the catalytic site**. (3) **`CSR_nontruncated_1metal_fixed.pdb`, the ancestor of this project's entire live lineage, is corrupt at the metal** - occupancy forced to 1.00, B zeroed, all 2114 ANISOU records gone, and **Zn-Asp120 OD2 1.38 Å** with Zn-Lys254 NZ 1.95. That is presumably why its zinc was replaced with 6NC5's ZN302; the replacement is sound, but anything else inherited from this file needs checking against `_original`.


**THE METHOD'S OWN LIMIT, settled 2026-11-07 (¶232).** **GFN2-xTB
over-coordinates this zinc.** Given `relax10`'s last frame - Asp92 4.3 A from
the metal, salt bridge formed, four deposits behind that geometry - 32 ps of
unrestrained GFN2/MM dynamics (`aspqm2` chunk 1, job 32416288) brings the
carboxylate in as a **bidentate chelate between 7 and 8 ps** and holds it for
the remaining 24: Zn-OD2 **2.10 A at 78% occupancy**, Zn-OD1 2.29 at 53%, Zn-CG
5.50 -> 2.52, no recrossing. Confirmed independently from the live `xtb_.xyz` QM
region (Zn neighbours O 1.813, N 2.023, O 2.030, O 2.074, N 2.294, C 2.389).
**Lys226 kept all three NZ protons throughout and the salt bridge held at 2.87 A
mean**, so this is not downstream of the proton transfer - ¶216's mechanism for
the collapse is retracted. This answers the question open since ¶9, in the
affirmative, **as pre-registered on 2026-11-06 before the result existed**.
Consequences: the **def2-SVP QM/MM optimisation is the instrument of record for
Asp92's position**, not a refinement of GFN2; a GFN2 Zn-Asp92 PMF (item 11)
would measure this bias rather than a free energy; and **no crystallographic
claim changes** - a method artefact cannot refute four deposits. Also measured
in the same chunk: **HOH3095 leaves** (0% inside 2.5 A, HOH3171 3%), as rule 4
predicts, but the sphere is five-coordinate anyway because the carboxylate's two
oxygens took the vacated places. And the complex **dissociates** - Zn-O2x to
4.32 A mean, attack coordinate 5.6-6.2 A after 22 ps - so **nothing energetic
may be taken from these frames**.

These are not to be re-derived. Each gives the entry that settled it and, where
one exists, the entry that wrongly contradicted it later.

### The enzyme and the site

| Fact | Status | Entry |
| --- | --- | --- |
| CSR-1 is a B3-subclass MBL from *Cronobacter sakazakii*, UniProt A7MFY4, published as characterisation only (Pedroso 2020) | settled | ¶22 |
| **No published kinetics for CSR-1 with meropenem, and no published mechanistic study.** The user has measured kinetics and is **withholding them** so the computation stands alone | settled | ¶22, ¶40, **¶178** |
| The Zn1 site is **H-R-H**: Arg90 (BBL R118) where canonical B3 has a third His | settled | ¶22, user correction ×2 |
| The site is **mono-zinc**; no Zn2 to stabilise the anionic leaving nitrogen | settled | ¶22, ¶107 |
| **Zn2 is vacant in the wild type, by positive evidence:** 6NC5's `SEQADV` shows HIS A92←GLN and HIS A225←LYS as engineered mutations restoring a canonical Zn2 ligand set. The only way anyone put a metal in Zn2 was to engineer two of its ligands back | settled | ¶22/¶40, audit §3(a) |
| The modelled zinc is **crystallographic**: 6NC5's ZN302, whose own ligands His87/His163 are *not* mutated. The wild-type crystals are metal-free because of affinity and crystallisation, not an absent site | settled | ¶40 correcting ¶22 |
| **6NC5 is a Zn2-site mutant and is NOT a wild-type reference for Asp92. 6DN4 is.** | settled | **¶108** — then contradicted by ¶145, re-settled by ¶179 |
| BBL mapping: H116—>His88, R118—>Arg90, ¶120—>Asp92, Q121—>Gln93, H196—>His164, K254/263—>Lys226 **[AMBIGUOUS, ¶261: 6DN4 numbers the catalytic lysine 254 and 6DQH numbers it 260, while both agree at Asp120 — so the offset is not constant. In 6DQH, 254 is an ASPARTATE and 263 an ARGININE. Name Lys260 in any 6DQH-based build.]** **RESOLVED for our model and 6DN4, ¶267: BBL = ours **+28**, constant at all seven site residues (88/90/92/93/164/186/226 -> 116/118/120/121/192/214/254), identities H,R,D,Q,H,S,K confirming. So our Lys226 is BBL **254** and our His164 is BBL **192**. ¶261 remains true as a statement about *deposits*: 6DQH numbers that lysine 260, so the offset is not constant across files, and a 6DQH-based build must still name Lys260. Use BBL in prose, file numbering in every selector - a selector is addressed to a file, not a convention.** **¶267 RETRACTED by ¶269: that resolution is WRONG and the `[AMBIGUOUS]` flag STANDS.** No CSR deposit is in BBL numbering - all four are strictly sequential with no insertion codes (6DN4 29-303 consecutive), so the "+28" is 6DN4 offset, not BBL. Deposits give our His164 -> 192 and Lys226 -> 254/260; the literature and the manuscript give **His196** and **Lys263**. The BBL mapping for our seven site residues is NOT derivable from any file we hold and must come from the Garau 2004 alignment or Pedroso 2020. Until then use OUR model numbering in prose and label any BBL number as a literature quotation.** **¶270 sets the convention: OUR numbering primary, the other number alongside it where one exists; selectors always ours. The authoritative table for all seven site residues across our model, 6DN4, 6DQH, 6NC5, dmCSR-1 and the papers is the FIRST section of `reference-structures.md` - use it instead of this cell.**. 6NC5 is our numbering **–1**; 6DN4/6DQ2 are in **BBL numbering**. **Two corrections, measured 2026-11-05:** in 6DN4 the Zn1 histidine partner is **His192**, not His196 (His116 NE2 – His192 NE2 3.63 Å), and the lysine is **Lys254**, not Lys263 (Lys263 NZ is 20.4 Å from the site) | settled | ¶108, ¶179 |

### The crystallographic zinc sphere

| Measurement | Value | Entry |
| --- | --- | --- |
| 6NC5 ZN302, four ligands within 2.8 Å | HOH485 1.90, His163 NE2 2.09, HOH493 2.14, His87 NE2 2.22. **Caveat, measured 2026-11-05: both waters bridge to other zincs** — HOH493 to ZN301 at 2.08 Å, HOH485 to ZN303 at 1.88 Å. ZN302 is one site of a water-bridged zinc cluster, not an isolated four-coordinate sphere, so neither water's position is justified by this deposit once the neighbouring metals are removed | ¶108; caveat measured 2026-11-05, log entry pending |
| **No aspartate on ZN302** | Asp91 OD2 4.20 / OD1 4.22 Å from ZN302 itself; 4.82 / 4.13 Å from His87 NE2 — *in the mutant, whose ZN301 holds that same carboxylate at 1.95 Å* | ¶108, ¶179, ¶208 |
| **Asp92 is a Zn2 ligand in every B3 structure, and never a Zn1 ligand** | Asp—>Zn2 1.95–2.27 Å, Asp—>Zn1 3.94–4.20 Å, in 1SML, 5K0W (both chains), 7UHI, 5AXO and 6NC5. **The contrast is the finding:** those enzymes have a Zn2 holding the carboxylate at ~2.1 Å, which parks it ~4 Å from Zn1. CSR-1 has no Zn2, and its wild-type geometry puts the same carboxylate **~1.4 Å closer, at 2.76 Å** — the second shell, not a bond. So the carboxylate moves in when Zn2 is absent, but only one shell, and **the 2.00 Å collapse in our QM/MM overshoots it.** That remains an artefact. **Revised 2026-11-06 (¶216): the carboxylate does not move in at all.** 6DQH, the one Zn1-bearing deposit that keeps the lysine, puts it at **4.28 Å from the metal** — inside the 3.94–4.20 Å range the Zn2 enzymes give, not 1.4 Å closer. The lysine holds it where a Zn2 would | measured 2026-11-05 |
| **In wild-type CSR-1 it is Lys226 that holds Asp92's carboxylate: Lys254 NZ – Asp120 OD 2.99 Å in 6DN4** | A salt bridge. Where canonical B3 has Zn2 at ~2.1 Å, CSR-1 has the lysine ammonium at 2.99 Å — the RQK thesis with a crystallographic number behind it. **Consequence:** deprotonating Lys226 removes what holds Asp92 off the metal, so Asp92 moving onto Zn1 is **downstream of the Lys226 proton transfer (¶204)**, not an independent xTB failure. Testable: the approach must FOLLOW the transfer in time. **Checked 2026-11-06 (¶216): the salt bridge is NOT an apo artefact** — 2.99 Å in 6DN4, 2.83 in 6DQ2 (both metal-free) and **2.79 Å in 6DQH, which holds a zinc at Zn1**, so the contact survives metal binding and the carboxylate stays with the lysine rather than splitting between the two | measured 2026-11-05 |
| How far is Asp92 from Zn1 in wild-type CSR-1? | **ANSWERED 2026-11-06 by 6DQH (¶216): 4.28 Å to OD1, 5.14 to OD2, 5.15 to CG, at 1.10 Å resolution** — the only deposit holding a Zn1 and the wild-type lysine at once, with the carboxylate on the lysine at 2.79 Å. Caveat: 6DQH is the R118H single mutant, so Zn1's third ligand is an engineered histidine two residues from the carboxylate. Superseded reading, kept: **Open, and no crystal answers it.** Every structure that pins the number has a Zn2 doing the pinning; the one Zn2-free WT deposit has no metal. All three values quoted as "the crystal" — 2.80 (ours), 2.68 (void), 4.20 (a Zn2-occupied mutant) — are measurements of something else | measured, open |
| Asp92's conformer across CSR-1's own three crystals | **6DN4 (WT, 1.99 Å, B 15–16): 3.00/3.07 Å from His116 NE2 — the closest of the three.** 6DQ2 (mutant S60, B 53–66): 4.28/5.49. 6NC5 (Zn2 mutant): 4.13/4.82. **Neither WT deposit contains any metal** (6DN4: 347 waters and nothing else; 6DQ2: 63 waters + phosphate), so no Zn–Asp92 distance exists in any wild-type structure. **Corrected 2026-11-06 (¶216): there are FIVE deposits, not three** — 6DQH (R118H, **1.10 Å**, one Zn at Zn1, lysine intact) and 6DR8 (triple mutant, 1.48 Å, two Zn) were never cited here. 6DQH is the best data in the system and the only one that measures Zn–Asp92 with the lysine present | **¶179**, remeasured 2026-11-05 |
| **Zn–Asp92 OD2 in the wild type: 2.68 Å** — 6NC5's ZN302 superposed into 6DN4 on the two histidine rings, fit RMSD 0.184 Å. Our model has 2.80 | **VOID as a wild-type value, 2026-11-06 (¶216).** 6DQH measures the real thing — a metal actually present — at **4.28 Å to OD1 and 5.14 to OD2**, 1.5–2.4 Å further out. The superposition transplanted a metal into an **apo** structure, so it measured where the apo carboxylate sits relative to where a metal would be, not where it goes once a metal is there. Still correct as what it is; no longer the starting distance. Superseded detail, kept: independently reproduced 2026-11-05 at three atom sets: ring only (10 atoms, fit RMSD 0.189 Å) gives **2.71**, ring+CB (12, 0.226) **2.73**, ring+CB+CA+N+C (18, 0.256) **2.76**. A 0.05 Å spread over an 8-fold change in fit basis, and within 0.08 Å of ¶184. It is a MODEL value, not a crystallographic one (6DN4 has no metal) — but a robust one | **¶184**, confirmed 2026-11-05 |
| **Asp92 OD1 in the same frame: 3.88–3.90 Å** | ¶174 restrained it at **3.81 Å** as an explicit judgement call, outside the 3.0 Å rule. The superposition puts it at 3.90 Å: **the judgement was right to within 0.09 Å** | ¶174, confirmed 2026-11-05 |
| **Zn–Lys226 NZ in the same frame: 4.13–4.19 Å** | Outside the 3.0 Å radius, so the metal rule does not reach the lysine. What does reach it is the salt bridge below | measured 2026-11-05 |
| Gln93 is remote, from the crystal as well as the trajectory | NE2 **7.10 Å** from the zinc in 6DN4; 7.95–9.88 Å from the ligand over 34 ns | ¶184 + ¶173 |
| Therefore: the carboxylate is **mobile**, and the only well-ordered wild-type copy has it close | measured, open | ¶179 + ¶151 |
| L1 7UHI/7UHJ, the only measured B3 Michaelis complex | intact carbonyl **2.53/2.63 Å** from Zn1; ring N and C-carboxylate on Zn2 | ¶156 |
| CSR-1 vs L1 similarity | 39.0% identity, 221/249 core, **1.05 Å CA RMSD** — closer than L1 vs SMB-1 | ¶158 |

| Histidine tautomers | **The two zinc ligands are HID with NE2 facing the metal in every run** — so the HE2-on-everything source file ¶21 found never reached a production system. 53 HIE, 150 HIE agree everywhere. **His112 is HIE in CSR_ligand/CSR_hydrolysed and HID everywhere since**, unattributed to any source; it is 15.5 Å from the zinc and mechanistically irrelevant, so set `112: HIE` in future builds and rebuild nothing (¶189) |
| His164 HID vs HIE is still open | a chemistry question, not a parameterisation error: its NE2 is 3.2 Å from the developing oxyanion, so the tautomer decides whether the oxyanion has an H-bond donor (¶7, still plan item 5) |

### Pipeline rules that are now enforced, not merely intended

| Rule | Status | Entry |
| --- | --- | --- |
| Coordination restraints are detected **per atom**, not per residue | settled (fixed 2026-11-02) | ¶175, ¶176 |
| Detection cutoff is **3.0 Å**; everything it finds is restrained at the distance the structure has | settled (user's rule) | ¶174 |
| Restraints are stored as **selectors**, never atom indices | settled | ¶115, ¶116 |
| A chosen restraint in one run may not become a detected one in the next (**laundering refusal**) | settled | ¶68, ¶71 |
| `rigid_water: false` by default for gradient stages | settled | ¶137–¶142 |
| OpenFF **renames ligand atoms**; the map is recorded and warned about | settled | ¶168, ¶169 |
| Coordination occupancy is measured **over the whole trajectory**, not from `md`'s two frames | settled (stage added 2026-11-01) | ¶167, ¶177 |
| Hydrogens are checked on every built system, and the ligand's formula against its SMILES | settled | ¶172 |

---

## 2. Void — do not reuse these results

| What | Why | Entry |
| --- | --- | --- |
| Everything ¶28–¶70 | **restraint laundering**: run 2 froze run 1's imposed 1.94 Å Zn–carbonyl holonomically. Six constraints where there were four | ¶67, ¶68 |
| `scan_H1_f00497`, `scan_H2_f00395`, ¶81's pair, ¶105's endpoint | frozen-QM-water bug and/or `$set` rigid-water convergence; **flagged, never re-measured** | ¶36, ¶137–¶142 |
| ¶143's "the crystal's 2.80 Å sits 5.4–7.9 kcal/mol up this curve" | rested on 2.80 Å being crystallographic | ¶145 |
| **¶145's own 4.20 Å "crystal" value** | it is 6NC5's — the Zn2 mutant — which ¶108 had already excluded as a WT reference | **¶179** |
| `md_wt100`, `md_wt100b` and everything descended from them | **zinc six-coordinate in 4995/5000 frames**, Asp92 OD2 bound at 2.07 Å in 100% | **¶177** |
| `md_prod100` (34 ns before the NaN) | site rearranged: Asp92 to 2.03 Å, ligand turned over, O2x travelled 4.75 Å onto the metal | ¶173 |
| `prod100b` | withdrawn: it restarted from a frame of the above | ¶173 |
| Any mechanistic claim resting on the docked pose | no Vina pose puts an atom within 5 Å of the zinc; pose 2 is **7.23 Å**, and the structure being run is **5.15 Å** from L1's measured pose | ¶126, ¶156 |

**No reaction path has ever been computed.** `neb` has never completed, `ts`
has never run; there is no barrier, no transition state, no IRC, no
intermediate. (Audit headline, confirmed against ¶144.)

---

## 2a. The substrate pose — settled, and not to be re-litigated by reverting (¶194)

**There are two poses in this project and the project chose the second one.**

| pose | Zn–O1x (side-chain OH) | Zn–O2x (carbonyl) | builds |
| --- | --- | --- | --- |
| hand-built near-attack, **the user's own** (¶20) | 13.3–14.0 | **2.34–2.55** | `CSR_ligand`, `CSR_hydrolysed` |
| docked pose 2 **pulled onto the metal** by two hand restraints (¶68) | 3.82 | 1.94 | `CSR_crystal_v2` |
| **Vina docked pose 2, as docked — chosen deliberately** (`model: 2`, ¶68) | 3.13 | **5.43** | `CSR_crystal`, `CSR_nac`, `CSR_unrestrained2`, **`CSR_wt`** |

`CSR_ligand`/`CSR_hydrolysed` are the user's own builds and the pose used for
most of the early work. **It was then deliberately set aside for the docked
pose.** Transferring it back is undoing a decision, not fixing a regression —
proposed on 2026-11-03 and withdrawn the same day.

**The carbonyl is unrestrained on purpose.** ¶98: *"the substrate gets one
restraint on the attack coordinate at the distance the docked pose already has.
Nothing asserts the carbonyl coordinates the zinc."*

**The one restraint that holds the substrate is on the attack coordinate**,
`[C:2:O01, C:1:C4x, 3.47]`. With it, the substrate held through 100 ns
(¶100/¶101, Zn–O2x 5.47 Å). Without it, it leaves.

**The MD length is 10 ns, measured rather than assumed (¶226).** The pipeline
said 100 ns. `wt100c` did finish its 100 ns — 25,000,000 steps at 4 fs, final
T 300.70 — and its last frame survives in `CSR/CSR_wt/md_wt100c_results/`,
so the comparison can be made frame against frame. **CA RMSD against `eq6`'s
10 ns frame is 1.52 Å** (275 CA, same solute: 1 ZN, 51 mer, 2 OH), median
per-residue deviation **1.01 Å**, and the eight site residues move
**0.40–1.48 Å** — all inside `eq6`'s own 0.63 Å CA RMSF and ~1.1 Å RMSD
plateau. The five residues past 4 Å are 275, 273, 131, 1 and 8: termini and one
loop. Over the real 100 ns, T is 301.00 ± 1.27 in the first 10 ns against
300.97 ± 1.26 in the last, and potential energy moves 300 kJ/mol out of
656,600 — 0.4 σ — flat from the third decile. **90 further nanoseconds move the
fold less than one trajectory's own fluctuation**, so 10 ns is the baseline for
both arms. Both existing 100 ns runs are separately unusable as QM/MM starts,
for restraint reasons rather than length ones: see ¶194 and ¶226.

**And that 10 ns is NVT production, reached through NPT, with no warm-up
(¶227).** The standard mcube pipeline, read out of `src/mcube/md.py`, is
**minimise → NPT box equilibration → NVT production**, the production length
being `nvt_time` in ps. An audit of all 17 `md` sections in `site.yaml` found
**none setting `skip_npt` or `skip_nvt`**, so every CSR MD run has been
NPT-then-NVT.

**`gentle` is OFF.** The library default is `false` and the README is explicit
that it is "for a system that will not start otherwise": it is 0.055 ps of
annealing plus **40 ps of ordinary 300 K MD *before* NPT**, so after a
successful minimisation it buys nothing NPT does not, and those 40 ps are long
enough for a force-field artefact to develop in a box that is not yet
equilibrated — on this system, coordination drift, which is what the restraints
exist to prevent. **The trap:** each CSR run directory's base `md` block
overrides it to `gentle: true`, so a section that stays silent inherits the
warm-up. `eq6` and the three `asppull` stages each ran it, so the 15 ns lineage
carries 160 ps of pre-NPT 300 K MD it did not need — small, and not a reason to
re-run anything.

**A future MD section states `nvt_time: 10000` and `gentle: false`, and leaves
`skip_npt`, `skip_nvt` and `npt_timestep` alone.** Both arms the same.
`gentle: true` is a diagnosis for a system that will not start, logged with the
error that prompted it, never a default. `relax10.sh` exits non-zero before
`sbatch` if the merged config is not that. Note that for a non-membrane system
**`npt_time` is silently ignored**: NPT runs in 10,000-step blocks to a
volume/density convergence threshold, so its length is self-certifying rather
than configured.

**What is still open:** whether the docked pose is right at all. 7UHI/7UHJ put
L1's carbonyl at **2.53/2.63 Å from Zn1** (¶123, which withdrew ¶40's claim
that inner-sphere coordination was unestablished), and the docked pose never
makes the carboxylate–Arg contact every other MBL substrate complex shows. That
is the blocking scientific question (¶89) and it is to be settled on evidence,
**not** by reverting to an older build.

**And a substrate leaving an MM run is a statement about the restraint list,
not about the pose.** Mistaken for the latter twice — ¶89, then ¶192.

## 2b. Is there a usable QM/MM starting structure? NOT YET, but the blocker has moved (¶195 measured, superseded in part by ¶197)

**Read 2f first, then 2d.** 2f narrows this section's hysteresis claim: a
**neutral, weakly bound** donor does cross the coordination boundary in 50 ps,
in both directions - batch 1's unrestrained carbonyl went from 2.58 A to 66%
occupancy inside 2.5 A. What has never been seen crossing is an anionic or
chelating donor already on the metal, and that is all the evidence supports.
"QM/MM cannot cross the boundary" is not a reason to discount a sphere.

**Read 2d first.** `mich_eq5` now has the carbonyl distance, the attack
distance and the coordination number in ONE structure, which nothing in the
table below does. What it fails is the attack ANGLE. The table remains the
record for the 84 pre-rebuild frames.

`site.py check` over all 84 last frames. **One frame in the project is
accepted** — `CSR_crystal_v2/qmmm_results/QM_MM_lastframe.pdb` — and it has a
six-coordinate zinc with Asp92 OD2 at 2.04 Å and an attack angle of 26°.

**The two halves of a Michaelis complex are never in the same structure:**

| what | best frame |
| --- | --- |
| attack geometry (3.0–3.5 Å, 95–120°) | `naclong` 3.33/101°, `wt100b` 3.65/102° |
| carbonyl coordination (2.4–3.0 Å) | **only** `CSR_crystal_v2`, and only after QM/MM (2.56 Å) |
| four- or five-coordinate zinc | every frame is 5 or 6; **5 is now allowed** once the substrate is bound (¶196), so what disqualifies these frames is the 6, via Asp92 OD2, a bulk water, or Gln93 |

**Confirmed: a carbonyl held coordinated through MM stays under QM/MM.**
`CSR_crystal_v2` went in at 1.94 Å and xTB *relaxed it to* **2.56 Å** — inside
0.07 Å of 7UHI/7UHJ's 2.53/2.63 Å. Every frame whose carbonyl was uncoordinated
in MM lost the substrate under QM/MM (naclong 5.16→6.20, ¶111). So GFN2 is not
overbinding or expelling it, and **the carbonyl needs restraining in MM** — at
2.4–3.0 Å, not at 1.94.

**Read the previous paragraph as hysteresis, not as adjudication (¶197).** Held
in, it stays in; left out, it goes further out. The one inward move on record is
5.16→4.37, which never approaches the sphere. **No QM/MM run in this project has
crossed the coordination boundary in either direction**, so 1.94→2.56 is a
bond-length relaxation *within* the coordinated basin and is **not** evidence
that GFN2 would reject a wrongly-placed donor. The mechanism is in ¶96's
analysis: MM MD overfavours octahedral zinc (PMID 34748329), DFTB3 QM/MM MD
rectifies it, ours did not, and the reason is that **ligand exchange at Zn(II)
is slower than tens of ps**. A QM/MM MD therefore cannot settle whether a fifth
donor belongs on the metal; only a thermodynamic comparison can, which is P1.

**`CSR_ligand` and `CSR_hydrolysed` cannot be checked:** `B:1:ZN not in the
structure`. The user's own builds predate the current chain naming, so no
`site.yaml` selector resolves. Remapping their chains makes them checkable
without re-running anything, and they are the only frames whose pose has the
carbonyl near the metal with no frozen MM constraint.

## 2c. The coordination number, and the rebuild (¶196, the user's decision)

**Five is allowed once the substrate is bound. The target is still four.** The
resting site is four-coordinate — 2 His + 2 waters (¶120). On binding, the
substrate **displaces** one of those waters; the other becomes the nucleophilic
hydroxide, and the carbonyl takes the vacated position: 2 His + hydroxide +
carbonyl = **four**. Five is not rejected, for two separate reasons:

- GOB-18's B3 site expands four- to five-coordinate on substrate binding
  (`reference-structures.md`), so a retained second water is a real
  possibility, not a build error.
- Asp92 OD2 sits at **2.80 Å** as a second-shell contact (¶120). **[Refined 2026-11-05.]** No crystal measures this directly — neither WT deposit holds a metal — but placing 6NC5's ZN302 into 6DN4's frame gives **2.71–2.76 Å**, so 2.80 is right as a model value and wrong only in being called the crystal's. The Zn2-occupied mutant's own 4.20 Å is a different quantity: see below.
  A frame where it drifts inside the 2.5 Å measurement radius counts as five
  here while being nothing of the kind chemically.

Both `michaelis_hypotheses` coordination criteria are now `[4, 5]`. The old
`[4, 4]` was rejecting correct structures for being correct.

**`eq5` is the rebuild that follows.** ¶195's finding was that each run had ONE
of the three Michaelis properties, so `eq5` restrains all three at once, from
`CSR_crystal_v2`'s input pose (1.94 → 2.60 Å is a small move; 5.43 → 2.60 is
not):

| restraint | why |
| --- | --- |
| `[C:2:O01, C:1:C4x, 3.47]` | the attack coordinate, which `wt100c` **replaced** rather than added to (¶194) |
| `[B:1:ZN, C:1:O2x, 2.60, 500]` | the carbonyl on the metal. Within 0.04 Å of what GFN2 chose for itself (2.56) and 0.03 Å of L1's 2.53/2.63. **Not 1.94** — nothing measures that, and holding it there is what made crystal_v2's attack angle 26–30° |
| `[B:1:ZN, A:92:OD1, 3.81, 500]` | OD1 pinned out, as on every arm since ¶130 |

**500 kcal/mol/Å², not 50.** ¶191 measured a 2.80 Å restraint sitting at a mean
of 2.44 Å — a 0.36 Å offset is a systematic ~36 kcal/mol/Å force, not thermal
spread, and offset goes as F/k. At 500 the restrained mode's period is ~53 fs, so
`eq5` sets `nvt_timestep: 0.002` — 26 steps per period, where the 4 fs this
run directory inherits would give 13. The MM site
is deliberately rigid: MM cannot be trusted for coordination (¶174), and QM/MM
is what decides it (confirmed in ¶195).

**Measured, not assumed (2026-11-03).** Re-running the criterion over all ten
NVT frames moved four coordination verdicts to PASS (`crystal_v2`, `nacgpu`,
`unrestrained`, `unrestrained2` — all 5) and **changed no overall verdict**:
every one still fails `Zn - carbonyl O2x`. The blocker was never the
coordination number. And `CSR_crystal_v2`'s QM/MM sphere is `D:1:HOH 1.98,
Asp92 OD2 2.04, His88 2.06, His164 2.08, hydroxide 2.21, carbonyl 2.56` —
removing `D:1:HOH` leaves exactly five, and that frame then passes both the
carbonyl distance and the coordination number, failing only the attack
geometry. So `remove_residues: [D:1:HOH]` is the right selector for this
system, measured in the structure it will be applied to.

**A rebuild is a new run directory.** `preprocess` takes no `--section`, so
`remove_residues: [D:1:HOH]` and `coordination_force: 500` go in the new
directory's own `preprocess.inputs`, with `eq5` as the `md` section on top. The
water selector must be checked against the **merged input**, not the final
system — preprocess refuses a name mismatch rather than deleting the wrong
residue.

**`preprocess.inputs.remove_residues` is new in the library** (¶196). There was
no config route to displacing a water; the only way was to edit the input PDB
by hand. It takes `CHAIN:RESSEQ:RESNAME`, runs before solvation (deleting a
water afterwards just lets the solvent refill the position), takes ANISOU and
CONECT records with it, and refuses the whole request if any selector misses.

## 2d. `mich_eq5`: every restraint held and the structure is still rejected (¶197, measured)

**Status: measured, open.** 31721717 COMPLETED in 35.1 min, 10 ns at 2 fs on an
L40S, no NaN.

**All seven restraints held to better than 0.11 A** - carbonyl O2x 2.645 (set
2.60), Asp92 OD1 3.782 (3.81), O01-C4x 3.458 (3.47), hydroxide 2.035, His164
2.166, His88 2.193, Asp92 OD2 2.743. Nothing collapsed, nothing dissociated.

**`site.py check` under `carbonyl_on_metal` at `--at=reactant`: REJECTED.**
Four pass - carbonyl 2.65 (2.4-3.0), nucleophile 2.04 (1.9-2.2), coordination
**4** (4-5), attack distance 3.46 (3.0-3.5). **This is the first structure in
the project to hold all three of ¶196's criteria at once**, so ¶195's blocker is
gone. Three fail: the closest substrate oxygen is O1x 2.06 where O2x is wanted,
the **O01-C4x-O2x angle is 56 degrees against a 95-120 window**, and Asp92
OD1-O01 is 5.81 A against 2.5-3.2.

**One unrestrained atom explains the angle.** `mer`'s **O1x** - the
6-(1-hydroxyethyl) alcohol oxygen, identified from O1x-C2x 1.39 A with C2x
bonded to two carbons, against O2x-C4x 1.24 with C4x-N1x 1.35 for the lactam
carbonyl - coordinated the zinc at **2.06 A**, closer than the restrained
carbonyl and as close as the anionic hydroxide. It sits between them, both at
76.8 degrees from it, squeezing the OH-Zn-O2x angle to 76.8 where **106.7-128
degrees** is needed for a legal attack angle. 107 degrees is merely tetrahedral,
so `carbonyl_on_metal` and Burgi-Dunitz are **not** mutually exclusive - the
fifth donor is what closes the angle.

O1x was at 3.13 A in the October pose and outside the 3.0 A sphere at
preprocess, so nothing restrained it: **`fill_restraints` can only restrain what
is inside the radius when it looks**, and a donor arriving from outside during
the MD is the one case detection-time restraints cannot cover. Same failure as
`prod100b` (¶173), and `wtpostc` was already watching `Zn-mer O1x`.

**Whether O1x on the metal is real is NOT settled, and MM cannot settle it.**
Not for the reason given here before (corrected in ¶199): the MD **did** apply
the Li/Merz IOD parameters, so 2.06 A is not a collapse past a missing
repulsion - it is close to the 1.89 A minimum those fitted parameters define,
i.e. **the fitted Zn-O distance applied to the wrong oxygen**. `ions.py` says
why: a 12-6 term knows only distance and atom type, so it cannot tell an
alcohol from a hydroxide and rewards every oxygen in reach; only the
coordination restraints can, and O1x sat 0.13 A outside the 3.0 A detection
radius so none was placed on it. A carbapenem's 1-hydroxyethyl genuinely
chelating the metal is also not absurd. QM/MM decides it, per the standing
rule.

**Asp92 OD1-O01 needs its own restraint.** 5.81 A here against 4.76 in the
QM/MM frame. Pinning OD1 3.81 A from the **zinc** fixes the distance and not the
direction, and it pointed away; the restraint has to be OD1-O01 itself.

**The `md` stage's before/after coordination report is keyed per residue and so
can mislead.** It announced `LEFT B:1:ZN - C:1:O2x (was 1.94)` when O2x is at
2.645 A, inside the sphere and exactly where it was restrained: O1x became
`mer`'s closest atom and displaced O2x from a table that shows one atom per
residue. So the printed "after MD" sphere **omits a genuine donor**, the implied
count is short by one, and a restrained contact can be reported as broken when
it is not. Not an imaging artefact - the imaged and unimaged last frames agree
to three decimals. `postprocess` has `per_residue: false` for this; the `md`
reporter has no such option.

**Measured over all 10,000 frames (31736226), which settles the contamination
question.** At the 2.5 A radius: hydroxide **100%** (mean 2.03), His164 100%
(2.13), His88 100% (2.21), **mer O1x 97.9%** (2.18), Asn225 OD1 17.9% (2.81),
**mer O2x 0.3%** (2.60), Asp92 OD2 0.0% (2.77). Coordination number 4 in 8328
frames, 5 in 1638.

**O1x was there from the start, so no frame of this run is usable** - there is
no early clean window to take to QM/MM. And **the carbonyl is inside 2.5 A in
0.3% of frames**: its mean sits exactly at the 2.60 it was restrained to, and
2.60 is outside the 2.5 A bond radius *by construction*. By this project's own
standard the lactam carbonyl is not a ligand at any point in the run, while an
unrestrained alcohol is one for 97.9% of it.

**[WITHDRAWN 2026-11-03, ¶197 corrections, on the user's challenge. I called
this a conflict between two settled numbers; it is not one.** ¶124 already
settled it: thermolysin and CPA hold the nucleophile and the carbonyl on one
zinc, and the condition is that the carbonyl is **loosely** coordinated - one
oxygen tight (2.01, 2.19), the other loose (2.41, 2.98). A carbonyl at 2.60 Å
that is not counted as a bond at 2.5 Å **is** that loose oxygen, and ¶186's two
radii exist to express exactly this. The 0.3% occupancy is the design working.
Nothing needs changing, and at 2.60 Å "loosely coordinated" and "polarised" are
not a distinction these measurements can resolve.]

It also explains how `site.py` reports `PASS coordination number 4`: the four
are hydroxide + 2 His + **O1x**, with the carbonyl outside. Correct number,
wrong membership, and the criterion cannot see it because it counts donors
without requiring the carbonyl to be one. Testing properties one at a time can
pass a composition that would be rejected if asked directly.

**Asn225 OD1 is a second uninvited donor** - 17.9% occupancy, min 2.02 A,
unrestrained, and on no earlier arm's monitor list.

**Everything restrained behaved, across the whole run.** O01-C4x mean 3.47
(target 3.47), Asp92 OD1 mean 3.80 (3.81), Asp92 OD2 mean 2.77 against the
crystal's 2.80 at **0.0%** inside 2.5. **No ligand turnover**: the carboxylate
stayed at 5.93/7.05, so unlike `prod100b` this is one intramolecular donor, not
a reorientation. Incidentally, Lys226 NZ-O01 is inside 3.5 A in only 10.3% of
frames (mean 4.93), and Gln93 NE2-Asp92 OD1 averages 7.74 A - the Q of RQK has
no contact to decompose on this arm.

**Operational.** `postprocess` takes the **full config key** as its section
(`run.slurm postprocess postprocess_michpost`, not `michpost`); with the short
name the section is silently not found, the stage uses the plain `postprocess`
inputs, and the error reads `` `md` has no results `` as though the MD were
missing. The run wrote **12.7 GB** because every trajectory is kept twice, raw
and imaged, taking scratch from 269 to 286/300 GB.

## 2e. Frame 4374 is the best starting structure in the project (¶198, measured)

**Status: measured, open.** Found while building the cluster benchmark, not
looked for: it is the frame of `md_eq5`'s 10,000 with the longest Zn-O1x
(3.74 A), and `site.py check` passes **five of seven** criteria on it against
four on the last frame.

**It is the first structure in the project to pass `closest substrate O`** -
carbonyl O2x at 2.58 A with O1x out at 3.74 - which is the criterion that
encodes what `carbonyl_on_metal` actually claims. Also passing: carbonyl 2.58,
nucleophile 2.07, coordination 5, attack distance 3.50. Still REJECTED on the
attack angle (68 deg) and Asp92 OD1-O01 (5.67 A).

**The attack angle tracks O1x across three independent frames** - 1.92 A/39
deg, 2.06 A/56 deg, 3.74 A/68 deg - so ¶197's crowding mechanism is confirmed.
**It is also not sufficient.** In frame 4374 the five donors are hydroxide 2.07,
His164 2.13, **Asn225 OD1 2.19**, His88 2.23, carbonyl 2.58: Asn225 took the
site O1x vacated, the sphere stayed five-coordinate, and the angle opened by
only 12 deg. So what closes the angle is not O1x specifically but that this site
keeps a **fifth donor** in MM whatever is done, and a five-coordinate zinc puts
the nucleophile and the carbonyl too close together. Getting into the 95-120
window needs a genuinely four-coordinate sphere, which no MM run has produced.

**The production QM/MM starts here, and that is a selection, not a sample.**
31738709, `qmmm_michqm`, 50 ps of 300. Because QM/MM is hysteretic in this
project (see 2b), the starting donor set is what the run will report, so the
frame was chosen rather than taken from the end of the MD - and an extremum of a
distribution describes the reactant state we chose, not an equilibrium average.
Say so wherever this run is quoted.

## 2f. QM/MM batch 1 [PARTLY WITHDRAWN by 2g/¶201: the sphere is NOT the designed one - Asp92 bound at 2.00 A - and the attack angle is not impossible; the Burgi-Dunitz gate was being applied at the wrong point on the reaction coordinate]

**Status: measured. The remaining five batches are on hold pending the user's
decision, because more trajectory cannot fix what this found.**

50 ps of GFN2 from frame 4374, `qmmm_michqm`, job 31740139, COMPLETED. Analysed
as `postprocess_michqmpost` over 50 frames; the numbers are in `config.yaml`.

**The coordination sphere is the designed Michaelis one, for the first time in
this project**, and both donors MM had put there and QM/MM was meant to
adjudicate left:

| donor | occupancy inside 2.5 A | mean |
| --- | --- | --- |
| hydroxide O01 | 100% | 1.86 |
| His88 NE2 | 100% | 2.09 |
| His164 NE2 | 100% | 2.10 |
| Asp92 OD2 | 96% | 2.06 |
| **carbonyl O2x, unrestrained** | **66%** | **2.43** |
| 1-hydroxyethyl O1x | 10% | 2.82 |
| **Asn225 OD1** | **0%** | **5.86 (4.18 closest)** |

Coordination number 4 in 14 frames, 5 in 36.

**Asn225 is not a ligand.** 2.19 A at the start, never closer than 4.18 A over
50 ps, and it was in the QM region throughout. 2e's objection to frame 4374 -
that Asn225 took the site O1x vacated, so a genuinely four-coordinate sphere
was needed before the angle could be judged - is answered, in the direction
that removes it.

**O1x does not coordinate at the GFN2 level**: 10% inside 2.5 A against 97.9%
in MM. It started outside, so hysteresis predicts it staying outside and that
part carries no weight - but it reaches 2.27 A and comes back out, so it is
being sampled rather than held. With ¶198's dd of -5.92 kcal/mol and DFT's
+8.75, the O1x contact is an MM artefact.

**The carbonyl coordinates with nothing holding it.** Unrestrained for the
first time, starting at 2.58 A (outside the radius), it spends 66% of frames
inside 2.5 A at 2.43 A mean - on ¶124's loose-carbonyl precedent (thermolysin
2.41, L1 7UHJ 2.63, CPA 2.98) - and crosses the boundary in both directions
within 50 ps. **See 2b: this narrows the hysteresis claim.**

**The attack geometry cannot work, and the reason is arithmetic rather than
sampling.**

| quantity | over 50 ps | wanted |
| --- | --- | --- |
| O01-C4x attack distance | 3.82 mean, 3.16 min, 14% inside 3.5 | 3-3.5 |
| O01-C4x-O2x (Burgi-Dunitz) | **28.9 deg mean**, 0% in window | 95-120 |
| O01-C4x-N1x | 119.5 deg mean, 62% in 95-120 | - |
| O01...O2x | 2.86 mean | - |
| **O01-Zn-O2x** | **82.0 deg mean**, 0% in 150-180 | - |

The angle did not open; it closed, from 68 deg to 28.9, back inside the 24-54
band ¶34 measured over 791 frames. The last two rows say why. The nucleophile
and the carbonyl oxygen are **both on the same zinc, cis, 2.86 A apart**, and
with the carbonyl's own C=O at 1.25 A the triangle then fixes the attack angle
at 33 deg against 28.9 measured. Inverting it: **a Burgi-Dunitz angle of 105
deg needs O01...O2x = 4.31 A, which is O01-Zn-O2x = 180 deg.** The two oxygens
would have to be TRANS across the zinc. O01-C4x-N1x at 119.5 deg confirms the
picture independently - 28.9 + the ring's ~92 deg = 121 - so the hydroxide lies
in the plane of the carbonyl, on the oxygen's side, not above the carbon.

**The decision this forces, which is the user's.** At least three ways out, and
this run chooses between none of them: (1) the pose is wrong and a trans
arrangement is accessible on a five-coordinate zinc (axial-axial in a trigonal
bipyramid, 2 His and Asp92 equatorial); (2) the carbonyl is polarised without
being a ligand, the position ¶53 held and ¶121/¶123 withdrew; (3) the mono-Zn
assumption fails and the second site matters (plan item 10). **The literature
check this needs first: what Nu-C=O angle thermolysin and CPA actually have**,
since ¶124 established they hold nucleophile and carbonyl on one zinc. If they
reach ~100 deg, the pose here is wrong; if they do not, the 95-120 criterion is.

**A single frame cannot gate a fluctuating contact.** `site.py check` on
`QM_MM_lastframe.pdb` REJECTED the structure on `Zn - carbonyl O2x 3.07, want
2.4-3`, while the trajectory has that contact at 2.43 mean inside 2.5 A in 66%
of frames: the job stopped mid-excursion on a contact with a 1.5 A range. Two
of its five failures are frame noise against the means (O2x 3.07; O01 1.86
fails the 1.9-2.2 window by 0.04 A). Two are real - the attack distance and the
angle. One is real and never restrained: **Asp92 OD1-O01, 4.68 A closest, 5.17
mean**, while `Lys226 NZ-O01` sits at 2.94 A mean, 92% occupancy. Something
H-bonds the hydroxide and it is not Asp92. **P9** is the fix: let `site.py
check` read an occupancy from a `postprocess` section.

## 2g. The Burgi-Dunitz gate was wrong; what is wrong with batch 1 is its setup (¶201, measured)

**The full batch, read frame by frame (¶211).** `michrk` finished its 50 ps; ¶204 saw
the first 6. Over all 50 frames: **Zn–Asp92 OD2 mean 1.93 Å, 100% inside 2.5 Å**;
**Lys226 NZ–Asp92 OD2 mean 4.66 Å, min 3.43, 0% inside 3.2 Å** against 2.99 Å in
the crystal — so **the wild type's salt bridge never forms in this lineage at all**,
and every `michqm`/`michrk` number carries that caveat; O01–C4x mean 3.81 Å
(3.34–4.16), so the nucleophile is still not poised over 8x more data; and
**Zn–mer O1x mean 4.24 Å (3.53–5.04)**, i.e. QM/MM keeps the alcohol oxygen well
off the metal where MM pulled it to 2.18 Å in 97.9% of `eq5`'s frames — so the fifth
donor is an **MM artefact**, and `eq6`'s new restraint corrects an MM error rather than
imposing a geometry.

**The ordering test ¶209 proposed is VOID here, not failed.** Asp92 is 2.13 Å from the
zinc in frame 1, before the proton leaves Lys226 — but ¶202 started this run from batch
1's last frame *because* Asp92 was already at 2.00 Å there, and batch 1 had Lys226 in MM
where it could not transfer anything. One of the two events had already happened at t = 0.
**`eq6` and a QM/MM from its frames are the only lineage that can test it**, being the only
one that starts with Asp92 out and the salt bridge held.

**Read this before 2f. 2f's central conclusion is withdrawn.**

Measured from 1TMN and 7CPA downloaded from RCSB, and from batch 1's own first
and last frames read directly:

| | Zn-O(nuc) | Zn-O(carbonyl) | O...O | **O-Zn-O** | O-X-O at the centre |
| --- | --- | --- | --- | --- | --- |
| thermolysin 1TMN | 2.01 | 2.41 | 2.15 | **57.2** | 119.5 (C-O 1.25/1.23) |
| carboxypeptidase A 7CPA | 2.19 | 2.98 | 2.68 | **60.1** | 117.2 (P-O 1.60/1.53) |
| **CSR-1 batch 1, last frame** | 1.86 | 3.07 | 3.05 | **71.8** | 48.1 |

So the two enzymes that run this chemistry hold the nucleophile and the
carbonyl-derived oxygen **more cis than we do**, and their 117-119 degrees is
the angle of a tetrahedral centre whose bonds have already formed. 2f's
inversion - that a Burgi-Dunitz angle needs the two oxygens trans across the
zinc - held the reactant approach distance fixed while demanding a
transition-state angle. **The attack angle is a function of the approach
distance**: at 3.0-3.2 A thermolysin's own arrangement gives 26-38 degrees, and
95 degrees arrives at Nu-C = 1.64 A in thermolysin, 2.06 in CPA and **2.47-2.69
in ours**. Our geometry reaches the window earlier along the approach than
either reference. The 95-120 criterion, applied at `reactant`, rejected the
zinc-bound-nucleophile mechanism by construction from ¶33 onwards; it is now
demoted to a stage `site.py check` never runs, and replaced at `reactant` by
O01-Zn-O2x 45-95 degrees and O01...O2x 2.0-3.3 A, both measured from those two
structures. Batch 1 passes both.

**What is actually wrong with batch 1 is its setup, in two places.**

1. **Asp92 was free and bound the metal: OD2 2.77 -> 2.00 A**, inside 2.5 A in
   96% of frames. The designed sphere (¶196) is 2 His + hydroxide + carbonyl
   with OD2 second-shell at 2.80, so 2f's "the sphere is the designed one" is
   wrong. `qmmm` applies no MM restraints, so this is the unconditioned test
   **¶59 said ¶58 lacked**, and it says Asp92 on the metal is a real feature of
   the model rather than a bad starting structure. The crystal says otherwise
   (¶108, ¶184), so the discrepancy is method-against-crystal: plan item 11.
   It also kills the hysteresis claim in the inward direction for an anionic
   donor, which is all 2f had left of it.
2. **Lys226 is in the MM region** (`michqm` QM = Zn, OH, mer, His88, His164,
   Asp92, Asn225; charge 0; ¶190) **while its NZ moved to 2.82 A of the
   nucleophile**, 92% occupancy. An MM lysine cannot transfer a proton, so the
   hydroxide's survival is a construction artefact, not a result, and ¶41's
   untested canonical reactant (Zn-OH- with Lys226 NH3+) is still untested.

**The mechanism this leaves, and it has never been computed.** Asp92 as general
base has now failed three times - ¶49, ¶51, and batch 1 - always because it is
a zinc ligand, and the third time from a correct start, so the CphA route is
ruled out for the third time. But neutral Lys226, the state ¶35/¶48 establish
at DFT, is an amine 2.82 A from the nucleophile and the only group besides a
transient water in hydrogen-bond reach of it; the resting-state transfer is
downhill by just 5.2 kcal/mol in a clean sphere, which is a shuttle rather than
a sink. **Zn-OH2 attacking with neutral Lys226 taking the proton** fits
everything measured, and is what the RQK lysine would be for. Lys226 has been
outside the QM region since ¶190, which is why it has never been tested.

**What is being run about it (¶202).** Arg90 and Lys226 go back into the QM
region as a new section `michrk` - `qmreg_michrk` = the michaelis region plus
`A:{90: ARG, 226: LYS}`, charge **2**, starting from batch 1's last frame,
every other key identical to `michqm`. This does not revert ¶190: the four RQK
cations are now split by the kind of role each has, because deletion measures
an electrostatic contribution and cannot represent a proton transfer in any
region. Arg229 and Gln93 stay in MM and stay deletable, so the R and Q numbers
¶190 was protecting are untouched; K's comes out of this trajectory chemically
instead, and its electrostatic row, if wanted, comes from mutagenesis. The
region grows by 34 atoms (ARG 18 of 24, LYS 16 of 22, both cut at CA-CB).

**And answered, 6 ps in (¶204).** Lys226 hands HZ3 to the hydroxide within 2 ps
of becoming quantum, and from 5 ps on the proton stays on the oxygen. So the
reactant of this enzyme is **Zn-OH2 with a neutral Lys226** in a complex that
was built right, not only in the degraded sphere ¶29, ¶35 and ¶48 saw it in -
which is the one thing ¶41 left open about the transfer, and it is now closed.
Two observations beyond the fact, **both retracted 2026-11-05 by ¶211 on the full
50 ps**: it was called a **shuttle** (at 4 ps the proton is back on the nitrogen at
1.12 Å), but over all 50 frames the proton is on the oxygen in **47 of 50** and on
the nitrogen only in frames 1, 2 and 4 — the flicker is the first four picoseconds
of equilibration and after that it is **one-way**; and **Zn-O01 was said to report the
protonation state independently**, 1.87 Å with H on N against 2.21–2.26 Å with H
on O, but over 50 frames H-on-N gives mean 1.98 Å (1.87–2.21) and H-on-O gives mean
2.04 Å (1.86–2.38): the distributions overlap and the means differ by 0.06 Å.
Both claims held on three early frames only.
is water and it is **not poised**: O01-C4x 3.72-4.16 A, Burgi-Dunitz
`O01-C4x-O2x` 16-33 degrees, so ¶201's refutation of the attack gate survives
the region change. What is still open is the magnitude in this geometry, not
the sign: the dynamics are GFN2 only, and Zn-Asp92 OD2 reaches 1.78 A here,
which is the over-coordination ¶48 showed inflates this very energy.

Also measured, and new: **Ser186 OG** donates to the nucleophile at 1.60 A in
the first frame and leaves (4.06 by the last); **Asn225 HD21** donates at 1.77 A
in the last frame after giving up its coordination site. Asp92 OD1 is 5.67 then
5.32 A. Something hydrogen-bonds the hydroxide throughout and it is never
Asp92.

## 3. Contradictions caught late — the failure mode this file exists to stop

| The contradiction | Days unnoticed | How it was caught |
| --- | --- | --- |
| ¶145 quoted 6NC5's Asp distance as "the crystal's" when **¶108 had already ruled 6NC5 out as a WT reference** | 8 | measurement, ¶179 |
| ¶120 prescribed the coordination fix; it never worked | 5 | occupancy over a trajectory, ¶177 |
| ¶48 settled the resting state as Zn-OH₂; the whole `CSR_nac` chain ran in the other state | 8 | ¶112 |
| `coordination_from_rows` said restraints are per atom; `find_coordinators` called it per residue | ~6 weeks | ¶175 |
| A design decision (Gln93 out of the QM region) inferred from config files instead of read from the log | — | user, twice: ¶165, ¶171 |
| ¶89's "dissociation implies a bad pose" was examined and **discarded** as an artefact of my own restraint set; **¶192 re-derived it** from the same observation | ~3 weeks | user, ¶194 |
| `wt100c` **replaced** `wt100b`'s attack-coordinate restraint instead of adding to it; the `site.yaml` comment says "**One** restraint beyond the sweep" and never names what it overwrote | 1 | user, ¶194 |

Every one of these was a *reading* failure, not a computing failure.

---

## 4. The plan (audit `audit-2026-11-02.md`, adopted in ¶178)

### 4z. THE MECHANISM CHAIN, as of 2026-12-02 — read this before touching leg 1

The one place the live chain is stated. Rewritten after ¶335-¶337 **abandoned
the NEB**, corrected at ¶341, ¶344, ¶345, ¶346 and ¶347; if it disagrees
with an
entry below, this is newer.

**¶332 IS SETTLED (¶344): THE BARRIER IS SCORED ALONG THE SCAN, AND THE `ts`
STAGE IS OFF LEG 1.** The 18.41 kcal/mol was located radially and it is
**far-field**: 88% of the squared displacement sits in the **8-12 Å** shell on a
hydrophobic cluster (Trp21 0.517 Å at 8.78 Å, Leu42 0.136, Phe18 0.105) while
**every reacting atom held under 0.031 Å** - the nucleophile 0.014, the zinc
0.010, Ser186 0.017, Asp92 0.027. The scan's own motion is the radial opposite:
**85% inside 6 Å**, decaying outward. So the far field does not move with the
reaction (0.246 Å max across the whole 1.60 Å coordinate change), its strain is
the same at both ends of the scan, and it **cancels in the difference by
construction**. No frozen environment, no splice, no reactant minimum, no
reverse scan. Leg 1 is `scan` → `sp` on `scan_01`/`scan_11`/`scan_15` at one
inherited level, barrier **14.53 kcal/mol at GFN2** pending DFT single points.
A free optimisation releases that strain at one point only, which is the whole
defect - so the `ts` stage is the wrong instrument here, not merely unconverged,
and `qm-levels.md` step 3 is skipped for leg 1 (stated as a departure). Measured
with `shell_shift.py`; read ¶344 before touching either leg.

**¶345: THE FOUR SECTIONS EXIST, AND ¶346 SUBMITTED THEM.** `sp_bar00` / `sp_bar01` /
`sp_bar11` / `sp_bar15` on `scan_00` / `scan_01` / `scan_11` / `scan_15`, written
to `site.yaml` and to `CSR_mich/config.yaml`, tied by
`require.same_as: {section: bar00, except: [pdb_file]}`, `*qmreg_michrks`, no
`actradius`. **64 cores / 128G / 8 h, measured not chosen**: `sacct` on this
project's own `spco0/4/8` (30207244/45/46) read **67.8-68.1 GiB in ~26 min** at
64/128G. **The clause that used to stand here - that the 16-core jobs at 3h02
were memory-starved, read off a superlinear speed-up - is WITHDRAWN at ¶346**:
those jobs are the Arg229 charge-deletion pair (¶152), not the same calculation,
so the ratio measures nothing about cores or memory. The choice stands on older
and better evidence: **¶60 measured DFT at 96.2% CPU efficiency on 16 CPUs and
56 GB of 96**, and ¶62 chose 64 cores on that basis for `spco0/4/8` themselves.
`region_check.py
--strict` returns [OK] on all four. **The one FAIL in that output is `step2`
(`product_pdb <- scan_ringopen`), the ABANDONED NEB's, and it predates these
sections** - `--strict` therefore exits FAIL on this run directory for a stage
nobody intends to run, which must not be read as a verdict on a new section.

**¶346: SUBMITTED AND RUNNING** - `33876755` bar00, `33876756` bar01,
`33876757` bar11, `33876758` bar15, all four RUNNING at 64 cores / 128G from
10:36 on 2026-11-27, no queue wait, via `sections.py --submit` after a
`--dry-run` that passed all four. From `bar11`'s log: the geometry line names its
own section (`from sp_bar11.inputs.pdb_file`), `PySCF single point: 64 threads,
max_memory 104857 MB` (102.4 GiB, 80% of 128G), the formula carries **one zinc**,
`Charge: 2 Mult: 1`, and `Embedding: elstat` with QM charges zeroed, so ¶317's
decomposition holds. **DO NOT `git pull` in `$CSROUT/mcube` until these finish** -
Bunya is at 915c8ed and `src/mcube/*.py` is imported live by four running jobs.
**¶347: ALL FOUR COMPLETED AND LEG 1 HAS A DFT BARRIER OF 22.71 kcal/mol**
[**SUPERSEDED ¶369: 24.535 at def2-SVP, 30.133 at def2-TZVPD.** 22.71 was read
at `scan_11`, GFN2's maximum, before the grid either side of it was scored.]
(95.0 kJ/mol) at wb97x-v/def2-SVP/MM on 129 QM atoms, against GFN2's 14.53, so
DFT is 1.563× steeper. ¶317's identity is exact in all four (QM+MM-total =
0.000e+00 Eh). **The reference choice is immaterial - 0.033 kcal/mol** between
`scan_00` and `scan_01`, and the GFN2 ordering flipped, so the reactant region is
FLAT at DFT. **¶344 IS VINDICATED AND BEYOND ITS SCOPE**: the barrier's MM term
is -3.887 (17.1% of the barrier, against `saddle1`'s 18.41 which exceeded its
own), and `shell_shift.py` on scan_01 → scan_15 - the pair ¶344 never measured -
gives **96.2% of the displacement inside 8 Å, 3.1% in 8-12 Å, exactly 0.000 Å
beyond 16 Å**, the same radial shape as to the top. **BUT `scan_15`'s MM term is
-13.586, 88.8% of that point's total, and it is FIRST-SHELL** (nucleophile
2.003 Å, a water 1.652 Å at 2.79 Å from Zn1, Ser186 1.078, Asp92 0.962), which
is Sun & Ryde's other branch: **chemistry described by MM, i.e. the QM region may
be too small**. The barrier does not depend on that - `scan_11`'s MM term is 3.9,
not 13.6. The intermediate moves from 0.854 (GFN2) to **15.306** kcal/mol, its
well below the top shrinking 13.676 → 7.400, which is where leg 2 now starts.
**22.71 IS NOT THE PUBLISHABLE NUMBER:** `qm-levels.md` step 4 asks for a larger
basis (its example, def2-tzvpd) and `*sp_only` carries only `sp_cores: 64`, so
functional and basis fell to the library default. [**¶369 CLOSES THIS**: step 4
has run and the number is **30.133 kcal/mol** at wb97x-v/def2-tzvpd. And 22.71
was not even the def2-SVP barrier - it was measured at GFN2's maximum, not
DFT's; the def2-SVP barrier is **24.535** at `scan_12`. See the ¶369 paragraph
at the end of this section.] **Resources, corrected a third
time and now measured on these jobs: 58.8-67.0% efficiency (mean 63.6%) at 64
cores**, so ~48 is the right ask - not the 64 used, and not the 24-32 that
`running-on-bunya.md` recommends for a 119-atom job at a different functional.
Peak RSS **74.9 GiB**, so 128G was right and the table's 96G would have been
tight. 1:05-1:16 each, 305 core-h allocated and 194 used. **¶346's prop for 64
cores was ¶60, retracted at ¶70; see `retractions.md`.** The barrier is
`bar11 - bar01`.

**¶348, CORRECTED BY ¶349: THE QM-REGION QUESTION IS ANSWERED AND THE REGION
IS FINE.** (¶348 called it a rule violation; that is withdrawn.) Of the
14 atoms within 3.0 Å of Zn1 in `scan_01`, twelve are QM and **four are not:
`HOH D:3095` (O at 2.705, H2 2.886) and `HOH D:3171` (O at 2.791, H1 2.427)**.
`*qmreg_michrks` (`site.yaml`:471) has **no chain D entry at all**, so no water
is QM anywhere on leg 1. **The gate misses this because its radius is 2.50 Å**,
where the donors are exactly four (His88 NE2 2.058, His164 NE2 2.007, O01 1.779,
O2x 2.226, all QM) and `range [4, 5]` passes - while the user's rule is stated at
**3.0 Å** ("cannot be modelled by MM and require QM"). The violation lives in the
2.50-3.00 Å band and nothing in the pipeline checks that sphere. These waters are
the **leading candidate** for `scan_15`'s -13.586 MM term (D:3171 moves 1.652 Å
to scan_15, D:3095 0.851 Å, both more than Ser186's 1.078) but **NOT a
demonstrated cause** - no per-residue MM decomposition was done, and ¶333's
retraction is the precedent against treating displacement as attribution. **The
barrier is unaffected** (scan_11's MM term is 3.9).

**¶349 SETTLED IT AND THE REGION NEEDS NO CHANGE.** Neither water is ever a
ligand: **6NC5's crystal zinc water is 2.14 Å and 5AXO's 1.82 Å**, 7UHI's M1 has
no water at all (¶280), and this project already ruled Asp92 *"at 2.80 Å falls
outside 2.5 and is left as the second-shell contact the crystal says it is"*.
Measured over all 16 frames: **`D:3095` stays in 2.507-2.741 Å** (at closest
still +0.37 Å longer than 6NC5) and **`D:3171` LEAVES, 2.78 → 3.75 Å**, so the
count inside 2.6 Å is **zero in 13 of 16 frames** and only one water is inside
3 Å at the top or the intermediate. **The 2.50 Å gate radius is therefore
correct and ¶348's "the gate misses this" is wrong.** What IS real: `D:3171`
makes a **discrete 0.574 Å hop at scan_09 → scan_10**, 4.9× its next largest
step, out of the second shell - Ryde's local-minima problem at CLOSE range,
which ¶344's far-field argument does not cover. **It leaves no signature in the
energy** (rising-branch second differences +0.338 to +0.519; -1.332 at the hop
against -2.010 at 11→12, so unresolvable) and every monitored coordinate runs
smooth through it. State it as a limitation, do not claim the scan is free of
environment rearrangement. Open: step 4's larger basis (runnable on these
geometries now), what actually carries `scan_15`'s -13.586, and leg 2.

**¶350: STEP 4 IS RUNNING ON THE PAIR.** `sp_tz01` (33973770) and `sp_tz11`
(33973771) on `scan_01` and `scan_11`, **wb97x-v/def2-tzvpd**, 64 cpus / 512G /
48 h, both RUNNING from 2026-11-30 on bun066 and bun067. **The functional is
HELD and stated**: `qm-levels.md`'s step-4 example would also switch to `wb97x` +
`sp_dispersion: d3bj`, and ¶323 forbids moving two variables, so only the basis
changes; no dispersion key, since wb97x-v carries VV10. **The request was
COUNTED**: PySCF on the real 129-atom region (H67 C38 N12 O10 Zn1 S1) gives
def2-svp **1224 + 7 link H = 1259, which matches `bar11`'s own log exactly**,
def2-tzvp ~2389 and def2-tzvpd ~3013 - and the jobs reported **3013**, a 0.2%
miss. At 2.39× the functions an N^2-N^3 DF hybrid is 5.7-13.7× the work, so
~7-17 h against 48 h requested, and 0.43-1.0 TB of integrals against the 409.6
GiB PySCF was handed (confirmed in the log). **¶347's "~48 cores" is WITHDRAWN
AS UNRESOLVED**: `running-on-bunya.md` line 111 says these EPYC nodes run 2
hardware threads per core, so `--cpus-per-task=64` is **32 PHYSICAL cores** -
exactly what mcube's "sp uses about 32" warning means - while the table's 24-32
is in thread units, so table and tool differ by 2× and **neither states its
units**. The pair now running, same 64 threads on 2.39× the work, is what
resolves it. No energy exists yet; 22.71 is still the def2-SVP value.
[**SUPERSEDED ¶367/¶369**: the def2-SVP barrier is **24.535** and the
def2-TZVPD barrier is **30.133**, both at `scan_12`. 22.71 was taken at
`scan_11`, which is GFN2's maximum and not DFT's.]

**¶351: THE ATTACK GEOMETRY IS MEASURED ALONG THE PATH AND THE FIRST STEP IS
SOUND.** `scan`'s `monitor` takes atom PAIRS, so it records distances only, and
**both angle criteria in `site.yaml`'s attack hypothesis were invisible along
every scan** - including the one ¶347 scored. `docs/csr/attack_geom.py` (new,
verified 7/7 against ¶272's recorded `aspxtb8` numbers) reads them off all 16
frames: **Nu-C=O 40.4° → 91.0° at the maximum → 107.3° at the intermediate**
(window 95-120, Bürgi-Dunitz ~105); **the carbon pyramidalises 360.0 → 323.6°**,
past ideal sp3's 328.4, so this is a genuine tetrahedral intermediate; **C4x-N1x
1.368 → 1.485 Å**; and **the zinc SWAPS LIGANDS**, Zn-O01 1.782 → 2.361 while
Zn-O2x 2.242 → 1.862 (¶311 measured 1.860 independently). **So the carbonyl never
has to go trans and ¶200's trans requirement is dead by measurement as well as by
¶201 §2.** `question-can-burgi-dunitz-coexist-with-carbonyl-on-one-zinc` is
ANSWERED yes, on its own stated exit condition, from a scan that finished
2026-11-21 - **the argument had been re-derived five times from reactant geometry
while the path sat on disk.** ¶281's reorganisation warning is **half confirmed**:
the hydroxide travels 2.8 Å and 67° before the bond forms, so that cost is inside
the barrier and **the barrier is an UPPER BOUND with a known sign**, consistent
with ¶334 placing it at the top of Ryde's spread. [22.71 when written;
**24.535 / 30.133** since ¶369, so the argument holds more strongly.] The pose is still 6.11 Å from 7UHI's
mode, so a better-anchored reactant should give a lower barrier, not a different
mechanism. Untouched: the composite route (¶283) gets 2.63 Å at 83.6° for free and
has never been run, and leg 2 still has no proton source.

**¶352: THE PROTON DONORS ARE SEARCHED AND LEG 2's 53 kcal/mol IS DIAGNOSED.**
`donors_near.py` (new, verified against ¶281's Ser186 HG 1.696 Å at 170.7°)
enumerates every O-H and N-H near N1x with its **angle**, which `monitor` cannot
do. Across `scan_ringopen`: **HOH D:2550** is nearest throughout (2.654 → 2.460 Å)
and **locked at 120°**; **HOH D:1902** is the only improving candidate (3.243 →
2.502 Å, 112 → 128°); the nucleophile's own **H03** reaches 2.460 Å but at
**79.6°**, geminal across C4x, a 1,3-shift through a four-membered ring;
meropenem's **6α-hydroxyethyl recedes** (3.449 → 4.024 Å) and is excluded
**[WITHDRAWN by ¶402 - the same frozen-proton defect ¶357 withdrew for H03 one
clause earlier; on both frames held locally this is the nearest proton donor to
N1x of anything, 3.399 Å / 103.8° at def2-SVP QM/MM. RE-ESTABLISHED by ¶404 on
its own driven coordinate: `ringopen_e`, 96/96 converged, minimum `H5x···N1x`
**2.631 Å** over 96 points, 3.462 → 3.726 Å and receding on the only row where
N1x is unprotonated, and no acceptor anywhere for the pulled proton. Excluded for
the right reason now]**; **Ser186
HG has the best angle anywhere, 150.8°, at 4.016 Å**; and **Lys226 is never inside
6 Å**, reproducing ¶107 by a second route. **Three things go wrong at once**: the
metal **abandons** the nitrogen (Zn···N1x **3.899 → 5.064 Å**, where ¶283's composite
predicted it would close - on the crystal-derived pose, not this one), both
substrate oxygens leave the zinc between scan_07 and scan_08 (Zn-O2x 1.930 →
2.162), and the water that **does** arrive at the metal (D:3095, Zn-O **2.403 Å**)
is **5.052 Å from N1x**, on the wrong side. **Das & Nair 2017** (PCCP
10.1039/C6CP08769H) name the meropenem donor as **W2, a bulk water diffusing in
after ring opening and coordinating Zn1**. **[CORRECTED by ¶353: this paragraph
originally gave meropenem's barriers as 20 / 25 / 9 / 10. The 25 and the 9 are
CEPHALEXIN's. The only barrier the paper states for meropenem is ES→EI1 = 20
kcal/mol, identical for both drugs; its later steps exist only inside Figure 3's
image. "The cost is getting the water on the metal" is cephalexin's result, and
the paper makes no rate-determining statement about meropenem at all. The donor
identity and the blocked Lys211 route stand.]** So **53.03 is not a barrier**: the
scan builds an
un-neutralised amide anion along a coordinate that cannot produce a diffusing
water. ¶107's "nothing is positioned to protonate N1x and that is expected" is
confirmed and extended to the intermediate. No route computed, none proposed.

**¶353: THE PROTON STEP'S METHOD, AND A CITATION OF MINE CORRECTED.** The
barriers ¶352 attributed to meropenem are cephalexin's - see `retractions.md` and
the inline correction above. What the literature does for this step falls into two
families and only one transfers. **Das & Nair** run CPMD metadynamics (PBE, 25 Ry,
0.125 fs, 700 a.u. fictitious mass, ~10 ps QM/MM NVT first, W2 itself promoted to
QM); their CVs are in SI §8, and **the arXiv posting has no ancillary files**, so
§8 and §17 need institutional access. **Ackerman & Gatti 2013** (PLoS One
8:e55136, PMC3556986) is the one that transfers: **CphA - mono-zinc - with
biapenem, a carbapenem**, by *"a series of 2-dimensional QM/MM scans"* whose
coordinates are, verbatim, *"The C_BIA-O_BIA/WAT1, HN_BIA-N_BIA distances"* - one
axis the nucleophilic addition, **the other the proton arriving at the leaving
nitrogen**. 92 QM atoms, B3LYP/lacvp*, OPLS-AA, 12 kcal/mol, donor Wat2, fourteen
ionisation states tested, and their own stated limit: *"there was no extensive
sampling of the degrees of freedom perpendicular to the reaction coordinates."*
[**RETRACTED by ¶356**: this said "a published mechanism paper whose barrier is a
relaxed-scan maximum with no frequencies ... the precedent ¶344's departure
needs". **They refined their TSs by quadratic synchronous transit, confirmed a
single negative frequency, and verified each by IRC forward and reverse.** They
did the vibrational analysis; our leg 1 has none, so ¶344's skip of step 3 keeps
its own grounds and loses this citation. Their 12 kcal/mol is also the
**ring-opening** step, not the attack: by step it is ΔG‡ 13.66 for RS->INT N4,
~12 PE for ring opening, and **ΔG‡ 28.73 for the N4 protonation, which they call
their largest barrier**. See `retractions.md`.] **Kandhan 2026 is a negative control**: donor at Zn2, no reaction
coordinate at all, no TS, no frequencies, no barriers.

**¶356: LEG 1'S STEP-4 BARRIER IS 28.01 kcal/mol, AND THE DONOR IS SETTLED ON A
MEASUREMENT.** [**28.01 IS SUPERSEDED BY ¶369: it is 30.133**, because `tz11`
sits at GFN2's maximum and `tz12` at DFT's. The donor half of this heading
stands.] `sp_tz01`/`sp_tz11` both COMPLETED: at wb97x-v/def2-tzvpd/MM the
barrier is **28.01 kcal/mol** (QM +31.90, MM **-3.89**), so def2-SVP's 22.71 rises
5.30 and **the QM term carries all of it**. The MM term reproduces ¶347's -3.887
to three decimals, which it must - it depends on the two geometries and not the
basis - so that is ¶317's identity passing for the right reason across 2.39x the
QM work. **¶349's units question does NOT resolve:** efficiency was 29.1%/30.8%
on 64 AllocCPUS against the def2-SVP pair's 63.6%, i.e. it HALVED on more work,
which no thread-width story explains; `MaxRSS` 335 GiB of 512G says memory was
the binding constraint and was sized right. 64 was wider than useful (~19
effective), the units stay open. **The donor question is closed the other way
from ¶355's recommendation.** Ackerman & Gatti's Wat2 is *"hydrogen bonded to
Asp120 and loosely coordinated to Zn2+"* and is the only water in their 92-atom
QM region; measured in `qmmm_attackmin/QM_MM_optimized.pdb`, **D:2550 has H2 to
Asp92 OD2 at 1.892 A and 157.2 deg AND H1 to N1x at 2.652 A** - one hydrogen to
the carboxylate, one to the nitrogen, the only water that is both - while
**D:1902 has no Asp92 oxygen within 4 A and no Zn1 within 6**, D:3171 has the
tighter relay (1.735 A, 170.3 deg) but is over 5 A from N1x, and D:3095 holds the
vacated Zn1 at 2.510 A but is 5.052 A from N1x. So the region stays at **132
atoms, one water**, and D:1902 is watched rather than promoted. **The relay is
the mechanism and our Asp92 cannot do its half:** Simulation 3 moves a proton
"from Wat2 to N4, and from Asp120 to Wat2", while our Asp92 carries no HD2 and is
ionised, so this grid drives the **terminal** route and leaves a hydroxide 2.8 A
from a carboxylate anion. Pre-registered diagnostic: if `A:92:OD2 ··· D:2550:H2`
shortens as H1 crosses, the barrier is about the proton; if not, it is partly the
anion-anion cost and the next question is **Asp92's protonation state**, not
another water. Fifteen monitors now. **And both candidate waters are
solvation-box waters** - the build kept one crystal water (D:1 = HOH485), O01 is
ex-HOH493, and the system carries **14,556** waters - so the result may say "a
bulk water can or cannot deliver this proton" and never "water 2550 does".
**`sections.py` now names every check** and prints each key as STATED or
INHERITED, which exposed two gaps (`same_as` compares stated keys only, 9 of 18;
an inherited selector is never checked) and one run fact (`submit.cores` 8 against
`inputs.cores` 4, inherited). Nothing submitted.

**¶357: THE CLOSEST PAPER IN THE FIELD IS READ, AND IT REOPENS THE ROUTE ¶352
CLOSED.** Kalita et al., **ACS Catal 2026, 16, 21177** - and two corrections to
how this record described it: **L1 is DI-ZINC** B3, and faropenem is **a penem,
not a carbapenem**. So the match is subclass only. Their protocol is the standard
we are measured against: 104-105 QM atoms, **DFTB3/MM benchmarked against
B3LYP-D3/6-31G(d) along the reaction coordinate**, MM minimise -> unrestrained
DFTB3/MM minimise -> 15 ps heat -> **50 ps QM/MM MD equilibration with the QM
region UNRESTRAINED** -> **3 x 500 ps production**, umbrella sampling to explore,
then the **adaptive string method**, 96 nodes, **11 CVs**, 61 ps a node, MBAR, a
DFT correction, and validation against **k_cat 43.7 s^-1 = 15.2 kcal/mol by
TST**. Their QM region is SMALLER than our 132; what they spend instead is
sampling. **Three hypotheses for the leaving nitrogen: the aspartate relay 26.2
+/- 0.7 (TOO HIGH, rejected), the nucleophile-derived acid transferring
intramolecularly 14.7 +/- 0.4 (VIABLE, under the ceiling), a bulk water donating
directly (their answer).** Attack is 10.4 +/- 0.3 with hydroxide against 19.2
+/- 0.4 with water, and that 8.8 difference reproduces at **8.3** under
B3LYP-D3BJ - the cheap Hamiltonian validated on a difference, which is our own
unrun P1. **TWO RETRACTIONS FOLLOW.** ¶352's exclusion of H03 ("geminal, a
1,3-shift through a four-membered ring") is **void**: the 79.5 deg was read along
a coordinate that forbids the proton to move, and the four-membered ring is what
coordinate 1 breaks. ¶356's relay framing is **void**: it took CphA, a **B2**,
as the mechanism our ionised Asp92 had to reproduce, where in B3 the relay is the
rejected hypothesis and the terminal transfer is the published one. **So
`ringopen_i` is written** - hypothesis ii, `atoms2: [C:2:H03, C:1:N1x]`, region
unchanged, no water, no anchor, no precursor, `region_check` **[OK]** not
[differs] - and it is **the only section on this arm whose energies are
comparable with `ringopen`'s 53.03**, because its surface is `ringopen`'s
exactly. [**¶359 CORRECTS ¶357 here**: ¶357 also claimed comparability with
22.71 / 28.01. It is wrong. `qm_engine` defaults to `xtb` (`qmmm.py:700`) and no
section on this arm sets it, so every scan and minimisation here is **GFN2-xTB**;
53.03 is GFN2 on the same surface and comparable, while **22.71 and 28.01 are DFT
single points on GFN2 geometries**. `ringopen_i` therefore needs its own `sp`
pair before it can be set beside them, and ¶347's 1.563x GFN2->DFT factor was
measured on leg 1 only.] Both it and `attackmin_w` pass both gates at 763bce8.
[**BOTH HAVE SINCE RUN AND THE `sp` PAIR IS SUBMITTED (¶369, ¶370)**:
`ringopen_i` COMPLETED 05:12:56 with all 72 points converged, and `rbar11` /
`rbar41` (jobs 34111732/33) are the `sp` pair this bracket asked for. ¶347's
1.563x factor is itself withdrawn as a framing - the two methods put the maximum
at different points, so a ratio of their maxima is not a ratio of anything.]
**The dependency chain is now explicit: free energies need sampling, sampling
needs a cheap Hamiltonian, and that needs P1 - designed at ¶188 and never run.
P1 is the gate**, **and ¶379 reports that P1 has now been answered as a
by-product and the answer is NO.** Ten DFT single points on GFN2 geometries
exist - leg 1's four and leg 2's six - and between them they measure what P1 was
designed to measure: GFN2's error against def2-SVP on this system is
**position-dependent and spans ~0.3 to ~14.5 kcal/mol** (8.18-14.45 along leg 1,
¶369; 0.27 at leg 2's i2=0 rising to 8.7 at i2=5, ¶378). A GFN2 free-energy
surface cannot carry a barrier to better than that spread, and the whole
enzymatic rate range 0.1-1000 s⁻¹ is only **5.46 kcal/mol** wide. **So the cheap
Hamiltonian is ruled out by our own data, and sampling at GFN2 is not the route
to a quotable ΔG‡.** What remains is a reference-potential correction (sample
cheap, correct with DFT) or DFT-level sampling, and neither is designed, and ¶234's "long QM/MM is only practical at xTB" is Kalita's
own conclusion with DFTB3. **And the one place we cannot follow them is the
thesis:** in L1 the donor water coordinates a zinc and **Zn2 moves toward the
amide nitrogen** (their CV7, CV9) - CSR-1 has no Zn2, its subsite holds Lys226,
and ¶352 measured our single zinc abandoning the nitrogen 3.899 -> 5.064 A. The
seat the L1 donor sits in is taken and the metal that would hold it is leaving.

**The site fact that picks our route.** Our metal is at the **two-histidine
Zn1-type site** (Arg90 as the R); B2's occupied site is the **other** one
(*"In B2 enzymes Site 1 is incomplete ... and only Site 2 is occupied"*), and B2's
nucleophile is not metal-bound - so B2 lends us its method and its mono-zinc anion
problem, not its coordination chemistry. **Das & Nair's meropenem donor binds Zn1,
the site we have**, and binds it as the nucleophile-derived oxygen leaves:
*"followed by coordination to Zn1 and the associated decoordination of O1 and OW1
from Zn1"*. **¶351 measured that same decoordination here, unforced** - Zn-O01
1.782 → 2.361 Å along the attack, both substrate oxygens off the metal by
`scan_ringopen` scan_07/08, nothing restrained. Our own geometry opens the
coordination position the literature's donor occupies, as a consequence of the
attack rather than by construction.

**And mcube already has the instrument.** `scan.py`'s docstring: 2D makes a grid
*"e.g. nucleophile-carbon distance x proton-acceptor distance, so that a proton
transfer coupled to bond formation is mapped instead of assumed"* - Ackerman &
Gatti's protocol, written here before the question was asked, and already run in
this project as `michaelis2d` (site.yaml:1146). A section would need
`atoms: [C:1:C4x, C:1:N1x]` (ringopen's own), `atoms2: [D:<w>:H1, C:1:N1x]`, a
**new QM-region anchor** carrying the water (129 → 132 atoms),
`rigid_water: false` (already set, now load-bearing), and
**`charge: 2`, unchanged**: the added water is neutral. ¶355 corrects the reason
given for it here - this was called "a real check, not bookkeeping", and it is the
other way round. **Both the donor oxygen and the acceptor N1x are inside the QM
region, so the proton never crosses the boundary and the total is identically +2
at every grid point**; that is conservation, not a cancellation that could have
failed. The thing actually worth checking is that the donor is in the QM region
at all. Nothing outside mcube defaults.

**The difficulty, and why the grid is what tests it.** ¶352 found **two waters each
doing half the job**: D:3095 reaches the metal (2.403 Å) but is 5.052 Å from N1x;
D:1902 approaches the nitrogen (3.243 → 2.502 Å) but never the metal; D:2550 is
nearest throughout (2.654 → 2.460 Å) but locked near 120°. **Every one of those
positions was measured along a coordinate that forbids the proton to move**, so
they are the solvent's response to a held, un-neutralised anion - the artefact
¶352 diagnosed, not a finding about donors. This is ¶351's lesson exactly: the
attack angle read 40.4° in the reactant, was called impossible five times on that
basis, and corrected itself to 107.3° once driven. First candidate by measurement
is **D:2550** (2.654 Å H··N1x at the intermediate, so start2 ≈ 2.60 → end2 ≈ 1.05
is short and well-conditioned); D:1902 second, as the one whose contact improves.
Cost would be points × points2 = 12 × 6 = **72** optimisations against ringopen's
12, still xTB. **Nothing submitted, nothing proposed, no compute consumed.**

**¶354 CORRECTS ¶353 ON OUR OWN CODE, IN THE SILENT DIRECTION.** ¶353 said the
donor water goes in with `extra_qm_residues: {D: [2550]}` alongside
`qm_residues`. **It does not.** `resolve_qm_region` (`src/mcube/qmmm.py:90`)
returns on `qm_residues` **before it ever reads `extra_qm_residues`**, so a
section setting both leaves the water in MM - and a QM/MM scan with the donor in
MM cannot move a proton at all, yet converges and writes a full profile that
looks entirely normal. When `extra_qm_residues` *is* read (`qmmm.py:95`) it adds
to the **preprocess** region, which is not `*qmreg_michrks` either. Neither route
can do it; only a new region can, so `*qmreg_michrks_w` was added -
`*qmreg_michrks` plus `D: {2550: HOH}`. Two things make this safe rather than
merely fixed: `build_qm_region` (`preprocess.py:1411`) matches on **chain and
resid only**, so the residue name is documentation and cannot be wrong, and a
water is not an amino acid so it enters whole and boundary-excluded - no link
atom. The guard against the water being absent from the structure is
`atoms2: [D:2550:H1, ...]`, which `resolve_stage_atoms` must resolve before
anything expensive starts, plus `check_in_active` (`scan.py:226`) which also
requires it to be inside the active region. Both fail loudly in the first minute.

**¶355: THE REVIEW CAUGHT A SECOND SILENT FAILURE, AND MY RESOURCE NUMBERS WERE
WRONG THREE TIMES.** A subagent reviewed both sections before submission (the
user asked for it) and found five things worth the pass. **(1)** `attackmin_w`
drives no coordinate and so had **no atom selector at all**, while
`build_qm_region` (`preprocess.py:1407-1425`) **silently drops** a `qm_residues`
entry whose residue is missing - so a wrong `D:2550` would have minimised on the
old 129-atom region, converged, and written a normal-looking structure on the
wrong surface. Fixed with an inert `monitor` pair, which `sections.py` checks
(`SELECTOR_KEYS`) and the `qmmm` stage never reads. **The rule: a section that
drives no coordinate has no guard.** **(2)** ¶354 justified 48 h / 64G by quoting
`michaelis2d` as having "finished in about 6.5 h at 8.5 min/point" - **that 6.5 h
was its pre-run estimate**; its measured cost is 206 min, ~4.6 min/point. The
right reference was `ringopen` itself: **COMPLETED 01:35:38, MaxRSS 1.4 GiB**,
7.97 min/point, so 72 points is ~9.6 h and 64G was 45x the measured peak. Both
sections now carry `ringopen`'s own `32G / 24:00:00`, and `attackmin_w` 2 h
against a measured 352.1 s. **(3)** `attackmin_w` was the **only link in this
chain with no `same_as`**, and inherited `actradius`/`skip_optimize` unchecked -
the D317/D320 defect, in ¶336's own "one radius end to end". Now stated and
gated; both `except` lists match their differing keys exactly. **(4)** `resume` is
**positional** (`scan.py:265,277-279`), so changing `points2` on a resubmission
silently mixes two grids - written into the section, since automatic `start2`
makes "raise points2 and resubmit" the tempting move. **(5)** `charge: 2` was
right but its reason was not: both the donor O and N1x are **inside** the QM
region, so the total is identically +2 by conservation, not by a cancellation
that could have failed. Also restored two dropped monitors and added `D:1902`, the
pre-registered fallback donor, which was unwatched. **Nothing submitted:** the
code-server walltime expired mid-probe and then the OnDemand session expired at
the start-of-flow path - ordinary expiry, and signing in is the user's.

**THE PROBLEM THAT WAS OPEN UNTIL ¶344, AND ITS NAME IN THE LITERATURE
(¶341).** `saddle1` **held O01-C4x at 2.02 Å (+-0.07) across all 101 frames** -
0.015 Å start to finish - while its MM term fell 18.41 kcal/mol **smoothly, with
no discontinuity**, the largest single step -6.75 kcal/mol at the first step and
every step after the ninth under 1 kcal/mol. The first step traded ΔQM **+1.49**
for ΔMM **-6.75**. So there was no basin hop and no roll-back: **the run relaxed
strain the SCAN's handoff geometry was carrying, and that strain is in every scan
point.** Its final structure is at the scan maximum's place on the reaction
coordinate and 20.65 kcal/mol lower, so **the two energies are not on a common
surface.**

This is Ryde's **"local-minima problem"** (JCTC 2017, 13, 5745): *"very hard to
ensure that the surrounding enzyme remain in the same local minima throughout a
reaction sequence"*, ~20 kJ/mol per far-field hydrogen bond, and a compiled
spread of 0.6-97 kJ/mol across 24 studies - our 86 kJ/mol is inside it. **The
field's four remedies, none of which we do:** free energies; keep the
surroundings fixed; **run the coordinate forward AND backward** (Lonsdale, Harvey
& Mulholland, Chem Soc Rev 2012, 41, 3025: *"When this occurs, the energies
obtained should not be used"*, and adiabatic mapping *"should be repeated in
forward and reverse directions"* - **withdrawn as redundant at ¶342**, since
hysteresis only INFERS what ¶341 measured directly, and ¶344 then located it);
average over snapshots. Freezing is cheap: Calixto, JCTC 2017, 13, 5486 puts the cost at
**0.8 kcal/mol average, 1.6 maximum** above a 6 Å free region, so **our 8 Å is
above their overconstraint threshold**. Read ¶341 before touching either leg.

**¶340's claim that the reactant reference is what is wrong is WITHDRAWN**, as is
its proposed free 8 Å reactant minimum - it would move the inconsistency, not
remove it. See `retractions.md`.

**AND THE STARTING POINTS ARE NOT EQUILIBRATED, in the sense the word implies
(¶340, the part of it that stands).** Leg 1's lineage carries **no QM/MM MD at all** - `aspxtb` and `aspxtb8`
both set `skip_equilibrate: true` and are 0 K optimisations - while `aspqm2`, the
sibling that did run 50 ps from the same `relax10` frame, **chelated Asp92 onto
Zn1 within 8 ps** (¶232). `eqqm` is still written and unsubmitted, and `relax10`
holds five restraints outside the user's 3 Å metal rule, the attack distance
among them. ¶273's phrase "a QM/MM equilibrated one" is carrying a 0 K
minimisation and should not.

**THE ROUTE IS NOW `scan` → `ts` → `sp`, AT 8 Å THROUGHOUT.** The user decided
this on 2026-11-24 ("Yes, scan then ts") after ¶335 measured the NEB oscillating
rather than converging: at iteration 163 of 300 its dE had bottomed at ~122 and
was rising, dS had never stopped growing (6.74 → 14.11), and MaxF_CI had never
come within 6× of its tolerance. ¶334 then found that **no MBL mechanism paper
uses NEB at all**, while about a third of the field reports potential-energy
barriers from relaxed scans or TS searches - including Khrenova & Nemukhin 2018
and Levina 2020 on **L1, a B3**, using this exact protocol.

    LEG 1 (nucleophilic attack)
    aspxtb8      DONE  8 Å, 479 active, but **124 QM atoms, not leg 1's 129**,
                       and `skip_equilibrate: true` - a 0 K optimisation, built
                       as the GFN2 arm of a GFN2-vs-DFT comparison (¶274), not as
                       an equilibration. It is the reactant ONLY by inheritance
    attack       DONE  33...  16 points, ALL converged, 8 Å, 476 active, 129 QM.
                       Clean single maximum: point 11 at 2.0302 Å, 14.237
                       kcal/mol from point 0 (10 and 12 at 13.468/13.499).
                       NOTE points 1-2 are BELOW point 0 (-0.293, -0.247), so
                       against the scan's own lowest point the figure is 14.53
    saddle1      FAILED twice, and the second failure is a RESULT, not a
                       resource problem. 33410233 OOM-killed at 32G (¶337).
                       33419978 at 128G ran 30 min, **MaxRSS 86.6 GiB** - so the
                       memory question is MEASURED and settled, and every `ts`
                       section should carry 128G. It died on `tsopt_maxiter: 100`
                       (`GeomOptNotConvergedError`, nothing saved; the geometry
                       survives in `ts_saddle1/geometric_OPTtraj_Full.xyz`).
                       **But it should not simply be rerun longer (¶339):**
                         iteration 0   -439.7428967638  = scan point 11, to 0.04
                         last          -439.7758110241  = 6.38 kcal/mol BELOW
                                                          scan point 0
                         ΔQM -2.24 kcal/mol, **ΔMM -18.41 kcal/mol**
                       Two negative Hessian eigenvalues at the end (one for the
                       first 96 prints), from the optimiser's MODEL Hessian.
                       **¶343: a NumFreq DID run** - `ASH_NumFreq.result`, five
                       reacting atoms, **one** negative frequency at
                       **-55.59 cm-1**, describing the STARTING geometry. Far
                       too soft for a C-O bond-forming coordinate, but ASH
                       discarded it as one of 6 unprojected TR modes, so it is
                       NOT determined either way (¶343). What never ran is a
                       freq on a CONVERGED saddle.
                       **¶341 DECOMPOSED IT: the chemistry never moved.**
                       O01-C4x 2.0304 → 2.0156 Å over 101 frames, range
                       1.94-2.07; MM fell smoothly with NO discontinuity, -6.75
                       on the first step against ΔQM +1.49, under 1 kcal/mol
                       every step after the ninth. It drained the scan's own
                       unrelaxed environment at fixed geometry. **Needs a
                       **¶344 SETTLED IT AND THIS SECTION IS RETIRED FOR LEG
                       1.** The 18.41 kcal/mol is far-field - 88% of the squared
                       displacement in the 8-12 Å shell, every reacting atom
                       under 0.031 Å - so a free TS optimisation here will
                       always prefer draining the far field (18 kcal/mol
                       available) to climbing (14 away). **The wrong
                       instrument, not an unconverged run.** Raising
                       `tsopt_maxiter` buys more of the same. Do not resubmit
                       leg 1's `ts` without a reason that answers ¶344
    LEG 2 (ring opening)
    attackmin    the 8 Å free minimum, and `ringopen`'s input again (¶336
                       reversed ¶325, whose reason was `step2`'s NEB reactant).
                       **-439.80042578 (xtb -198.58182824, MM -241.21859754),
                       481 free.** ¶340's framing of this as "the most
                       informative number on leg 1" is WITHDRAWN (¶341): it is a
                       different chemical structure relaxing 481 atoms against
                       the scan's 476, so its 21.82 kcal/mol is not a clean
                       statement about any reference. ¶344: it is a FREE
                       minimisation, so by that entry it cannot enter a barrier
                       at all
    ringopen     RUNNING 33573971, submitted 2026-11-25 on the user's word.
                       `region_check.py` returned [OK] against `qmmm_attackmin` -
                       the first independent check of ¶336's leg-2 repointing -
                       and 14 selectors passed. ~1.3 h for 12 points. A `scan`,
                       so neither ¶339's nor ¶340's finding bears on whether it
                       COMPLETES; whether its profile is comparable to anything
                       is the same open question as leg 1's.
                       **COMPLETED 01:35:38, MaxRSS 1.4 GiB, all 12 points
                       converged.** Point 0 -439.80043617 against `attackmin`'s
                       -439.80042578, 0.065 kcal/mol - the handoff is clean
    saddle2      BLOCKED, and ¶341 changes the reason. The CSV now exists and
                       **has no maximum in it**: `ringopen` climbs
                       MONOTONICALLY 0 → 53.03 kcal/mol over C4x-N1x
                       1.4855 → 2.80 Å and is still rising at the last point,
                       so the highest point is the terminal ENDPOINT, not an
                       interior maximum. `scan_SET_FROM_CSV.pdb` stays unset.
                       Chemically this is C-N cleavage to an amide ANION with no
                       proton delivered - ¶1's question 1 - and more scan range
                       does not fix it. No decision taken.
                       [**¶369: the diagnosis was right and the fix was a
                       coordinate, not more range.** `ringopen_i` adds the
                       proton axis and has an INTERIOR ridge at +9.72 kcal/mol
                       over its relaxed basin, with its own
                       ring-opening-first corner at +52.67 reproducing the
                       53.03 here. `saddle2` stays abandoned - the barrier
                       comes off the surface, not a saddle optimisation]

    ABANDONED, kept on disk and in site.yaml as the record of what was measured
    reactmin9    DONE  33317685, 61 steps.  -439.97112777  (xtb -198.60188166,
                       MM -241.36924611).  9 Å, 665 active, 129 QM
    attackmin9   DONE  33317686, 53 steps.  -439.95772247  (xtb -198.58029981,
                       MM -241.37742266).  9 Å, 655 active, 129 QM
    step1        FAILED twice. 33319693 hit ASH's maxiter=100 (¶330); 33404655
                       was given maxiter 300 and CANCELLED at iteration 163
                       (¶335). Endpoints were proven to 0.051/0.063 kcal/mol -
                       the endpoints were never the problem
    step2        never ran. `region_check.py` still FAILS it (8 against 9) and
                       that FAIL is now moot rather than fixed. Do not relax the
                       check to hide it

**`ts` HAD NEVER BEEN RUN BY ANYTHING BEFORE 2026-11-24, and it was broken.**
`ts.py` used its `result` dict eighteen lines before creating it, so every `ts`
submission died in under a second with `UnboundLocalError` (¶337, fixed in
a2fb1dd with `tests/test_result_binding.py`). **¶320 and ¶336 both reasoned
carefully about `saddle1`'s region while the code could not have run at any
region. Reading a section's config proves nothing about whether its code runs.**

**The reaction energy, and it is the first usable number from this chain:**
**+8.41 kcal/mol** for the tetrahedral intermediate above the Michaelis complex
(QM +13.54, MM -5.13). The same two structures before re-minimisation gave
**-25.10**, i.e. the product apparently downhill. Under an attack scan whose
maximum is 14.24 (¶308) and beside CphA's ~14 kcal/mol PMF, +8.41 is the shape a
tetrahedral intermediate should have. Potential energy, not free energy
(¶207 reason 1): never set it beside a PMF as the same quantity.

**Why the whole chain was rebuilt today.** `step1`'s first run (33304392) put
every interior image ~100 kcal/mol below both endpoints. ¶317 decomposed it:
all of it was MM, because the NEB frees 665 active atoms where the 8 Å
endpoints had relaxed 481. ¶318 identified that as ¶207's two-surfaces bug in a
second costume, and ¶322 confirmed it by re-minimisation - the product endpoint
fell 98.70 kcal/mol, of which 99.66 is MM while the QM term ROSE 0.96, so the
first shell was already right and only the environment moved.

**The rule that came out of it, and it holds for every stage, not just NEB:**

> The active region must contain every atom that differs between the endpoints
> (or ASH's midpoint switch is real), AND every structure must be optimised with
> the region of the calculation that consumes it (or it is not a minimum of it).

**Both halves now have a tool, and both cost nothing. Run them at every stage
handoff** - which is also when you have to be at the terminal anyway (¶324):

    frozen_check.py R.pdb P.pdb --origin B:1:ZN --actatoms <the run's list>
        the FIRST half. Also prints a radius sweep. Read the sweep, not just the
        verdict: the verdict uses the list the producing run derived on its own
        INPUT, while the consumer re-derives on its OUTPUT, and those differ
        (¶323 - 665 atoms both ways, 13 atoms apart). And judge the sweep's
        FAILs on DISPLACEMENT, not on count: at 9 Å the 13 offenders all move
        under 0.05 Å where ¶312's 8 Å failure had Trp21 at 0.49

    region_check.py site.yaml [--config config.yaml] [--strict]
        the SECOND half, added ¶328. Reads the producing section off the output
        path and compares qm_residues/actradius/actregion_origin as each run
        EFFECTIVELY resolves them, base `qmmm.inputs` included - which is the
        part that catches ¶320. `neb` and `ts` differences FAIL; `qmmm` and
        `scan` are information, because they re-minimise. **Its one current FAIL
        is `step2`'s product from `scan_ringopen` at 8 Å**, which is leg 2's
        instance of ¶317 and is not fixable until `ringopen` has run

**Fix a FAIL by re-minimising the structure with the consuming section's region,
never by widening the consumer to match** - widening re-creates ¶317 from the
other side, which is why `attackmin9` exists at 9 Å and `step1` was not moved
to 9.5 when `frozen_check` asked for it.

Three instances found by hand so far: rigid waters (¶207), `actradius` 8-against-9
on the NEB endpoints (¶317), and `saddle1`/`saddle2` inheriting `actradius: 8`
from the base `qmmm.inputs` while refining a 9 Å path (¶320) - the last of which
would have landed on the published barrier. The `sections.py` gate for it is
proposed and **unbuilt** (¶318).

**Reading rules for anything out of this chain:**

    saddlepoint_energy   WRONG by hartoeV^2 in ASH's ActiveRegion branch
                         (`interface_knarr.py:1176` vs `:1208`). Use
                         `max(mep_energies)`
    knarr_MEP_FULL.xyz   mixes units - endpoints in Eh, interior frames in eV
    check_path_shape     now reachable, since `method: neb` no longer hides it
                         behind a saddle optimisation. If it fires with a large
                         drop, ¶318/¶323's radius story is wrong
    an explicit actatoms list   REFUSED by design (D115). Set `actradius` and
                         `actregion_origin` and let each run re-derive
    step rate            14-17 s per optimiser step at 665 active atoms
                         (¶321). The channel project's ~159 s/step does NOT
                         transfer - those runs held waters rigid

Items 1–3 gate everything below them. **Status is maintained here.**

| # | Item | Status |
| --- | --- | --- |
| 0 | Asp92's placement in the starting structure | **settled (¶179/¶184), re-confirmed 2026-11-05.** Asp92 **is** affected by the metal and **is** to be restrained — the 3.0 Å radius is "what is affected by the metal", not a coordination test (¶174, ¶186, the user twice). Targets: **OD2 2.76 Å, OD1 3.90 Å** from the superposition, which land within 0.09 Å of the 2.80/3.81 the project already used. **[THOSE TARGETS ARE VOID — ¶216/¶326.]** The superposition put 6NC5's ZN302 into **apo** 6DN4, so it measured where an apo carboxylate sits relative to where a metal *would* be. 6DQH holds a Zn1 and the wild-type lysine at once at 1.10 Å resolution and measures **OD1 4.28 / OD2 5.14 / CG 5.15**, with the carboxylate on the lysine at 2.79. Restraining at 2.76/3.90 imposes a contact the only relevant crystal does not have, which is what ¶276 means by restraint laundering. **And it changes whether Asp92 is restrained at all:** at 5.14 Å the carboxylate is outside the user's 3 Å radius, which is how the ¶277 graft is read at the top of this file ("leaves the carboxylate OUTSIDE the 3 Å restraint radius"). That interacts with a standing hard rule, so it is flagged here and is the user's call, not changed in any section. **One thing to ADD:** the Asp92–Lys226 salt bridge, 2.99 Å in 6DN4 and 2.83 Å in 6DQ2, which no run has ever restrained |
| 1+2 | Experiment-anchored Michaelis complex, both endpoints on one topology | **¶274: the MM-equilibrated Michaelis complex is `eq6` last frame** (`md_eq6_results/NVTtrajectory_lastframe.pdb`) - the only run that goes crystal to preprocess to one 10 ns MM, redetected its own coordination set, passed the ¶231 gate, and has no actuator in its history. Everything from `asppull` onward (including `relax10`, `aspqm2`, `aspdft`, `aspxtb`, `aspxtb8`) is disqualified as a Michaelis complex because Asp92 was MOVED there by restraint - CG 4.45 (the file says "stage 1: halfway out"), then OD2 5.14 at k=500. **NO QM/MM has ever descended from `eq6`:** the only QM/MM dynamics in site.yaml are `naclong` and `rwon`, both from the condemned `nac` lineage, and every `asp*`/`mich*` qmmm section is a geomopt. So the 50 ps QM/MM half of the protocol is UNRUN; it needs no new tooling, ~18 h wall, and one decision first - which of the five `eq6` restraints it carries.** **CORRECTED ¶275: the claim that no QM/MM dynamics exists is WRONG - the `qmmm` stage key is `time`, not `nvt_time`, and eleven sections already run QM/MM MD, eight at `time: 50`. What is true is that none starts from `eq6`. And the restraint question is answered: **QM/MM carries NONE** - MM equilibrates everything around the site, the restraints preserve the crystal geometry while it does, and QM/MM captures the system accurately (user). Section **`eqqm`** is written and validated - identical to `aspqm2` except `pdb_file` - and NOT submitted.** **¶274 WITHDRAWN BY ¶276 after an independent audit: `eq6` is NOT a clean Michaelis complex.** It restrains Asp92 OD1 at 3.90 AND `coordination_redetect: true` adds Zn-OD2 2.79, so the carboxylate is pinned at BOTH ends for 10 ns at the values item 3 below calls wrong by 1.4 A - and item 3 already says this gate needs re-passing from the 6DQH numbers. Further back, `eq5`/`eq6` start from **`CSR_crystal_v2`-s input pose**, whose carbonyl was placed by ¶68-s hand restraints (Zn-O2x 1.94, Zn-O1x 3.82) - the family §2 voids for restraint laundering - and eq6-s own `Zn-O1x 3.82 k500` is one of those imposed values re-read as preservation. **So there is NO frame in this project where Asp92-s position was found rather than imposed:** eq6 holds it at voided values on a voided pose; relax10 reached 6DQH-s values through three actuator stages. Every `ours` conclusion about Asp92/Lys226 is a statement about the restraint schedule; only the matched DFT-vs-GFN2 comparison survives, as common-mode. **`eqqm` remains UNSUBMITTED.** **open as a scientific question, not blocked on tooling (¶194).** The docked pose binds with the carbonyl at 5.43 Å and one attack restraint; 7UHI/7UHJ put L1's at 2.53/2.63 Å (¶123). Deciding between them is the blocking question (¶89) and needs evidence, not a revert to `CSR_ligand` (§2a). **¶247 measured the live reactant against 7UHI: `relax10`'s ligand centroid is 6.20 Å out** (fit RMSD 0.310 Å), against 0.98–3.66 Å for the nine docked poses — `eq6` restrained `Zn–O2x` to ~2.6 Å and the body swung away. Tracked in the map as `question-is-the-reactant-pose-experiment-anchored`, a standing premise of the thesis (¶248). **RESTARTED 2026-11-09 (¶249).** The 5AXO route (¶178) was never resumed after `prod100c` NaN'd on 3 Nov; ¶249 diagnosed that as **4 fs** — `md_prod100c` has no `nvt_timestep` and inherited 0.004, while every reactant section states 0.002, a fix `eq5` wrote down weeks ago and this arm never received. The restart is not a resubmission: `finalsystem.pdb` has Asp92 at Zn–OD2 **2.795** where 6DQH gives 5.14, and the old restraint targets the **voided** 3.81 (¶216). So `prodpull` → `prodpull2` → `prodpull3` stage the ~2.3 Å pull as `asppull` did, then `prodrelax10` matches `relax10`'s 10 ns at 2 fs, all with `coordination_redetect: false` so the voided values cannot be re-added. **No substrate restraint** — ¶159 measured nothing of the hydrolysed product within coordination range of Zn1. **`prodpull` DONE (¶250): 9.7 min, 2 ns, NO NaN**, and stage 1 alone met its restrained targets at k=50 — Zn–CG 5.131 against 6DQH's 5.15, salt bridge 2.788 against 2.79 — while **Zn–OD2 came out 2.795 → 4.465 with nothing restraining OD2**, still 0.68 Å short of 5.14. Zn–NZ overshot to 5.474, so stage 2's stiffening has work to do. **Both histidines held** (His88 2.223 unchanged, His164 2.197), so ¶223's failure mode did not recur. **The 2 fs fix is NOT yet vindicated:** `prod100c` survived 22.68 ns at 4 fs, so 2 ns proves nothing; `prodrelax10`'s 10 ns is the test and is still shorter than 22.68 ns, so a clean run will be consistent with ¶249 without confirming it. Stages 2–4 each need the previous last frame, so they go in sequence. **`prodpull2` SUBMITTED as job 32523206 (¶254)** after stage 1 passed all three gates; its `require.same_as` dry-run accepted it against `prodpull` with only `pdb_file` and `restraints` differing. Stage 1 matched **neither** reactant pattern - k=50 took Zn-CG to within 0.019 Å of target in one stage where ¶222's reactant stage 1 moved it 0.10 Å - most likely because the product carries no substrate restraint (¶159) pulling against the carboxylate. So stage 2's remaining job is narrower: recover Zn-NZ's 5.474 overshoot to 5.27 while OD2 continues out on its own. **Stage 2 DONE clean and `prodpull3` SUBMITTED as job 32523567 (¶255).** 2 ns at 2 fs, no NaN, and **k=500 holds its targets to within 0.004 A** - Zn-CG 5.148 against 5.15, salt bridge 2.786 against 2.79 - which confirms ¶191's "of order 500" estimate by measurement. Zn-NZ recovered from 5.474 to **5.215**, 0.055 A past the 5.27 target the other way. **Zn-OD2 is still unrestrained and still moving outward on its own, 4.465 -> 4.564**, leaving 0.576 A to 6DQH's 5.14 - the gap stage 3 closes by dropping the CG handle and asserting Zn-OD2 5.14 directly. Site held for the third stage running (His88 2.229, His164 2.109). **`prodrelax10`'s 10 ns is the real test of ¶249's timestep diagnosis**, since three clean 2 ns stages say nothing about a failure that took 22.68 ns at 4 fs. **Quota 242/300 GB** and climbing - a `cleanup.sh` pass is due before the 10 ns lands. **THE PULL IS COMPLETE and `prodrelax10` SUBMITTED as job 32603682 (¶256).** Stage 3 reached Zn-OD2 **5.061** against its 5.14 target - a 0.079 Å shortfall against stage 2's 0.004, because this restraint pulls a carboxylate oxygen away from a formal +2 charge (¶191's effect, an order of magnitude smaller at 5.14 Å than at 2.80) - with Zn-CG released drifting **out** to 5.297, Zn-NZ 5.251 and the salt bridge 2.789. **His88's last frame reads 2.337, outside the gate's 2.0–2.2 band, and is FINE over the trajectory: 100% occupancy, min 2.09 / mean 2.23 / max 2.57.** Judging it on one frame would have stopped the chain wrongly (¶198). **But measuring the trajectory to check that revealed the real problem: the zinc is SIX-coordinate in 200 of 200 frames** — three waters resident at 100% (¶191's artefact again) **plus the hydrolysed product's own `O4x` on the metal at 2.13 Å in every frame**. That is new (`prod100c` had O4x/O5x at 3.11/3.15, never inside 2.5) and **contradicts ¶159**, which measured in 5AXO that nothing of the product coordinates Zn1 and concluded the arm needs no substrate restraint. **The convergence gate before `prodqm` requires four-coordinate at 2.50 Å, so on this trajectory it fails as `prod100c` did.** Open question, not settled here: whether O4x on the metal is an MM artefact GFN2 will undo (as ¶200's O1x went 97.9% → 10%) or needs a restraint holding the product off — which would reverse ¶159. Then `prodqm` → `prodopt` → `recombine`, with 7UHI as the check on where the re-formed carbonyl lands |
| 3 | Equilibration that preserves the site | **PASSED on 2026-11-06 by `eq6` (¶214)**, after failing both arms in ¶191. Job 32177894, 10 ns NVT, 43.7 min on one H100. Every configured restraint held to within 0.03 A (O01-C4x 3.48, Zn-O2x 2.57, Zn-OD1 3.87, Zn-O1x 3.79, NZ-OD2 2.79), Lys226 is the ammonium the salt bridge implies, and the metal is **four-coordinate at 2.50 A** (2 His, hydroxide, water) with the carbonyl just outside at 2.57. Last frame: `md_eq6_results/NVTtrajectory_lastframe.pdb`. **Caveat that limits what it proves:** `coordination_redetect` added its own `Zn-OD2 2.79` restraint, so Asp92 was held at both ends and this run does not test whether the carboxylate would approach - item 11 does. **RE-PASSED 2026-11-06 (¶224) by `md_asppull3`**, which matches 6DQH on every Asp92/Lys226 distance to within 0.1 Å — Zn–OD2 5.05 (5.14), Zn–OD1 4.19 (4.28), Zn–CG 5.09 (5.15), Zn–NZ 5.26 (5.27) — with O01–C4x at 3.47 through three successive pulls, and **OD1 arriving with nothing restraining it**. **That frame is NOT the QM/MM start.** Job 32384737 was submitted from it and **cancelled at 5.16 ps (¶228)**: `asppull3` ran only 2 ns and its CA RMSD was still climbing, three highest deciles last. (¶225 gave a second reason — box volume drift +5.40 nm³ — which is **retracted in ¶231**: NPT box volume steps once and plateaus, so a first-to-last difference measures travel, not convergence, and `asppull3`'s box was converged. The RMSD reason stands.) **`relax10` (job 32405173) finished and PASSED the gate (¶231):** RMSD's last four deciles 1.41/1.38/1.38/1.40, spread 0.03; T drift +0.094; all six restraints held to within 0.09 Å; and **unrestrained Zn–OD1 at 4.33 against 6DQH's 4.28, Zn–CG 5.19 against 5.15, after 10 ns of 300 K MD**. Sphere still five donors at 2.50 Å with Asp92 outside. The QM/MM leg is **`aspqm2`** from that frame, chunk 1 running as **job 32416288**. **Chunk 1 has reported, at 32 of 50 ps (¶232), and it answers the pre-registered question in the affirmative: GFN2 chelates Asp92 onto the zinc within 8 ps with the salt bridge intact.** `relax10` remains the best MM starting structure in the project; what is now known is that GFN2 will not keep it. **Chunks 2-6 are NOT being run - the user's decision, 2026-11-07 (¶233): stop at chunk 1.** Their purpose was to decide the question ¶232 closed. Chunk 1 runs to 50 ps and was not cancelled. **The next leg is the def2-SVP QM/MM geometry optimisation from `md_relax10_results/NVTtrajectory_lastframe.pdb`, then the def2-TZVP single point.** **The QM/MM equilibration is skipped - the user's instruction, ¶234: long QM/MM is only practical at xTB.** Section `aspdft` and launcher `docs/csr/aspdft.sh` are written and gated (wb97x-v/def2-SVP, 124 QM + 6 link atoms, 8 A active region, nothing constrained, `opt_maxiter: 25`, 32 cores) and **SUBMITTED as job 32453561** (¶235) - 32 cores, 120 GB, 48 h. The active region is the **QM atoms only** (`actradius: 0`), not the base 8 A: the channel project measured an 8 A region with MM waters climbing 30-45 kcal/mol uphill with good step quality and never converging in 150 steps, while a QM-only region converged in 44. The frozen second shell is a stated approximation - everything the question turns on is quantum. **MEASURED, 2026-11-07 (¶236): 110-118 min per step, not 20-35** - the SCF alone is 87 min of it, 74%, at 1,211 basis functions. So the 48 h wall buys ~25 steps against `opt_maxiter: 60`, the wall arrives before maxiter, and **a wall kill writes no `QM_MM_optimized.pdb`** - recoverable from `geometric_OPTtraj_Full.xyz` with `traj_frame.py`, as ¶106 did. The optimisation itself is healthy: energy monotonic, trust radius steady, zero SVD errors and zero `LinAlgError`. **And the first DFT answer points the other way: Asp92 moves 0.07 A OUTWARD over three steps and NZ-OD2 tightens 2.880 -> 2.766 against 6DQH's 2.79.** Three steps is a direction, not a stationary point, and it is not a matched comparison with GFN2 (50 ps of 300 K dynamics against a 0 K optimisation). `aspqm2` chunk 1 **finished at its full 50 ps**; the last 18 ps add nothing and contradict nothing, with the bidentate chelate holding and the substrate still leaving (O01-C4x 7.4 A at 50 ps). **Decided 2026-11-07 (¶237): it runs to its 48 h wall** (ends ~15:10 on 9 Nov, ~25 steps). It is resumable, but **not by `resume: true`, which is a no-op on this leg** - the optimise path never calls `resolve_resume`. The route is `python docs/csr/traj_frame.py protdft/qmmm_aspdft/geometric_OPTtraj_Full.xyz md_relax10_results/NVTtrajectory_lastframe.pdb <out.pdb>` and a new section taking that PDB, as ¶106 did; a restart loses geomeTRIC's accumulated Hessian and trust radius, a few hours at this rate, while `pyscf.chk` carries the SCF guess. `constraints.txt` is absent, confirming by measurement that geomeTRIC was given no constraint block (¶134/¶137 both avoided). **The matched GFN2 comparison is running alongside it: `aspxtb`, job 32461816 (¶238)** - same frame, same QM region, same charge, same active region, same optimiser and criteria, nothing constrained, `opt_maxiter: 300` because an xTB step is minutes. Only `qm_engine` differs, which removes the dynamics-versus-minimisation confound in reading ¶232 against `aspdft`. **IT HAS ALREADY FINISHED AND IT ANSWERS THE SECOND PRE-REGISTERED OUTCOME (¶240): GFN2's own minimum puts Asp92 *further out* than the crystal** - Zn-OD2 5.153 -> 5.383, Zn-OD1 4.327 -> 4.952, salt bridge 2.880 -> 2.718, substrate carbonyl onto the metal at 2.282 - converged in 87 steps and 228 s. So ¶236's reading of `aspdft` as evidence that the chelate is GFN2's Hamiltonian is **retracted**, and `gfn2-over-coordinates-...` is narrowed to say the bias is in the barrier, not the minimum. A confound that cannot be removed by what has run: both optimisations are 0 K **and** hold the MM environment frozen, where ¶232 was free at 300 K, so the chelate may need thermal energy, second-shell relaxation, or both. **A GFN2 minimum of this site is therefore not discredited, and the def2-SVP leg is a check on GFN2's dynamics rather than a replacement for its minimum.** **`aspxtb8` (¶241) reopens the 8 A active region from `aspxtb`'s converged minimum to remove the frozen-environment half of that confound - same Hamiltonian, same QM region, nothing constrained, ~485 active atoms. That submission did NOT happen on 7 Nov - `config.yaml` had no `qmmm_aspxtb8` section and `sacct` no such job, so the `--submit` never ran. **Resubmitted 2026-11-08 as job 32489558 (¶242).** **`aspdft` at 13 steps (¶242) overturns its own first three: Asp92's outward drift reverses at step 6 and Zn-OD2 comes back to 5.134 against 6DQH's 5.14, flat to +/-0.005 A over the last four steps.** So the DFT minimum neither pushes the carboxylate out nor pulls it in; it holds it where the crystal has it, which strengthens ¶240's surviving claim and makes the observation node's "moves away" wording wrong. **The new monotone is Lys226: Zn-NZ 5.276 -> 5.131 with no reversal after step 2**, the ammonium moving into the vacant Zn2 subsite while holding NZ-OD2 at 2.70-2.73 - the thesis's own motion, unrestrained, but 0.145 A in an unconverged optimisation and *away* from 6DQH's 5.27, so a direction and not a distance. Energy monotonic throughout (-5201.1362 -> -5201.3871 Eh), quality 1.07-1.20, trust capped at 3.000e-01, zero SVD errors and zero `LinAlgError`. The rate improved to 109/96/91 min a step as the SCF reuses `pyscf.chk`, so the wall buys ~16 more steps to ~29 total, and `grms` 1.339e-03 decaying ~8% a step will reach ~4e-04, not 1e-04. **¶242 argued from that for stopping; the user's decision (¶243) was to let it run, and that decision paid (¶244): at 25 steps Zn-NZ HAS TURNED OVER AND FLATTENED, reading 5.140 at steps 23, 24 and 25.** **ENDED 2026-11-09 (¶253): `TIMEOUT` at 28 steps**, elapsed 2-00:30:13 against a 2-00:00:00 limit - 30 min into Slurm's grace period, which is why reads at 15:32 and 15:41 still found it alive. No `QM_MM_optimized.pdb`; the frame was recovered with `traj_frame.py` (`frame -1 of 28, energy -5201.390805536154`, matching step 27 exactly) as `protdft/qmmm_aspdft/aspdft_final_step27.pdb`, and is committed water-stripped as `docs/csr/structures/aspdft_final_nowat.pdb`. **Final: Zn-OD2 5.122, Zn-OD1 4.528, Zn-CG 5.219, Zn-NZ 5.140, NZ-OD2 2.732** against 6DQH's 5.14 / 4.28 / 5.15 / 5.27 / 2.79 - four of five within 0.14 A, nothing restrained. **Zn-NZ held 5.140 at steps 23, 24, 25 AND 27**, so the settled-distance claim stands on four readings. Final `grms` 2.467e-04, having risen from 2.201e-04 at step 26 - the last steps oscillate in the floor rather than closing on 1e-04, so this is a settled geometry at an unconverged gradient. Zero SVD errors, zero `LinAlgError`. Unrestrained `Zn-O2x` ends at **2.501** against 7UHI/7UHJ's 2.53/2.63, which is one coordinate agreeing with a crystal inside a pose 6.20 A from the experimental mode (¶247) and is not evidence about the pose. `geometric_OPTtraj_Full.xyz` (43.7 MB) is now redundant except for intermediate steps and is flagged, not deleted. So Lys226's ammonium sits **5.14 A from Zn1, 0.13 A closer than 6DQH's 5.27** - a measured distance, where step 13's 5.131 was still falling. The site at step 25, nothing constrained: Zn-OD2 5.123 (5.14), Zn-OD1 4.534 (4.28), Zn-CG 5.223 (5.15), Zn-NZ 5.140 (5.27), NZ-OD2 2.729 (2.79) - **four of five within 0.14 A of the crystal**. Energy monotonic at all 25 steps to -5201.3906 Eh, `grms` 3.820e-04, quality 1.15-1.35, zero SVD errors and zero `LinAlgError`; the rate did NOT keep improving (124/132/116 min against 91 at step 13), so the wall lands near step 27 and writes no `QM_MM_optimized.pdb`. Recover with `traj_frame.py`; the def2-TZVP single point takes that frame.** **`aspxtb8` (32489558) CONVERGED (¶244): 103 steps, 479 active atoms, 15.3 minutes, and it gives ¶241's SECOND pre-registered outcome - freeing the second shell does NOT bring Asp92 in** (Zn-OD2 5.383 -> 5.092, Zn-CG 5.564 -> 5.777). So the frozen environment was not what held the carboxylate off the metal, and of the two explanations for ¶232's chelate only **thermal energy** survives. The carboxylate rotates once the shell is free: OD2 in to 5.092, **OD1 out to 5.830, 1.55 A off 6DQH's 4.28 and the largest such distance in the project** - monodentate to Lys226, nothing to the zinc, which is both a sharper version of the thesis geometry than the crystal shows and this arm's largest disagreement with the crystal. Its last two steps rise 3-4e-03 kcal/mol with Quality -2.99/-1.96 and the trust radius collapsing: **not** the channel project's failure (30-45 kcal/mol *with* Quality ~1), so the screening test needs magnitude as well as quality. **Three setups - DFT/124, GFN2/124, GFN2/479 - now put the nearest Asp92 oxygen at 5.09-5.38 A and never on the metal. The one open question on this arm is ¶232's 300 K chelate, which no minimum explains.** **¶245 breaks that agreement down coordinate by coordinate, and only half of it is safe: there is NO DFT run with an 8 A active region** (`aspdft` is `actradius: 0`, so the matched pair is `aspdft` vs `aspxtb`, both 124 active atoms). **Matched, the two methods agree to 0.055 A on Zn-NZ and 0.011 A on NZ-OD2, and disagree by 0.26-0.42 A on the carboxylate** - Zn-OD1 spans 1.296 A across all three setups. So **where Lys226 sits** and **that Asp92 is not on the metal** are method-independent; **how Asp92 is turned is not**, and that rotamer is the coordinate the mechanism runs through, so any statement about its orientation must name its run. GFN2 is 0.06-0.08 A shorter than DFT on both histidine nitrogens - it **over-binds the zinc and still keeps Asp92 out**, bias and result pointing opposite ways. **The user declined the DFT-from-the-chelate test as not worth the compute (¶245), so the barrier-versus-minimum separation stays OPEN and must not be written up as settled.** **A new arm now needs no launcher script:** `sections.py` takes declarative `require:` (`unset`/`equals`/`same_as`) and `submit:` blocks, with `--dry-run` and `--submit`; **the eight launcher scripts are DELETED (¶239)** - every gate and sbatch line is now a `require:`/`submit:` block on its own section, with `aspqm*.sh`'s warning reconciled to a refusal; `cleanup.sh`, `convergence.sh` and `conv_relax10.sh` stay, being analysis. Still open: `sections.py` belongs in `src/mcube/` as `python -m mcube.sections`, since nothing in it is CSR-specific. It starts from `relax10`'s frame, not the GFN2 chunk's, or ¶206 rule 3 would exclude the result. `aspqm` is kept but superseded.

**The gate, as ¶231 revises it:** CA RMSD flat over the final three or more deciles; T drift under ~0.2 K; configured restraints held to ~0.1 Å; unrestrained second-shell distances still matching the crystal; and box volume judged by the **final-three-decile spread of the NPT phase** (under ~1 nm³), never by a first-to-last difference. `nvtsim.csv` has no box column at all — NVT is constant volume — so this metric only ever describes NPT. Earlier note, kept: `eq6` is repairable and does not need re-running. Its coordination sphere is right (four-coordinate, correct composition, Asp92 at 2.81 Å is outside the 2.50 Å radius), so rules 6 and 7 do not condemn it — only its second shell is wrong, by 1.4 Å. The fix is a relaxed `scan` pull along **Zn–CG only**, 3.72→5.15 Å, with `eq6`'s attack-coordinate and carbonyl restraints kept in place, then release for QM/MM. **— that route is impossible and was not taken: ¶220, `optimizer_constraints` makes every constrained `scan` non-convergent, and ¶223 showed Zn–CG is nearly blind to the carboxylate rotation anyway. It was done as restrained `md` along Zn–OD2 instead.** **Earlier caveat, kept:** the distances it was restrained AT are wrong. `eq6` holds Zn–OD2 at 2.79 and Zn–OD1 at 3.90; 6DQH measures 5.14 and 4.28. By the standing rule — restrain what the metal affects at its crystal distance — this gate needs re-passing from the 6DQH numbers before anything downstream counts as a valid starting structure. Earlier diagnosis, kept: the attack-coordinate restraint was replaced, not added to.** Re-run needs `[C:2:O01, C:1:C4x, 3.47]` **and** `[B:1:ZN, A:92:OD1, 3.81, 50.0]` in the list. Still to fix alongside: 50 kcal/mol/Å² does not hold Asp92 OD2 at 2.80 (mean 2.44/2.37), a bulk water holds the free site 97.0%/89.3%, and `prod100c` NaN'd at 22.68 ns — the product arm's second NaN, so it predates ¶186 |
| 4 | Nucleophile identity, origin, protonation state | not started — blocked on 1–3. ¶48 and ¶107 disagree **in sign**. One datum arrived anyway: **Lys226 NZ–O01 at 2.72 Å mean in 100% of 5000 frames** (¶191) |
| 5 | PROPKA/H++ and the His164 HID/HIE sensitivity check | **NOT blocked — propka is on Bunya via `protonpottsmpnn` (user, 2026-11-13, ¶260), so the install was never needed.** To be run as **weak** evidence only: the user's caveat is that propka is untrustworthy for metalloproteins, and the test that decides Asp92's protonation is the unmade QM/MM comparison between `ohH` (Lys226-protonated, 20 h already run, ¶118/¶119) and `asph` (Asp92-protonated, ¶153). Previously recorded as **blocked on one pip install**: neither `propka` nor `pdb2pqr` is in the ASH env, both are pure Python, so `pip install propka pdb2pqr` is the whole of it — the user's env, so their call (¶185). Open since **¶7** |
| 6 | scan → NEB → TS → frequencies → IRC, ≥3 snapshots | **¶389: THE NEB IN THIS ROW IS NOT THE ROUTE ANY MORE.** ¶336 abandoned it on the reactant arm (user, 2026-11-24: "Yes, scan then ts") and ¶332's reason - the 665-atom MM surface too rugged for twelve images to stay in one basin - applies to this arm equally, though ¶336's decision did not name it. `pstep1`/`pstep2` are therefore to be read as record, not plan; whether this arm goes scan → `ts` as well is NOT DECIDED. It is blocked on the pose regardless (below). **the chain is WRITTEN, not unstarted (¶252)**: `prodqm` → `prodopt` → `recombine` (scan, `C4x-N1x` → 1.39 Å, 12 pts) → `expel` (scan, `O6x-C4x` → 3.00 Å, 16 pts) → `pstep2`/`pstep1` (neb, nebts, 12 images) → `psaddle2`/`psaddle1` (ts, tsopt + freq + IRC), all on the product topology at charge 0, all now with `submit:`/`require:` blocks. **`expel`'s `scan_16.pdb` IS the Michaelis complex** ¶178's route exists to produce, so this is gated only on `prodpull2` → `prodpull3` → `prodrelax10` → `prodqm` → `prodopt`. **OPEN before any of it runs: what `actradius` a NEB takes** — `actradius: 0` makes the two endpoints' active regions identical by construction but freezes two *different* MM environments, whose energies then differ by a constant that does not cancel in a barrier; ¶235 settled it for optimisations only, and gating it was deliberately NOT done (¶252). The paper's actual content. **BLOCKED, and the block is now measured (¶247): `relax10`'s ligand centroid is 6.20 Å from 7UHI's transferred moxalactam** (fit RMSD 0.310 Å, the best this project has achieved), against 0.98–3.66 Å for the nine docked poses and 5.15 Å for `scan_00`. `eq6` restrained `Zn-O2x` to ~2.6 Å and `relax10` held it, but the body swung away: centroid 7.28 Å from the metal where L1's is 4.77, C3 carboxylate 5.7–6.8 Å out. Right coordinate, wrong body. ¶207 applies verbatim — a path from this reactant would spend its barrier moving meropenem across the site. **The route of record is ¶178's** (`prod100c → prodpost → prodqm → prodopt → recombine`, re-forming C4x–N1x from 5AXO's hydrolysed meropenem), half built at ¶159 and stalled at `prod100c`'s NaN (¶191); ¶156 §5.2's L1-graft route was **rejected** by ¶178 and must not be re-proposed (¶246). **Also do not re-derive "dissociation-implies-bad-pose"** — discarded at ¶89, ¶192, ¶194 and again at ¶246; the `wt100c` substrate loss was one config line. What survives ¶247 and does not depend on the substrate's body: the Asp92 and Lys226 second-shell results of ¶244/¶245. `l1_in_relax10.pdb` is in `CSR_mich/` as the reference geometry, and the transferred carboxylate lands 1.85 Å from our zinc, so a clash check is required before reuse |
| 7 | Cluster-model DFT-vs-GFN2 benchmark, Imhof-style | **the benchmark has been RUN and the result is recorded at last (¶215).** Two 51-atom clusters, O1x on vs off the metal: GFN2 gives -14.67 kcal/mol, wb97x-v/def2-svp gives -8.75. Same sign, **GFN2 exaggerates by 5.9 kcal/mol (x1.68)**. One calibration point, not an error bar; ¶198's reading of these same numbers as "GFN2 does not over-coordinate the zinc" is listed in retractions.md as stronger than its evidence. Earlier scoping, kept: 37 atoms of site (Zn, two 4-methylimidazoles, acetate, hydroxide, water), net 0, plus a ~15-atom substrate fragment giving −1. The two `sp` additions are **built** (¶188): `cluster: true` and `sp_engine: xtb|dft`. Still needs the cluster PDB and reading the ligand's connectivity from `mer_crystal.pdb`'s CONECT records rather than guessing it. Open since **¶9** |
| 8 | Protonation of the leaving nitrogen | not started |
| 9 | Per-residue roles reaching R, Q and K | **decided and applied (¶190)**: Arg90, Lys226, Arg229 and Gln93 **all in MM**, so charge deletion decomposes the set as one. QM charge 0 on both arms, set explicitly on all nine QM/MM-family sections. Deletions must still be run at **both ends** of the coordinate |
| 10 | Di-zinc comparison at identical level | not started — scope decision |
| 11 | Asp92 free energy | **in flight (¶213, ¶214).** Promoted from "deferred" because the discrepancy did survive 1-3: `eq6` holds Asp92 at 2.79 A only because it is restrained there, and ¶211 measured the unrestrained QM/MM lineage sitting at 1.93 A mean. A PMF along **Zn-Asp92 CG** (not an oxygen: a profile along Zn-OD1 is contaminated by every carboxylate rotation) is what decides it. **Re-scoped 2026-11-06 (¶216): this now tests a stated alternative rather than a discrepancy.** The user's hypothesis is that Asp92 is in equilibrium between Lys226 and Zn1, as a bridging aspartate is between two metals in canonical MBLs. No crystal can decide it — only 6DQH has both partners, and it gives one state (2.79 lysine against 4.28 metal) — so the PMF is the test: one minimum near 4.3 Å means the lysine is committed, two within a few kT means an equilibrium, one near 2.1 Å means our models were right and the crystal is the outlier. **Its instrument is now in doubt (¶232):** a GFN2 PMF would return one minimum near 2.1 Å whatever the truth is, since GFN2 puts the carboxylate there from a start where the crystal has it 4.3 Å out with the lysine attached. One datum the same run adds to the question itself: GFN2's answer is not an equilibrium but **both contacts at once** - 2.10 Å to the metal and 2.87 Å to the ammonium, for 24 ps - which is a bridging carboxylate in the literal sense, and if real makes the equilibrium framing the wrong question. **The window range must widen to at least 2.0–5.5 Å** to cover both candidate minima, and seeding from `eq6` starts inside the basin in question. `aspcg` (26 scan points from eq6's last frame) then `asp` (26 QM/MM windows, 2.3-4.8 A at 0.1 A, k=150, 45 ps equilibration + 60 ps data). Cost at the measured rate: 40.9 h per window, ~8,500 core-hours. **Not started — gated on the user's go-ahead**, and on writing 26 `seed` entries by hand because `window_seed` cannot take them from a `scan` |
| 12 | `md` resume | **done (¶182)** — one implementation now serves both stages |

**Item 9's deadline is the non-obvious one.** Arg90 and Lys226 are inside the
QM region in all eleven systems, so charge deletion can never reach them
(¶153); only Gln93 (−0.87) and Arg229 (+44.34) are measurable. Whether the
production system puts R, K, Arg229 and Q **all in MM** so the set can be
decomposed consistently, or whether the roles are done by computational
mutagenesis, changes what gets built — so it must be decided *before* the
equilibration.

**¶369 / ¶370: BOTH LEGS NOW HAVE A COMPUTED BARRIER, AND THESE ARE THE LIVE
NUMBERS.** Six jobs read 2026-12-02. Every `sp` log's own `Label:` was checked
against its intended structure and all eleven report the identical system
formula O14946 N383 H31231 C1358 Na26 Cl28 S6 Zn1.

    LEG 1  nucleophilic attack, `scan_attack`
      def2-SVP   scan_00 -0.033  scan_01 0  scan_10 +19.933  scan_11 +22.706
                 **scan_12 +24.535 = the maximum**  scan_13 +22.955
                 scan_14 +19.844  scan_15 +15.306
      def2-TZVPD tz01 0, tz11 +28.009, **tz12 +30.133** <- step 4, publishable
      bound      UPPER: a DFT energy on a GFN2 geometry, and the two surfaces
                 differ by 8.18-14.45 kcal/mol along this path. Quote it as
                 "about 30, upper-bounded", never as 30.133 alone.
                 **¶384 puts a size on "upper": at `scan_15`, free QM/MM
                 relaxation is worth 21.818 kcal/mol** (`bar15` -> `rbar00`,
                 same species, 0.004 Å apart along O01-C4x). That does NOT
                 correct +24.535 - the relaxation at `scan_12` is unmeasured -
                 but the slack is of the barrier's own order, so an ordering
                 argument that needs better than ~20 kcal/mol is not available
                 from restrained-scan `sp` energies at all

    LEG 2  ring opening with the proton free, `scan_ringopen_i` (hypothesis ii)
      GFN2       ridge **+9.72** over the relaxed basin; product **-14.02**;
                 ring-opening-first corner +52.67, which reproduces
                 `ringopen`'s 53.03 to within 0.4 and validates the surface
      DFT        **THE SIX ENERGIES ARE SOUND AND THEIR INTERPRETATION WAS
                 WRONG (¶380).** Relative to `rbar11`, kcal/mol:

                   i2  file        H03 on      GFN2    total     QM       MM
                   0   scan_00_01  **O01**    +2.608   +8.608  + 7.485  +1.123
                   1   scan_01_01  **O4x**    -6.267    0.000    0.000   0.000
                   2   scan_02_01  **O4x**    -6.262   -2.049  - 2.693  +0.644
                   3   scan_03_01  **O4x**    -2.730   -1.408  - 1.821  +0.413
                   4   scan_04_01  in flight  +3.449   +1.776  + 0.048  +1.728
                   5   scan_05_01  **N1x**    -7.128   -9.609  -10.955  +1.345

                 H03 is **not** transferring from O01 to N1x. It leaves O01 at
                 the first step of coordinate 2 and lands on **O4x, one oxygen
                 of meropenem's own C3 carboxylate** (C6x-O3x 1.247, C6x-O4x
                 1.248 Å), rides there for i2 = 1-3, and reaches N1x only at
                 i2=5. Measured at 14 grid points over i1 = 0, 1, 3, 6, 9, 11:
                 identical everywhere. **So `rbar11` is the O4x species and not
                 the reactant**, and every relative number above is quoted
                 against it
      reference  **¶384: `rbar00` is scored, so the row has a real reactant.**
                 `rbar00` - `rbar11` = **+5.8457**, so subtract 5.8457 from every
                 number above to put it on the tetrahedral intermediate:
                 i2 = 0..5 become **+2.762 / -5.846 / -7.895 / -7.254 / -4.070 /
                 -15.455**. The whole row lies BELOW the reactant. Checked: the
                 one-coordinate step `rbar00` -> `rbar01` (C-N 1.4855 -> 1.605,
                 H03 on O01 in both) is +2.7623 at DFT against +2.608 at GFN2,
                 agreeing to **0.154 kcal/mol**
      quotable   TWO things only. (1) **ΔE(O01-H -> N1x-H) = -18.217 kcal/mol**
                 at C-N 1.605 Å, i2=0 against i2=5, both of which ARE the
                 intended species. (2) the **O4x -> N1x step = +3.825** from the
                 O4x minimum at i2=2, 71.7% QM. The O01 -> O4x hop's barrier is
                 **unmeasured**: it happens inside one 0.282 Å step
      WHERE THE BARRIER IS  **on C-N, and `ringopen_h` already measured it.**
                 Its i2=0 row is the ring opening with the proton FREE, and at
                 GFN2 it climbs 0 / 2.693 / 8.589 / 15.818 / 23.195 / 30.053 /
                 36.580 / 42.493 / 45.897 / **47.881** (C-N 2.5612) and then
                 **drops to -22.739** at C-N 2.6806, where H03 transfers
                 **directly from O01 to N1x** unforced (O01-H03 0.971 -> 3.606,
                 N1x-H03 1.007). **¶381 read the flattening increments
                 5.91 / 3.40 / 1.98 as a plateau; ¶384 retracted it** - at DFT
                 the 8 -> 9 increment is +12.188, not +1.984
      so         leg 2's cost is the **C-N cleavage**, ~48 kcal/mol at GFN2
                 against `ringopen`'s independently measured 53.03, and the
                 proton transfer is the cheap part. ¶378's reading rule called
                 this branch correctly
      geometry   ¶381, the same row's monitors, Å: **Zn-N1x 3.901 -> 4.832** at
                 the top (0.93 Å AWAY, where L1's Zn2 moves TOWARD the
                 nitrogen), Zn-O2x 1.851 -> 2.305, O01-C4x 1.446 -> 1.255
                 smoothly, and **nothing substitutes** - Lys226 NZ-N1x
                 5.39-5.52 at every point (¶107 on a third coordinate), Asp92
                 OD2-N1x 5.12-5.21, Ser186 recedes 4.876 -> 5.635, HOH D:1902
                 closes to 2.573 at i1=7 and backs off. So the climb is charge
                 separation with nothing holding it, and the mutant arm's
                 prediction is that restoring Zn2 removes the retreat
      DFT bracket **READ 2026-12-07 (¶384).** `hbar00` 34300454, `hbar08`
                 34300455, `hbar09` 34300456, `hbar10` 34300457, `hbar11`
                 34300458. All pass: `Charge: 2 Mult: 1`, `wb97x-v`,
                 `def2-svp`, 47979 atoms, ¶317's identity exactly zero.
                 kcal/mol against `hbar00`, total / QM / MM:

                   i1   C-N      GFN2      total       QM        MM
                    0  1.4861   + 0.000   + 0.000   + 0.000   + 0.000
                    8  2.4415   +45.897   **+48.129**   +43.647   + 4.482
                    9  2.5612   +47.881   **+60.318**   +59.428   + 0.890
                   10  2.6806   -22.739   **-42.665**   -41.783   - 0.882
                   11  2.8002   -22.777   **-43.701**   -42.975   - 0.726

                 On `*qmreg_michrks_w`, **132 QM atoms against the `rbar`
                 series' 129, so NOT comparable with it**: `hbar00` - `rbar00`
                 is -76.340087 Eh, about one water's DFT energy, and the two
                 grids also start from different free minima
      so (¶384)  **the climb is real and larger than GFN2 said, and these five
                 points do NOT contain the maximum.** They bound it from below:
                 the transfer happens inside the single 0.1194 Å step i1=9 ->
                 i1=10, across which DFT falls 102.982 kcal/mol, and no
                 structure exists between those two points. **+60.318 is a lower
                 bound.** 60 kcal/mol is also not a catalytic barrier - this is
                 a restrained cut with the ring forced, no saddle and no
                 frequencies. **Of the 60.318, 59.428 is QM and 0.890 is MM**:
                 the protein outside the 132-atom region pays for essentially
                 none of this barrier
      next       **¶386 WITHDRAWS the finer C-N grid - see `retractions.md`.**
                 The i1=9 -> i1=10 step is not an unresolved peak on C4x-N1x.
                 ¶380 measured it: **H03 leaves O01 (0.971 -> 3.606) for N1x
                 (1.007)** while C-N moves 0.1194 and the water coordinate holds
                 at 2.5956. On `ringopen_h` the driven pair is
                 `[D:2550:H1, C:1:N1x]`, the DONOR water's proton, and **H03 is
                 driven by nothing** - so no C-N spacing brackets this, and a
                 denser row relocates the jump instead of resolving it. The rule:
                 refine the coordinate the event RUNS ALONG, not the one it was
                 FOUND IN
      written    **¶387: `ringopen_d` IS WRITTEN** (site.yaml, after `hop`) -
                 C4x-N1x x **O01-H03**, 12 x 8 = 96 points, GFN2, on
                 **`ringopen_h`'s 132-atom surface** so ¶207's two-surfaces rule
                 is satisfied and **its i2=0 row IS the stepwise path whose
                 points `hbar00`/`hbar08`-`hbar11` already carry def2-SVP
                 energies**. `same_as ringopen_h except [atoms2, end2, points2,
                 monitor]`, so the columns coincide by construction. Every
                 selector in it already appears in a section that has passed
                 `--dry-run`. **¶390: GATED AND IT PASSED. NOT SUBMITTED** -
                 `DRY RUN - config.yaml not touched. Every check above passed
                 for: scan_ringopen_d`. 13 selectors, every one resolved in the
                 47,979-atom structure; `same_as ringopen_h` compared 13 keys
                 and **the 4 that differ are exactly `atoms2`/`end2`/`points2`/
                 `monitor`**, the four declared in `except`; and `qm_residues`
                 resolved **WITH `D:2550:HOH`**, i.e. 132. ¶387's design claim -
                 identical columns, so row i2=0 is a control and the row maxima
                 are comparable - is now CHECKED rather than asserted
      queued     **¶392: SUBMITTED on the user's instruction - job
                 **34328151**, `PD` on `general`, 8 cores / 32 GB / 24 h.
                 Both load-bearing checks printed: `qm_residues` WITH
                 `D:2550:HOH` (132, so ¶207 is satisfied) and `same_as
                 ringopen_h` differing in exactly the four `except` keys.
                 **The ~13 h is an ESTIMATE from `ringopen_i`, not a
                 measurement** - read `sacct -j 34328151
                 --format=JobID,MaxRSS,State,Elapsed` when it ends (¶338's
                 debt). `resume: true`, so `points`/`points2` must NEVER change
                 on a resubmission. **My first attempt was refused**: the gate
                 takes `ringopen_d`, while its own report and sbatch line read
                 `scan_ringopen_d`, the output directory - exit 1 and
                 `config.yaml` untouched
      running    **¶393 (checked 2026-12-08 17:14): RUNNING on `bun058`, 10 of
                 96 points.** It does the **i2=0 control row first**. Measured
                 against `ringopen_h`: points **0-7 agree to <=0.18 kcal/mol**
                 (point 0 to 3.1e-7 Eh), so the `same_as` construction is
                 confirmed on the SURFACE and not just in the config - but
                 **from i1=8 the rows differ by 17.110 kcal/mol**, different
                 structures at the same GFN2. `ringopen_h` pins the donor
                 water's H1 and held the system out of a lower basin;
                 `ringopen_d` leaves it free and relaxes into it. **¶384's
                 def2-SVP points are at i1 = 0, 8, 9, 10, 11, so ONLY i1=0 is a
                 shared geometry** - `hbar08`-`hbar11` may NOT be attached to
                 `ringopen_d`'s grid (`retractions.md`). The +48.129/+60.318
                 BENCHMARK survives, needing one surface and not one geometry.
                 **No i2>=1 row exists, so nothing yet bears on the mechanism.**
                 Per-point wall time went 4.0 min (0-7) -> 36 min (8) -> 25+ and
                 counting (10), so **a 24 h overrun is live**; `resume: true`
                 covers it and `points`/`points2` must NEVER change
      result     **¶394: COMPLETED, and the ordering is REVERSED.** 34328151,
                 exit 0:0, **16:47:04**, **MaxRSS 10.58 GB** of 32 asked (so
                 ¶338's debt is PAID: 16 GB would do). 96 points, 93 converged;
                 the three failures - (10,0), (6,1), (9,2) - are all off the
                 cheapest path. **H03 transfers to N1x at C-N 1.4861 Å, the
                 amide INTACT**, inside the i2 = 2->3 step, for **>= 20.60
                 kcal/mol**; the i2=3 row then runs 20.60 -> -13.58 with **no
                 interior maximum**. Cleaving first costs **>= 42.31** on the
                 same grid (47.88 on `ringopen_h`, 60.32 at def2-SVP). So
                 **protonation-first is cheaper by >20 kcal/mol and ¶380's "the
                 cost is the cleavage" is INVERTED** (`retractions.md`). Asp92
                 (3.57-6.93 Å from H03) and `D:2550` (2.51-2.73 Å from N1x) are
                 both IDLE, and **Zn-N1x CLOSES to 3.651 Å at the top** where
                 ¶381's row had it retreating to 4.832 - the anion Zn2 would
                 stabilise is never formed. **Caveat, and it is the whole
                 caveat: both numbers are GFN2, and ¶384 measured GFN2
                 understating THIS surface by 12.4 kcal/mol.** The ordering is
                 indicated, not established; def2-SVP on the i1=0 column is what
                 would settle it
      the price  **¶395: THIRTEEN `sp` JOBS RUNNING AT ONCE, 34406720-34406732**
                 (2026-12-10, user: *"Run the def2-SVP singlepoints and charge
                 deletion - simultaneously if possible"*), all 13 RUNNING across
                 eleven nodes within 7 s, `*bar_submit` = 64 cores / 128 G / 8 h.
                 **Arm A, `dbar01`/`dbar02`/`dbar03` (34406720-22):** the i1=0
                 column at wB97X-V/def2-SVP on `*qmreg_michrks_w` (132),
                 charge 2, **referenced to `hbar00`**, which ¶393 licenses
                 (the two sections' (0,0) points agree to 3.1e-7 Eh) and ¶342
                 forbids re-running. The column at GFN2 is 0.000, 3.723,
                 **17.812, 20.599 (max)**, 15.443, 11.003, 7.786, 5.975 - all
                 eight converged - so three points bracket where the DFT maximum
                 can sit. **Arm B, `cd0_*`/`cd3_*` (34406723-32):** ¶190's
                 charge-deletion decomposition, at **both** ends as ¶190
                 required - `scan_00_00.pdb` (+0.000) and `scan_03_00.pdb`
                 (+20.599). New region **`michaelis_s_w`** = `*qmreg_michrks_w`
                 minus Arg90 and Lys226, **`charge: 0` STATED on all ten**,
                 because charge deletion cannot reach a residue that is already
                 quantum and the live `michrk*` family never received ¶190's
                 decision (`retractions.md` on ¶190). `zero_charges_qm_only`,
                 never `zero_charges`, per `qmmm.py:266-275` - only the QM-MM
                 form survives being differenced between structures. Five
                 conditions per end (none, Arg90, Gln93, Lys226, Arg229),
                 individually rather than set-wise because the two cations are
                 known to act at opposite ends and a set could read ~0 by
                 cancellation. **Pre-registered:** dE(X) = [cd3_ref - cd3_X] -
                 [cd0_ref - cd0_X]; positive = X raises the barrier; ¶107
                 predicts Arg90 and Lys226 large and negative, ¶394 predicts
                 both ~0. **¶207:** arm B shares a surface with NOTHING on 132
                 or 129 atoms, so `cd*_ref` must never be subtracted from
                 `hbar00` or `dbar0*`. **Caveat:** deleting a point charge
                 measures a field, not an interaction, and omits the
                 polarisation a quantum Lys226 would have at 2.8-3.0 Å from a QM
                 Asp92. Gate: EXIT=0 on `--dry-run` and `--submit`, every key
                 **STATED**, every `same_as` resolving to exactly one declared
                 difference; `config.yaml` md5-backed-up to `cc1210cfg.bak`
                 first. site.yaml now 127 sections, 7 regions
      confirmed  **¶395, read from all 13 live logs within 4 min of submission -
                 the arm is WELL-POSED and the deletion DID fire.** Arm A:
                 **132 QM atoms, charge 2, 520 electrons**, identical in all
                 three. Arm B: **98 QM atoms** (not the ~86 estimated - Arg90 and
                 Lys226 are 34 atoms between them), **charge 0, 422 electrons,
                 identical in all TEN** - so the charge invariance along the H03
                 coordinate is now MEASURED and not just arithmetic, and ¶152's
                 failure mode is ruled out at both ends. Each deletion names its
                 residue whole: **A:90 24 atoms +1.0000 e, A:226 22 atoms
                 +1.0000, A:229 24 atoms +1.0000** (reproducing ¶190's own ARG
                 record exactly), and **A:93 17 atoms +0.0000** - Gln93 is
                 NEUTRAL, so what its deletion removes is a dipole field, not a
                 charge, and the "RQK cations" phrase covers R and K only. The
                 98-atom regions and the 422-electron counts are byte-identical
                 between the `cd0_*` and `cd3_*` twins, which is what makes the
                 two ends one comparison
      landed     **¶398: ALL 13 DONE, and BOTH halves changed what was expected.**
                 **Arm A** (34406720-22, walltimes 5686.6/4668.1/5990.3 s on an
                 8 h wall; 132 atoms, charge 2, 520 e, 1283 bf in all three and
                 in `hbar00`): the i1=0 column at def2-SVP is **0.000, 1.079,
                 22.978, 12.612** against GFN2's 0.000, 3.723, 17.812, 20.599.
                 **THE MAXIMUM MOVES FROM i2=3 TO i2=2** - 22.978, with the
                 proton-arrived structure **10.366 BELOW it**. `scan_energies.csv`
                 says why: `O01-H03` is driven 0.9703 -> 1.4545 Å while
                 `H03-N1x` sits at 2.465/2.525/2.564 and then **jumps to 1.130**,
                 so i2=2 is the proton IN FLIGHT and i2=3 is ARRIVED. A proton
                 transfer's maximum belongs at the in-flight point; **GFN2's
                 shape is the suspect one**. GFN2's error is signed BOTH WAYS
                 (-2.644, +5.166, -7.987), so ¶384's "understates by 12.4" is
                 not a direction (`retractions.md`) and **neither 22.978 nor
                 20.599 is a transition-state energy** - the 2->3 step crosses a
                 1.434 Å discontinuity and the saddle is inside it, off the grid.
                 The protonation-vs-cleavage ordering rests on 20.599 vs 42.311,
                 GFN2 against GFN2, which this does NOT touch; **no def2-SVP
                 point exists on the cleavage-first column, so the ordering is
                 still untested at DFT**, indicated and not established. Three
                 points were bought: the DFT shape is resolved for i2 <= 3 only,
                 on GFN2-optimised geometries. **Arm B** (34406723-32, all ten
                 98 atoms / charge 0 / 422 e / 995 bf, every deletion
                 `verified_after_run: True`): dE = **Arg90 -10.630, Gln93 -3.807,
                 Lys226 +6.632, Arg229 +2.303**, positive = raises.
                 **THE TWO CATIONS ACT IN OPPOSITION** - confirming
                 `arg90-and-lys226-act-at-opposite-ends-of-the-site`
                 energetically where it had only geometry - and **a set-wise
                 deletion as ¶190 specified would have returned -3.998 and
                 hidden both**. ¶107's prediction (both large and negative) is
                 **half right**; **¶394's (both ~0) is wrong on Arg90 and wrong
                 in SIGN on Lys226**, owned in `retractions.md`. ¶397 supplies
                 the mechanism: Arg90 NH1 closes 1.385 Å onto O01 as it turns
                 anionic, Lys226 NZ retreats 0.361 Å and tightens on a
                 carboxylate whose charge is static; neither by contact. **What
                 it is NOT:** `scan_03_00` is not the maximum, so this decomposes
                 reactant -> proton-arrived, a state-to-state change, and NOT the
                 barrier - the reference difference on arm B's own surface is
                 **-2.207 kcal/mol, negative**, and a barrier decomposition would
                 need five more points at `scan_02_00` (not run). **¶207 kept:**
                 no `cd*_ref` was subtracted from `hbar00` or `dbar0*`, and the
                 bar earns itself - the same geometry pair reads **-2.207 on 98
                 atoms and +12.612 on 132**, opposite signs for one event.
                 Caveat unchanged: a deleted point charge is a field, not an
                 interaction. Cost ~712 core-hours
      bunya      **¶390: CARRIED ACROSS, AND NOT BY HAND. Bunya is at
                 `c8f2ef9` and `ringopen_d` IS THERE** - proved by the gate
                 resolving `scan_ringopen_d` out of
                 `/scratch/user/uquadhik/mcube/docs/csr/site.yaml` itself.
                 **site.yaml is version-controlled and Bunya holds a clone, so
                 it is NEVER hand-typed**; ¶387's "base64 the SECTION alone, not
                 the whole file" was the wrong instrument for a tracked file.
                 `git pull --ff-only` moved **10 files / 3,157 insertions in one
                 command** - site.yaml, state.md, the log, retractions and the
                 claim nodes together. Three things made it safe and each was
                 checked FIRST: `origin` is `.../m3bl.git`, which **REDIRECTS**
                 to `mcube` (the repo was renamed, so the remote was never
                 broken and the record's "origin is m3bl" was true and
                 harmless); Bunya's `d3d89a9` is an **ANCESTOR** of local
                 `c8f2ef9`, so the fast-forward was safe by inspection; and
                 Bunya's tree held **203 uncommitted insertions** - ¶380's
                 `rbar00` series, hand-added there and already in local HEAD via
                 `a9bfac9`, so **superseded, not unique** - **stashed as
                 `stash@{0}` "cc1208", NOT discarded**. mcube being PUBLIC is
                 why the pull needed no credentials, which also sidesteps the
                 per-terminal credential socket
      shell      **¶390: ¶389's input failure was SELF-INFLICTED, and documented
                 before it happened.** `binder-physics/docs/BUNYA_BROWSER_SHELL.md`
                 (827 lines) is the only document for the bridge, and
                 `running-on-bunya.md`'s last section points at it in bold:
                 *"READ ... BEFORE driving the pane, not after something
                 fails."* Its §3 names this exact bug first: **in `Screen Reader
                 Optimized` mode `type` reaches xterm NOT AT ALL while `Return`
                 works**, so the shell produces a clean column of empty prompts
                 and looks alive. ¶389 turned that mode ON in order to read the
                 screen, and so CAUSED the failure it then spent the session
                 diagnosing. **Do not scrape the terminal at all** - it is
                 xterm.js on a canvas; write to a file under `/scratch` and
                 fetch it with `vscode-remote-resource` + `credentials:
                 'include'`. Also broken and now fixed: a bare `$L` (the doc:
                 `$P` is set in the user's profile, so single letters are one
                 profile edit from a silent trap - use `CC*`); a probe saying
                 "OK" without saying WHERE it ran (`pwd` + `which python` settle
                 the stale-file and new-shell traps in the same round trip, and
                 `which python` was `/usr/bin/python`, so **`module load
                 miniforge/26.1.0-0; source
                 $ROOTMINIFORGE/etc/profile.d/conda.sh; conda activate ASH`** is
                 required before any gate); and resizing the pane, which the
                 user flagged as pointless
      neb        **THE NEB IS ABANDONED AND THERE IS NO NEB STEP IN THE ROUTE.**
                 ¶336, the user's decision 2026-11-24: **"Yes, scan then ts"**.
                 ¶389 retracts ¶387's AND ¶388's "`ringopen_d` → neb/nebts →
                 DFT" sequence; both walked past that decision, ¶388 while
                 correcting ¶387. The reason is ¶335's trace and it is not an
                 iteration count: **dE floored at 3.913 (it 122) then CLIMBED
                 for 40 iterations, dS grew 6.74 → 14.11 and never settled,
                 MaxF_CI never came within 6× of its 0.0260 tolerance in 163
                 iterations.** ¶332: the 665-atom active region's MM surface is
                 rugged enough that twelve independently optimised images
                 cannot stay in one basin. Endpoints were proven to
                 0.051/0.063 - **"the endpoints were never the problem"**. ¶334:
                 **zero MBL mechanism papers use NEB**, and ¶387's own
                 literature search added none. `step1`/`step2`/`pstep1`/`pstep2`
                 stay on disk as the record of what was measured; do NOT
                 re-propose them
      the route  **`scan` → `ts`, and leg 2's `ts` IS ALREADY WRITTEN AND
                 WAITING.** `saddle2` (`site.yaml:2632`): tsopt + freq + IRC,
                 129 QM atoms, `hessian_atoms` the four reacting atoms,
                 `actradius: 8` locked to `saddle1` by `require.same_as` with
                 `actradius` NOT excepted, since the two legs are one surface.
                 `pdb_file: scan_ringopen/scan_SET_FROM_CSV.pdb` is **invalid on
                 purpose** so `sections.py` refuses it until leg 2 has a
                 maximum. `saddle1` proves the route runs: 33410206 from
                 `scan_attack/scan_11.pdb`, leg 1's 14.237 maximum,
                 `region_check.py` [OK]. **¶338's debt is still open on it:
                 32G OOM'd, 128G is a BOUND not a measurement, so read
                 `sacct MaxRSS` on the next attempt**
      so what    **`ringopen_d`'s job, corrected: it is the search for leg 2's
                 scan MAXIMUM, which `saddle2` has waited for since ¶336** -
                 not a product basin for a NEB. ¶341 is why `ringopen` could
                 not supply one: it rises monotonically, so its highest point
                 is its terminal ENDPOINT, not an interior maximum. ¶308's
                 refusal stands - the maximum of a driven scan is not a
                 transition state - and `ts` with tsopt, frequencies and an IRC
                 is exactly what converts one into one
      region     **THE ONE REAL TENSION, and it is the user's call.**
                 `ringopen_d` is on **132** (`*qmreg_michrks_w`) because ¶207
                 forbids comparing across regions and the +48.129/+60.318 DFT
                 row is on 132. `saddle2` is on **129** at `actradius: 8`, and
                 `same_as saddle1` does not except `qm_residues`, so
                 **`sections.py` would REFUSE a 132-atom `saddle2`** - the gate
                 catching it, which is right. Three ways out, none chosen:
                 **(a)** keep `ringopen_d` at 132 for the shape question only
                 and re-minimise its winning geometry at 129 before `saddle2`
                 (¶317's never-widen rule, one extra `qmmm` job);
                 **(b)** move the whole TS chain to 132, which needs
                 `scan_attack` and `saddle1` redone; **(c)** a 129-atom twin of
                 `ringopen_d` for the TS lineage and keep the 132 one for the
                 comparison - two grids, 192 points.
                 **¶390 MEASURED the trap as LATENT, NOT ABSENT.**
                 `region_check --strict` reports `[OK] ringopen_d <-
                 qmmm_attackmin_w` **and** `[OK] saddle2 <- scan_ringopen`,
                 which are both true only because they read DIFFERENT producers
                 today. **The moment `saddle2`'s `pdb_file` is repointed at a
                 `ringopen_d` grid point** - exactly what ¶389 says that section
                 has been waiting for - the producer's region becomes
                 `qmmm_attackmin_w`'s 132 against `saddle2`'s 129, and
                 **region_check WILL fail it**. So the gate does catch it, and
                 **(a) stays the recommendation**: re-minimise the winning
                 geometry at 129 before `saddle2`, never widen `saddle2`
                 (¶317's rule). The ONLY FAIL in the whole strict run is
                 `step2`'s `actradius` 8, moot since ¶336
      the list   ¶386 lists the WT arm's remaining options with what each one
                 answers, the measurement that fails without it (¶342) and its
                 cost. **None is proposed.** The prior question it opens with:
                 +48.129 at the last pre-transfer point is already far outside
                 any catalytic barrier, so sharpening this route's top refines a
                 number that has already ruled the route out - the open question
                 is whether the mechanism is CONCERTED (`ringopen_d`), not where
                 the stepwise top sits
      the tie    **¶384: `rbar00` ties the grids and the tie forbids joining
                 them.** Everything on `bar01`'s scale (both series are
                 `*qmreg_michrks` 129, `*sp_only`, charge 2, wB97X-V/def2-SVP,
                 47979 atoms - read from the logs): bar12 +24.535 is leg 1's
                 maximum, bar15 +15.306, **rbar00 -6.512**, rbar11 -12.358,
                 rbar21 -14.406, rbar51 -21.967. But `bar15` and `rbar00` are
                 the **same species** - the tetrahedral intermediate - and
                 differ by **-21.818**, because `bar15` is a restrained
                 `scan_attack` point and `rbar00` descends from
                 `qmmm_attackmin`, the free minimum of that same point, 0.004 Å
                 away along O01-C4x. **The junction carries 21.8 kcal/mol of
                 relaxation, not chemistry**, so the two legs cannot be drawn as
                 one profile and energies may not be subtracted across the
                 grids. Two energies are comparable when they share a
                 Hamiltonian AND a relaxation level; `same_as` checks only the
                 first
      the hop    **¶384: `hop` 34300453, 8/8 converged, GFN2, 36.3 min.** Driving
                 O01-H03 0.9691 -> 1.7000 Å from `attackmin`, H03 goes to
                 **N1x** (2.460 -> 1.953 Å) and never approaches O4x (min 2.874)
                 or O3x (min 2.823) - **the opposite of `ringopen_i`**, where
                 ¶380 measured the O4x relay at all 14 points checked. In both
                 cases **the restraint chose the product**, which is the
                 strongest evidence yet that neither grid's proton coordinate is
                 trustworthy. No bond forms: 1.953 Å is an H-bond, N-H is ~1.01,
                 and the 1.70 Å window ends before the transfer. `max_point` 5 =
                 **+33.965 at O01-H03 1.4912** (GFN2, NOT quotable), and points
                 5 -> 6 drop 19.5 while H03-N1x jumps 0.66 Å for a 0.104 Å step,
                 so 0-5 and 6-7 are different branches. Monitors answered:
                 **O01-C4x does not break** (1.446 -> 1.349, it shortens - a hop,
                 not a reversal of leg 1), **C4x-N1x free and barely moves**
                 (1.486 -> 1.530 - pulling the proton off does not open the
                 ring), **Zn1-O2x 1.856-1.888** throughout (the oxyanion stays
                 on the metal), **Lys226 NZ-O4x 3.40-3.59** throughout (it does
                 not let go), **Asp92 OD1-H03 6.727 -> 7.112** (a spectator,
                 ~7 Å and receding; says nothing about Asp92 on Zn1)
      bunya      kept from the retired blocker block: **the compute node has no
                 DNS, so `git pull` is impossible there.** `site.yaml` is carried
                 across as base64 typed into the code-server terminal and
                 verified by md5 each time (**78a51e0f8a7cd6482e404763f56de9b2**
                 as uploaded 2026-12-04). ¶384's two `site.yaml` edits are
                 COMMENTS ONLY, so Bunya's copy is behind in comments and needs
                 no re-upload; the next edit that touches a key does
**The two bounds run in opposite directions and a comparison that does not say
so is not a comparison.** A conclusion that step 4 is rate-limiting needs a gap
wider than that combined slack. **¶374 sharpens the rule that produced this
mess: a DFT barrier may only be read from a grid scored at DFT**, whatever the
cheap surface says about where the maximum is. ¶369 learned that on leg 1 and it
was written as a fact about leg 1, so leg 2 repeated it. **But the ordering may
not need free energies at all:** leg 1 is ~30 as an upper bound, and if leg 2's
true DFT maximum lands anywhere near its GFN2 value the gap is of order 20
kcal/mol, far wider than the combined slack. **¶378 weakens the antecedent**:
on the one row now scored at DFT, GFN2 is 8.7 kcal/mol out at the product end,
so "anywhere near its GFN2 value" is not an assumption this project is entitled
to make about the ring-opening corner either. Free energy would then be for the
absolute number against the kinetics, not for the rate-limiting step.

**Leg 2's route is decided on shape, and the alternative is untested rather than
refuted.** `ringopen_h` (hypothesis iii, the water relay) ran its full grid and
has a **70.6 kcal/mol step between two adjacent points**, 0.12 Å apart, so its
rows sit on different branches and no barrier can be read from it. The mechanism
was not tested; the coordinate failed. Saying otherwise would repeat ¶361's
error of asserting what the instrument's own failure hid.

**What this does NOT change.** No saddle optimisation, no frequencies, no IRC,
on either leg - that limitation is unchanged and stated. GFN2 energies remain
unquotable here. The mutant arm **has a system: `preprocess` PASSED** - job **34301779**,
`[DONE]` in 18.9 s at 12:22 AEST on 2026-12-07, `finalsystem.pdb` written
(¶383). Its QM region was detected from the metals alone and came out as
**B:1/B:2 ZN and A:73/77/78/149/211 = ours 88/92/93/164/226**, which confirms
the renumbering from a direction that could not have inherited the error. Eight
coordination restraints, **both** zinc spheres: Zn1 His164 2.10 / His88 2.20 /
OH 2.24 / carbonyl 2.86; Zn2 Asp92 1.92 / His93 2.23 / His226 2.34 / OH 2.65.
The hydroxide **bridges both metals** and the WT's does not - re-measure after
equilibration before treating that as a result.

**The mutant `md` HAS started, 2026-12-15 (¶410): `dmmin` is job 34722111**,
**FINISHED 2026-12-15 12:36:51 AEST in 654.9 s = 10.9 min** (18% of the 1 h
wall), and **Slurm records it FAILED**: `cli.STAGE_PRODUCTS["md"]` wants
`lastframe` or `trajfile`, which a run with both production phases skipped
cannot produce, so `confirm_produced` exits non-zero on a run that did what it
was asked (¶411; the results record is complete and was written first).
**The 40 ps warm-up destroyed the Michaelis pose**: the C3 carboxylate swung
onto both metals (O3x 7.054 -> 2.17 Å on Zn1, O4x 4.617 -> 2.06 on Zn2),
Asp185 OD1 collapsed 5.808 -> 2.08 Å onto Zn1. (**The carbonyl did NOT leave** -
¶418 retracts that: `coordination_shell` reports one donor per residue, O3x
became mer's nearest at 2.173 Å and hid O2x, which measures **2.851 Å** in
that frame against 2.859 at setup.)
Everything inside the restrained set held to 0.07 Å. **¶412: RE-RUN minimisation-only as job 34729972**, `gentle: false` stated in
the section and gated, finished 13:32:20 AEST in **112.2 s = 1.9 min**, Slurm
**`completed`** (the `STAGE_PRODUCTS` fix in the same change is why). **The
carbonyl stayed**: Zn1-O2x 2.89 Å against 2.859 at setup, every restrained
contact within 0.15 Å. **But the minimisation alone still put the C3
carboxylate on Zn2** - O4x 4.617 -> **2.00 Å**, which the 40 ps then barely
changed (2.06), so that artefact is the force field's minimum and not the
dynamics; Asp185 OD1 went 5.808 -> 2.68. The arm's structure is
`md_dmmin_results/frag-minimized.pdb` (`results.minimized`), and
`results.gentle` is now ABSENT, so nothing points at the rotated warm-up frame. It ran
within 34 s of submission at 16 cores / 32 G / 1 h. **NOT minimisation
only** - `skip_npt` and `skip_nvt` skip the production phases, but `gentle: True`
is INHERITED from `md.inputs` and `md.py` runs `Gentle_warm_up_MD` on that key
alone, so the run is minimisation **+ 40 ps of restrained MD** graded
1 -> 10 -> 300 K (¶410 addendum; site.yaml's "minimisation ONLY" comment is
withdrawn as a description of what executes). Eight coordination restraints at
500 kcal/mol/Å² from `coordination_redetect`, both zinc spheres, present in every
warm-up cycle. **STEP 5 IS SUBMITTED: `dmeq`, job 34740701**, queued 16:19 AEST 2026-12-15 on one H100 (gpu_cuda, 4 CPU, 32G, 3 h), mirroring `relax10` key for key - `gentle: false`, NPT then **10 ns** NVT, `nvt_timestep` 0.002, `traj_frequency` 1000, CUDA/mixed - from `frag-minimized.pdb` (47,997 atoms); gate passed with 7 `equals` checks and 18 resolved keys (¶417). **The one difference between the arms is the restraint scheme**: `relax10` has `coordination_redetect: false` + six explicit restraints, `dmeq` has detection + none. Three of the six cannot transfer (they hold Lys226 and Asp92 where a *missing* Zn2 leaves them). ¶416 proposed the attack-distance restraint `[C:2:O01, C:1:C4x, 3.47]` because the minimisation opened it **3.481 -> 4.032 Å** unrestrained, and **the user declined it 2026-12-15 ("leave as is")**, so this arm enters QM/MM from a reactant whose attack distance was free while the WT's was held. **AND THE COMPARISON IS BLOCKED ON A WILD-TYPE DEBT, NOT A MUTANT ONE:** ¶409's waterless decision leaves no matched WT baseline, because every surface carrying the acid route is 132 atoms (`ringopen_d`, its 22.978 kcal/mol def2-SVP column, `ringopen_e`) and the waterless ones that exist do not carry it. The missing control is **`ringopen_d` re-run on the 129-atom region, ~6 h**, and it is now the long pole of the whole comparison. **STEP 5 HAS RUN AND FAILED THE GATE (¶418): `dmeq`, job 34740701, `[DONE]` 16 Dec 01:12:57 AEST in 40.2 min** of a 3 h wall, every product written. **The reactant is gone: `O01-C4x` is 4.633 Å** (3.481 at setup, 4.032 after minimisation, 4.588 after the warm-up) where the WT's `relax10` held it at **3.47 by restraint** and every WT barrier starts from ~3.48 - and the crystal-pose node puts the hydroxide's reach at 4.702 Å, where it *"cannot attack"*. **`coordination_redetect` entrenched `dmmin`'s artefacts**: it restrained Asp185 OD1 at 2.68 and mer O4x at 2.00 for all 10 ns, mcube warned on both (D120), and both carboxylates rotated their second oxygen on - Asp185 **OD2 2.041**, mer **O3x 2.021 on Zn1**, so the C3 carboxylate now **bridges both metals**, which neither 7UHI nor 5B15 shows. Zn1-Zn2 recovered to 4.113; Zn2-N1x is 4.767 against the canonical 2.33-2.67, so the leaving nitrogen never arrived. **Convergence: CA RMSD last-four deciles 1.36/1.42/1.56/1.50, spread 0.20 with the two highest LAST**, against `relax10`'s 1.41/1.38/1.38/1.40 spread 0.03 - the `asppull3` failure mode (¶228). Temperature drift +0.076 (relax10 +0.094) and **box volume drift -0.055 nm³** are both healthy, so ASH's "NPT may not be properly converged" is the cycle-count warning ¶231 distinguished from the measurement. So the run fails item 3's own RMSD criterion and the broken item 2 band never came into it. **REDONE AS `dmeq2`, job 34827830**, queued 2026-12-17 on the user's instruction *"restrain and redo step 5 - didn't we restrain the ligand for wt anyway?"* - and yes, `relax10` carries three ligand restraints, so this is the protocol rather than an extension of it (¶419). Two changes: **`coordination_redetect: false`** with both zinc spheres written at ¶383's crystal distances, because detection re-reads its input and that is what entrenched `dmmin`'s artefacts; and it starts from **`preprocess_results/finalsystem.pdb`, not `frag-minimized.pdb`**, because a restraint cannot undo a contact that has already formed - it holds it - so the restraints must exist at the first minimisation, making steps 4 and 5 one `md` run (which is what `relax10` is). Ten restraints, gate passed with 11 selectors resolved. **It landed 2026-12-17 (39.1 min) and ¶421 reads it: the ligand held and the attack distance held to 0.015 A** - O01-C4x 3.496 against 3.481 at setup, where `dmeq` gave 4.633 - and every restrained pair is within 0.09 A of its target. The C3 carboxylate still arrives on Zn2 (O4x 2.034) but no longer bridges both metals, and it has found **Ser186 OG at 2.718 A**, against 6.851 in the transferred pose and 2.72 in the pose-derived table - an argument run through the one thing that node calls measured, Ser186's position (its 1.847 Zn-carboxylate figure is flagged *inherited*, so 2.034 is not crystal agreement; experiment gives 2.65 and 2.23). **Zn1 broke anyway**, on pairs nothing held: Asp185 bidentate at 2.080/2.389 from 5.81 at setup, Ser186's backbone carbonyl at 2.166, and Zn1-Zn2 out to 4.749 from 3.234 - a six-coordinate Zn1 in a pocket it did not start in. Two restraint sets and two starting structures have now done this, and no restraint list fixes it without restraining atoms that are not coordinated, so this is the hard rule arriving as a measurement. Convergence is better but not settled: last-four spread 0.08 (`dmeq` 0.20, `relax10` 0.03), and the NPT box volume was still drifting -1.935 nm³ when the 10 cycles ran out. **¶422 then read the WT chain off site.yaml and submitted the matched next step, `dmqm`, job 34828535** - the counterpart of the WT's `michrk`/`*qmreg_michrks` surface (129 QM atoms, +2) at 136 QM atoms and +3, from `dmeq2`'s last frame. `skip_equilibrate: false`, `skip_optimize: true`, `time: 50`, `resume: true`, `rigid_water: false` are `michrk`'s values exactly; `temp`, `timestep`, `actradius` and `actregion_origin` are inherited from a `qmmm` block `dm-config.py` copied from the WT's, so they match by construction. Nothing is restrained, which is the standing rule for QM/MM. ¶385's region is now the anchor `*qmreg_dm` rather than prose, and `region_charge.py` re-run **on the frame the job will read** returns 184 atoms and **+3**, identical to ¶385, every residue justified. **¶421 called Asp185 a blocker and that was half right:** it is in neither arm's region, so leaving it out is the match, and adding it here alone would change the region as well as the mutations (¶323). Since QM/MM takes no restraints, this run IS the test of whether the QM zinc leaves the Asp185 that two MM restraint sets could not keep off it - and if it does not, the frame is the problem and ¶385's region is the next question, in that order. **Rate, measured 2026-12-17 17:30:** step 678 after 17 min 50 s, xTB 1.30 s of a 1.53 s step, so ~1.45 s/step and **50 000 steps ≈ 20-22 h against a 24 h wall** - it should land early afternoon of the 18th with a few hours' margin, and `resume: true` means a wall timeout resumes from the state file rather than losing the batch. The job's `.err` also carries **`16 CPUs allocated but qmmm uses about 8; the rest is wasted`** - `dmqm`'s `submit.cores` copied run.slurm's header; use **8** for the next batch and for the matched WT batches. Targets are this arm's own (`O2x` 2.86, `O1x` 4.01); only the attack distance takes the WT's **3.47**. Zn1-Zn2 left free and watched. **¶419 proposed six mcube changes and ¶420 built three of them** (987 tests pass): `restrained_pair_report`, which measures every restrained pair by name in both structures outside the per-residue census that made ¶411 wrong; `md` recording `rmsd_deciles` and `rmsd_spread_last4` with a `require.producer` gate that reads them, the one check in a `require:` block that reads an outcome rather than a configuration; and residue NAMES printed beside numbers in `convergence` so a shifted frame is visible. The user declined the other three: hardening the coordination warning into a refusal (it fired correctly three times and was not read - *"warnings are fine, you should be reading those"*), metal-metal reporting (*"project specific... measure yourself"*) and a `monitor:` block on `md`. The proposals' common root is that mcube gates configuration thoroughly and outcomes barely: every gate passed on `dmmin` and on `dmeq` while the structure they handed along became unusable. **¶423 READS THE OUTCOME, AND IT IS A SPLIT RESULT: THE QUESTION IS ANSWERED, THE RUN IS NOT FINISHED.** Job 34828535 ran **8896 of 50 000 steps - 8.9 ps of 50 - and exited with ASH code 1 after 239.1 min of its 24 h wall**, not on the wall: xTB's SCC iterator did not converge at step 8896, the one retry failed the same way, and `QM_MM_lastframe.pdb` was never written. 8896 of 8896 QM calls before it succeeded, so it is one bad frame rather than a sick run. **¶422's question is answered in the favourable direction: QM/MM took Zn1 off Asp185 inside the first picosecond and kept it off** - 2.080/2.389 bidentate in `dmeq2`'s MM frame, never inside 4.00 A across all eight saved frames; Ser186's backbone carbonyl went the same way, 2.166 to 3.3-5.2. Both were MM artefacts, both were released with no restraint, no region change and no new starting structure, so the frame was good enough and Asp185's absence from `*qmreg_dm` is not a blocker. What the zinc took instead is the chemistry: **Zn1 ends five-coordinate** - His88, His164, the bridging hydroxide, `O2x`, and **`O1x` in from 4.045 to inside 2.4 A for the whole 8 ps** - the hydroxide bridges at 1.7-2.1 A either side against MM's 2.16/2.61, Zn1-Zn2 closes from 4.749 to **3.6-3.9** (setup 3.234), Asp92 arrives on Zn2 by 4 ps and holds, and **the attack distance holds at 3.0-3.3 A unrestrained** against the restrained MM frame's 3.496. **The failure is electronic, not structural:** `HL-Gap 0.116 eV`, HOMO occupancy 1.7851 / LUMO 0.1718 - near-degenerate on a closed-shell `--uhf 0` calculation with nothing to smear it at `--etemp 300` - while the geometry at that step is ordinary (Zn1-Zn2 4.009, attack 3.022, `O01-H03` 1.017 so still a hydroxide, `C4x-N1x` 1.316 so the beta-lactam is intact). **The WT's `michrk` passed the identical xTB flags** (`--gfn 2 --uhf 0 --iterations 500 --etemp 300 --acc 0.1`) at 124 atoms and +2, so raising `--etemp` is available but is a method change the reference surface does not have, and would have to apply to both arms or neither (¶323). The run was also **nowhere near equilibrated** - the QM energy fell monotonically -215.923 to -217.425 Eh, about 940 kcal/mol, still falling ~0.1 Eh per 1000 steps at the end - so 8.9 ps is the relaxation, not a sample. **What is available: `OpenMM_MD_state.xml` holds `stepCount="8000", time="8.000"`**, written at the last trajectory save and not at the failing step, so `resume: true` restarts from 8.0 ps with fresh Langevin noise and 896 steps of margin - 42 ps remaining, about 18.7 h at the measured 1.61 s/step, inside the wall, and changing no method. **`submit.cores` is now 8, not 16** (user, 2026-12-18), as mcube's own `.err` said - and **¶424 resubmitted it as-is on the user's instruction, job 34879592**, no method change: gate rc=0 with the same ten `equals`, `[INFO] QM atoms: 136`, and `Resuming from OpenMM_MD_state.xml: 8.000 ps already run ... Velocities are restored; the thermostat's random stream is not`, so it has 896 steps of divergence before the geometry that killed it. **The core change is not free:** `thread_policy` gives `qmmm` `OMP_NUM_THREADS = cpus // 2`, so 16 cores meant 8 threads at **1.61 s/step** and 8 cores means 4 threads at **1.87 s/step** - about 18% slower, 42 ps in **21.8 h against the 24 h wall** instead of ~19. The `[WARNING]` fires on `cpus > USEFUL_CPUS[stage] * 1.5` with `USEFUL_CPUS['qmmm'] = 8`, a figure read off `seff` for *allocated* CPUs, and xTB runs `--parallel 4` either way - so the second 8 CPUs were buying BLAS threads that CPU efficiency does not credit. Early sample (26 steps), so confirm it; but if a further batch is needed, ask for 16 and re-derive `USEFUL_CPUS['qmmm']` from step rate. **¶425: IT FAILED AGAIN AT 19.0 ps, AND THE CAUSE IS NOW LEGIBLE.** 11047 steps in 473 min, then `ValueError: could not convert string to float: '************'` in `xtbpcgradientgrab` - a point-charge gradient overflow, because water `D:3029`'s H1 ended **0.033 A from `A:211:HE1`**, and a TIP3P hydrogen has no LJ radius to stop it entering a QM nucleus. The crash is the symptom. In the eleven frames before it **the two zincs fuse**: Zn1-Zn2 4.06 -> **2.26-2.31 A** over 13-15 ps, while Zn1 is stripped of His88 (2.02->6.64), His164 (2.10->6.03) and the bridging hydroxide (1.99->4.05), and the attack distance follows it out 3.35 -> 5.94. Zn2's own sphere never moves (His226 2.24, Asp92 2.16), so it is Zn1 migrating onto Zn2. **An MM water reached Zn1 first** - `D:3029` O 3.93 -> 3.08 by 11 ps, 2.64 by 13 ps, inside 2.8 A thereafter - filling the sixth site ¶423 found open, classically, on a QM metal; the arrival precedes the collapse by ~2 ps, which is suggestive and not decisive at 1 ps frames. The electronics track it: xTB cost **1.59 -> 3.06 s/step**, final **HL-Gap 0.0643 eV** (batch 1 stopped at 0.116), and the QM energy fell smoothly -217.259 -> **-219.023 Eh**, so the fusion is downhill in GFN2. **¶423's *"one bad frame, not a sick run"* is corrected** - the two gaps are one process at two points, and the run was sick from early. What ¶423 established stands, because it rests on pre-collapse frames: Asp185 and Ser186's carbonyl released in the first picosecond and never back (Asp185 9.63 A by 19 ps), attack distance 3.0-3.5 A unrestrained through 11 ps. **The usable window of this surface is about the first 11 ps.** Another resume is NOT available: the state file is at `stepCount="19000"`, a fused-zinc geometry. The WT has no matched precedent and needs no re-check - `michrk` is 124 atoms, +2, **one** Zn, so nothing there could fuse. Three repairs, each costing something: a Zn1-Zn2 restraint breaks the rule that QM/MM takes no restraints; putting `D:3029` in the QM region follows the hard rule that a coordinating atom is QM but changes region and mutations at once (¶323) and does nothing if GFN2 is the cause; accepting the ~11 ps window changes no method and only shortens the sample. The test that separates the first two is a few-ps run from a pre-collapse frame with that water in QM - if the zincs still fuse, GFN2 is the cause. **¶426 audited the setup and ¶427 found the real fault, which is mine.** The audit excludes the obvious errors - all four coordinating histidines are HID with a bare NE2, Asp92 is the carboxylate, the charge re-derives as +3, the metal positions and assignment are crystallographic, and the fusion reproduces in `xtb_.xyz` at **2.264** (Zn1-His88 6.618, attack 5.737), a different file from a different code path. It also notes architecture rather than error: **Zn1 has two protein ligands, not three**, because Arg90 is the R of B3-RQK sitting where canonical B3 has its middle Zn1 histidine, guanidinium **3.81 A** from Zn1. **But `dmqm` was never QM/MM equilibrated, and `michrk` was**: `michrk` starts from `protdft/qmmm_michqm/QM_MM_lastframe.pdb`, 50 ps of prior QM/MM, while `dmqm` starts from an MM NVT last frame whose zinc had only ever been a 12-6 sphere. ¶422's *"key for key against `michrk`"* matched the protocol keys and missed `pdb_file`, the one that decides this, and `skip_equilibrate: false` is not an equilibration - `qmmm.py` says *"MD is the equilibrate step"*, so setting it false only means run the MD. **This retires ¶425's energy argument for GFN2:** a monotone 1,950 kcal/mol fall that never plateaus is relaxation out of an MM geometry, not a method preferring a short Zn-Zn. ¶426's MM-vs-QM/MM disagreement is **withdrawn** (user: *"QM/MM will always be more accurate than MM - the disagreement means nothing"*) - MM is already refused for coordination, so it is not a comparator; the comparator for 2.26 is the crystal, 3.234 here and 3.4-3.9 across di-Zn B3, and 2.26 is shorter than zinc metal's nearest-neighbour distance. Still unexplained: the 0.064 eV gap and the doubling xTB cost. **The gap to fill is a mutant counterpart of `michqm`** - a first QM/MM run whose only job is to produce a structure, which ¶207 does not forbid because a structure is not an energy - and the open design question is its region and charge, since the second zinc cannot be made MM without a 12-6 metal in the coordination sphere. **¶428 answers the user's process question, and the answer is that the arm is step one of three.** mcube's README states the pipeline as `preprocess -> md -> qmmm -> sp`, and the geomopt lives inside `qmmm`: `qmmm.py:1180` runs it when `skip_optimize` is false, starting from `QM_MM_lastframe.pdb` *"if there is one"* - so 50 ps then a geomopt is one stage in that order by design. The WT **product** arm is built that way (`prodqm` 50 ps -> `prodopt`, whose `pdb_file` is `qmmm_prodqm/lastframe.pdb`), but the **michaelis** arm is not: `michqm`, `michrk` and `dmqm` all run `skip_optimize: true`, no optimisation section reads any of their output, and **none of the 47 `sp` sections reads a michaelis-arm QM/MM product**. So the chain ¶417's instruction named exists in this config and was never built for the arm the matched comparison runs on, on either side. `dmqm`'s own comment is the mechanism: *"MD only, as michqm and michrk both ran"* justifies the truncation by a precedent that is itself truncated, so precedent-matching makes an incomplete chain self-propagating - ¶422's "key for key" one step earlier. **mcube gates the chain backwards only:** `require.producer` refuses when an upstream section has no `results` (`sections.py:219`), but nothing names an arm as an ordered list of sections, so "the full mcube pipeline" has no referent the tool can check. Two repairs proposed, neither compute: add `require.producer` to every section whose `pdb_file` is another section's output (free, existing mechanism, unused on this arm), and a `chains:` block with a `mcube chain` gate printing each step RUN / NOT RUN (needs writing and testing first). **¶429 drops both proposals on the user's instruction** (*"unnecessary fixes for a human that can just read the config - focus on the task at hand - matched control"*) **and corrects ¶428's framing with the thing that matters for the control.** Grepping consumers shows **every 50 ps QM/MM MD leg terminates**: `michrk`'s only reference is its FIRST frame, as `michrkpost`'s topology, and `aspqm2`, `poseqm`, `pose2qm` and `dmqm` have no consumers at all. The WT's barrier comes from a different route entirely - `md_relax10` (MM) -> `aspxtb` geomopt -> `aspxtb8` geomopt -> `attack` scan -> `attackmin` geomopt -> `attackmin_w` geomopt -> `ringopen_d` scan -> `dbar01/02/03` DFT single points, which is where the 22.978 kcal/mol column sits. So the two steps are not missing from the end of `dmqm`; **they were never on that leg**, and finishing `dmqm` perfectly would still leave the mutant with no barrier. The mutant arm has four sections (`dmmin`, `dmeq`, `dmeq2`, `dmqm`) and **none of the barrier route**. **¶427's equilibration objection does not reach that route:** `aspxtb` starts from `md_relax10_results/NVTtrajectory_lastframe.pdb` - an MM frame - with `skip_equilibrate: true`, `skip_optimize: false`, `actradius: 0`, `opt_maxiter: 300`, nothing restrained, so the WT's barrier route has no QM/MM equilibration before it either, and a mutant geomopt from `dmeq2`'s last frame is the match rather than a shortcut. `actradius: 0` also removes ¶425's crash mode outright, since everything outside the QM region is frozen and water `D:3029` cannot reach `A:211:HE1`. **Proposed, not done: `dmxtb`**, `aspxtb`'s counterpart - `*qmreg_dm` at charge 3, every other key `aspxtb`'s, 8 cores / 16G / 24 h. **The open question is the region:** `aspxtb` has no Ser186 while `*qmreg_dm` does, and the WT route grows to `*qmreg_michrks_w` (132) by `ringopen_d`, so the mutant route either holds `*qmreg_dm` throughout or mirrors each WT step's own region. **The user held one region (¶430): `*qmreg_dm` for the whole mutant route, and `dmxtb` is written** - `aspxtb`'s counterpart, a QM/MM geometry optimisation (`skip_equilibrate: true`, `skip_optimize: false`, `actradius: 0`, `opt_maxiter: 300`, nothing restrained, 8 cores / 16G / 24 h) from `dmeq2`'s last frame. **The match is machine-checked, not asserted:** `require.same_as: {section: aspxtb, except: [pdb_file, qm_residues, charge]}`, and `sections.py` refuses to write the section if any undeclared key differs - verified locally at **8 keys compared, 3 differ, and those 3 are exactly the `except` list**. ¶422's "key for key" was that claim made by hand, and it missed `pdb_file`. **What the run settles:** with everything outside the QM region frozen, the ¶425 point-charge overflow cannot recur, so if Zn1 still migrates onto Zn2 under a static optimisation with no thermal energy and no mobile solvent, the cause is the QM description of the two-metal site rather than the MM frame or an MM water; if it does not, the fusion was a dynamics-and-embedding effect and ¶425's ~11 ps window is what `dmqm` was worth. ¶427's equilibration gap is untouched and simply does not reach this leg. **SUBMITTED: job 34949545**, 2026-12-21, after pulling Bunya forward `049a16d..60569d2`; gate rc=0 with the `same_as` line reading **8 keys compared, 3 differ: charge, pdb_file, qm_residues** against an `except` list of exactly those three, four `equals` holding STATED, restraints unset, and the structure at 47,997 atoms. `sbatch -J dmxtb -p general --cpus-per-task=8 --mem=16G -t 24:00:00`. **Pre-registered reading:** convergence inside 300 steps, step cost, and **Zn1-Zn2** against crystal 3.234 and `dmeq2`'s 4.749 - staying near 3-4 A means ¶425's fusion was dynamics-and-embedding and `dmqm`'s ~11 ps window is what that leg was worth; closing to ~2.3 A again with no thermal energy and no mobile solvent puts the cause in GFN2's description of the two-metal site, which would need settling before the route can carry a barrier. Geometric either way: this is a minimum, not a barrier. **STEP 6 HAS RUN AND CONVERGED (¶431): `dmxtb`, job 34949545, `[DONE] qmmm_dmxtb` 12:35:26 AEST 2026-12-21, `Converged! =D` at step 159 of 300 in 501.7 s - 3.1 s per QM/MM evaluation, so ¶20's 60-70 s is an 8 A active-region figure and does not apply at `actradius: 0`.** The mutant now has a converged QM/MM minimum, which only the WT had before. **Zn1-Zn2 = 4.051 A: the metals do not fuse**, Zn1 keeps His88 (2.04) and His164 (2.14), so ¶425's fusion was dynamics-and-embedding and **the route does not need a different QM level** - though 4.051 sits at the top edge of the pre-registered band and is 0.82 A longer than the 3.234 A crystal, having moved 0.70 A toward it from `dmeq2`'s 4.749. **The engineered site is real:** His93 (2.17), His226 (2.27) and Asp92 (2.23/2.36) are Zn2's own ligands, the hydroxide **bridges** (1.98 / 2.12) where the WT's is terminal at 1.77, and meropenem is held by three oxygens across two metals - O2x on Zn1 (2.24, as the WT's 2.28), O1x onto Zn1 at 2.43 from the WT's 4.18, and the C3-carboxylate O4x on Zn2 at 2.19. **The attack distance is 3.246 against the WT's 3.673**, 0.43 A closer, which is suggestive and is not a barrier. Two asymmetries the comparison carries, both accepted: Ser186 is in this arm's region and not the WT's, and the WT's minimum has two MM waters inside 2.8 A of its QM zinc where this one has none - **which is a property of the two MM frames, not of these optimisations**, because `active_atoms_used` equals the QM region exactly in both (124 = 124 WT, 136 = 136 mutant, the extra 12 being Ser186) so `actradius: 0` froze every MM water in place. The two QM/MM totals may **not** be subtracted (¶207: different region, charge and atom count). **`dmxtb8` is next and is not submitted**; ¶409's `ringopen_d` re-run on the 129-atom region is still the long pole, and ¶427's equilibration gap on the MD leg is untouched. **¶409's DEBT IS NOW IN FLIGHT, ON THE USER'S CHOICE BETWEEN THE TWO (¶432): *"ringopen_d first"*.** `ringopen_d129` is written and **running as job 34954374** - `ringopen_d`'s 96-point C4x-N1x x O01-H03 grid with `D:2550` out of the QM region, 8 cores / 32G / 24 h, ¶409's ~6 h estimate unchanged. **¶409 called it "one key changed" and that undercounts by one:** changing `qm_residues` alone would leave point 0 at a minimum of the 132-atom surface, which ¶336 already settled in the other direction when it moved `ringopen` off `attackmin9` - *"it makes point 0 a different structure from the minimum it names"* - so `pdb_file` moves too, to `attackmin`'s geometry, which is already the 129-atom free minimum and `attackmin_w`'s own producer, **so there is no extra job to pay for**. `ringopen_h` declares exactly these two keys against `ringopen` to ADD the water; this section inverts the same two. Gate rc=0: **13 keys compared, 2 differ, both declared**, 13 selectors all resolved (`[D:2550:H1, C:1:N1x]` included, so the monitor still finds the water now that it is MM), all 13 resolved keys STATED and none inherited, structure 47,979 atoms - and `same_as` read `ringopen_d` **from config.yaml**, the section as the 132-atom run actually wrote it, which is stronger than the site template `dmxtb` had to use. **Its maxima are comparable with the mutant's 136-atom counterpart and with `ringopen`/`ringopen_i`, and NOT with `ringopen_d`'s own 132-atom maxima or the 22.978 def2-SVP column** (¶207). What the pair gives is the size of the water's contribution, which is ¶409's *"should move the barrier little"* under test rather than assumed. **Pre-registered:** all 96 points inside 24 h; whether the acid route still clears the anionic route's 48-60 kcal/mol at 129 atoms, because if it does not there is no baseline and the waterless decision cost more than a number; the `[C:2:H03, C:1:N1x]` arrival; and the now-MM water row. **IT RETURNED AND ¶409's PREDICTION IS FALSIFIED (¶433): job 34954374, `[DONE]` 22:43:47 AEST 2026-12-21, 495 min (8.25 h against ¶409's ~6 h), all 96 points, 0 unconverged against `ringopen_d`'s 3.** Not a small shift - **the proton transfer does not happen at any of 96 points.** H03 is bonded to N1x at **70 of 96** points on the 132-atom surface (min 1.004 A) and at **0 of 96** on the 129 (min 2.146 A), and it does not divert to O4x or O3x either, so ¶380's relay is not the alternative - it goes nowhere. Down the i1=0 column the two agree within ~3 kcal/mol for three rows and part at i2=3, where 132 crosses (H03-N1x 2.564 -> **1.130**, 20.6 then falling to 6.0) and 129 does not (2.357 -> 2.260, climbing to ~32 and sitting there for four rows). **So 32.9 must NOT be quoted as a waterless acid barrier**: no transfer occurs at that point or anywhere, so it is the cost of stretching O-H with no acceptor reached. **The run validates itself** - row i2=0, proton held on O01, ends at **53.0** against ¶369's 129-atom `ringopen` **53.03**, same number to 0.03 - so the region is fine and the divergence is specific to the transfer. **What changed is the water's treatment, not its position:** O(wat)-N1x is **3.098 vs 3.043** between the runs, and at the transfer the new N-H donates a **2.16 A** H-bond to the water's oxygen. ¶404's measurement stands and ¶409's inference does not - **a water can be a necessary acceptor without ever being a donor**, and ¶354 had put `D:2550` in as a candidate *donor* while ¶409 removed it on a measurement about the *metal* spheres, where it was never a ligand. New node: [[the-acid-proton-transfer-needs-the-water-in-the-qm-region]]. **¶409's waterless decision cannot stand as written**, because on the waterless region the claimed mechanism has no surface on the WT side, and the 22.978 def2-SVP column is still 132 atoms, so the mutant still has nothing legal to read against (¶207). Three branches, none chosen: **(a)** water back on both arms - WT untouched, mutant region becomes 139 atoms at +3 and `dmxtb` is redone, which ¶431 timed at **8.4 min**, so nearly free, at the cost of abandoning "waterless"; **(b)** stay waterless and accept no acid route on either arm, so the comparison becomes anionic-against-anionic; **(c)** ask whether the mutant needs a relay at all, since it restores Zn2 - though ¶431 measured Zn2-N1x at **3.83 A** against the canonical 2.33-2.67, so it has not arrived - in which case the arms differ in route and not only in barrier. **Pre-registered for (a):** ask whether the mutant's 139-atom surface transfers at all BEFORE comparing any barrier, because a barrier off a surface where the transfer never happens is not a barrier. Nothing submitted on any branch. **¶434 WITHDRAWS BRANCH (a) AS A RECOMMENDATION, on the user's question *"why are you using a water instead of catalytic hydroxide?"* - and the answer is that the hydroxide IS the donor.** `C:2` is `OH`, the nucleophile, and `ringopen_d` drives `[C:2:O01, C:2:H03]`, ¶394's *"nucleophile-derived hydroxyl's own proton"*; `D:2550` is a separate bulk water and is not the donor on this surface. **But it is in the region by inheritance and nobody ever justified it for this route.** ¶354 built `*qmreg_michrks_w` as *"the candidate proton donor for the leaving nitrogen"* for `ringopen_h`, which drives the WATER's proton, because *"MM cannot break an O-H bond"*; `ringopen_d` changed the donor and kept the region, because its `same_as` excepts only `[atoms2, end2, points2, monitor]` and **not `qm_residues`**, so the gate *enforced* it. **¶428/¶429's pattern a third time, now about region rather than stage:** `same_as` can ask whether a key differs from its reference, never whether it should - the limit of the check, recorded beside ¶430's praise of it. So the question is not water-in-or-out but **what accepts the proton in flight and whether one explicit water represents it** - and ¶398 already had DFT disagreeing about this step's shape, putting the maximum at the in-flight proton (i2=2, **22.978**) with the arrived structure **10.366 below**, so a GFN2-only "needs a QM water" may be a GFN2 deficiency. **What cannot settle it:** def2-SVP single points on the 129 geometries, since none has the proton arrived (¶206 rule 3) - the trap that would most look like progress. No protein group is a candidate either: Asp92 OD2-H03 recedes 5.106 -> 6.709 down the 129 column. **The cheap test that separates path from product:** one geomopt, re-minimising the 132 surface's transferred geometry (`scan_03_00.pdb`, H03 1.130 on N1x) under the 129 region - proton stays, only the barrier region needs the water and ¶398's disagreement is the thing to chase; proton falls back to O01, the acid product itself needs the acceptor and it must be justified rather than inherited. ¶431 timed this class at **8.4 min**. Not submitted.
project's first timing for minimisation + warm-up, which ¶338 could only bound. It was
held until now per the user's standing choice that the
mutant arm runs strictly after the WT arm, one thing in flight. ¶382 held this arm on a
decision the user had in fact already taken on 2026-12-02, and on a numbering
question that was never open.

**The mutant crystal is already in OUR numbering.** Read number against number
against `relax10_nowat.pdb`: **257 of 259 residue types identical at shift 0**,
and the two that differ are the mutations, ours **93 GLN->HIS** and ours **226
LYS->HIS**. Next-best shift is -8 at 28/259. The mutant simply lacks residues
1-15 and 275. ¶382 compared the first residue of each file - WT 1 ALA against DM
16 SER - and read that as an unknown correspondence; **retracted**.

**So the +15 is the shift AWAY from our numbering that mcube's gate forces**, not
one that had to be found. `build-mutant.py` renumbers 1..N and records the map in
the structure as `REMARK   1 OFFSET A 15`; `dm-config.py` reads those lines and
shifts the config. In the FILE: our His88 is **73**, Asp92 **77**, His93 **78**,
His164 **149**, Ser186 **171**, His226 **211**. **Anything written against this
arm needs that shift, and the structure's REMARK lines are the only place it may
come from.**

Fixed 2026-12-07, each step checked rather than asserted:

    structure   `CSR/CSR_dm/dmcsr_mich_metal.pdb` is now 316660 bytes, **md5
                6a584f60b6829384a0aff151db8f9ed5**, byte-identical to the local
                copy (315484 / `f2b72a14` before the CONECT records below): chain A 1..259, 3988 atoms, no duplicate atom names,
                standard atom-name columns, LF. It was repaired in place by a
                script first proved against a byte-exact reconstruction of the
                stale file; that file (`fb0de589`, the pre-renumber build) is
                kept at `cc_out/dm_prefix.bak`
    config      `residue_variants.A` shifted to 38/73/78/97/135/149/211. `diff`
                against the backup changes **exactly those seven lines**, and
                the set matches the structure's own histidine census read atom
                by atom - two independent routes, same seven
    duplicates  43 atoms across Arg82 and Arg120, resolved by the crystal's
                occupancies (Arg81 A **0.83**/B 0.17 -> A; Arg119 A 0.45/B
                **0.55** -> B). Higher occupancy both times, so the tie-break
                never ran. Tips 5.14 and 5.67 Å apart, so it is a real choice
    bonds       **the renumbering gate was hiding a second failure.** Past it,
                `preprocess` stopped on `the set of atoms matches MER, but the
                residue has no bonds between its atoms`: OpenMM builds a
                non-standard residue's bonds from **CONECT**, not from the
                ligand XML, and `build-mutant.py` wrote none. The WT input's 53
                records are carried across with the serials remapped - the same
                bonds between the same atoms, not re-derived. Input now 316660
                bytes, **md5 6a584f60b6829384a0aff151db8f9ed5**, and `dm_pre`
                resubmitted. **Only checked as far as `preprocess` has got**
    three bugs  `dm-config.py`'s `read_offsets` called `os.path.exists` with no
                `import os`, so the selector shift could never have run;
                `pdb_line` left-justified every atom name and wrote CRLF; and
                nothing wrote CONECT for the transferred chain (`carry_conect`
                now does, and refuses a donor without them)

**The site the repaired input holds**, measured on it: Zn1 His88 NE2 2.199 /
His164 NE2 2.097 / OH O01 2.237; Zn2 **Asp92 OD2 1.916** / His93 NE2 2.231 /
His226 NE2 2.338 / OH O01 2.653; **Zn1-Zn2 3.234 Å**. The two substituted
residues build the second site and the hydroxide bridges both metals. Two
consequences: ¶214's WT caveat about `coordination_redetect` restraining Asp92
must **not** be carried across - here that restraint describes the crystal - and
this is the arm that tests ¶381's prediction from the other side, since ¶381
measured the WT zinc retreating **0.93 Å from the leaving nitrogen** with nothing
to stabilise the charge.

**The QM-region charge is DERIVED: +3 (¶385, 2026-12-07).** `region_charge.py`
run in place on `preprocess_results/finalsystem.pdb`, Bunya's copy byte-identical
to the committed one (sha256 `7d22c071...d0b4`). **The control passed first:** the
WT region returns **+2**, the `charge: 2` every WT section declares. The number
belongs to a REGION, so quote them together:

    (a) the WT region's counterpart - USE THIS, charge **+3**
        file numbering  B:1 B:2 A:73 A:75 A:77 A:78 A:149 A:171 A:210 A:211 C:1 C:2
        ours            Zn1 Zn2 His88 Arg90 Asp92 His93 His164 Ser186 Asn225
                        His226 mer OH
        184 whole-residue atoms -> **136 QM atoms** after the CA-CB cut
    (b) the region `preprocess` DETECTED at the 3.0 Å cutoff, charge **+2**
        B:1 B:2 A:73 A:77 A:78 A:149 A:211 C:1 C:2 - 135 atoms -> **105 QM
        atoms**, exactly what the gate run printed

**Use (a).** (b) is the RESTRAINT set the 3 Å rule produces, not a QM region, and
it drops Arg90/Ser186/Asn225 which the WT region carries - so it would change the
region as well as the mutations (¶323). The arithmetic is validated on the WT:
171 - 7x6 backbone = **129**, exactly the `QM atoms: 129` every WT `sp` log
prints, so the whole-residue total IS the region's charge.

**Decomposition, confirming ¶366 term by term:** +2 (WT) +2 (Zn2) -1 (Lys226 ->
His226, the ammonium goes) +0 (Gln93 -> His93, both neutral) = **+3**.

**Asymmetry stated, not hidden:** (a) is not a strict counterpart - the WT region
has no residue 93 at all, the mutant's must have His93 because it is a Zn2 ligand
at 2.231 Å. Absolute energies were never comparable across the arms and still are
not; **a barrier WITHIN each arm is**, since `same_as` holds the region constant
inside an arm. Every cross-arm number must be a difference of differences.

**Not written into any section**, because no mutant QM section exists yet -
`dmmin` is an `md` stage and takes no charge (it is written to
`CSR_dm/config.yaml` as `md_dmmin` since ¶410, carrying no charge key). The arm also still has to pass the
equilibration gate (§4 item 3), which has never been passed for a two-metal site
and is this arm's real risk now that the charge is not.

### The blind-prediction protocol (¶178)

The kinetics exist and are withheld. Therefore: the computed barrier, its level
of theory, its spread over snapshots, and the mechanism's qualitative claims go
into the log **before** the numbers are released, and are **not revised
afterwards**. A barrier that moves once the experiment arrives is a fit.
**Do not ask for the kinetics.** **¶264, 2026-11-14: THE BLIND IS BROKEN for the assistant that read `CSR_Manuscript-v1_old_gary_comments.docx` — a structure-listing filter suppressed kinetic *headers* but printed the table's bare numeric cells, meropenem row included. That file is KINETICS-BEARING: do not open it, and if a task needs its prose, exclude `<w:tbl>` wholesale rather than filtering on keywords. A blind barrier must now come from a session that has not read it; the structures, configs, log and argument map are uncontaminated and carry over.** **¶374, 2026-12-03: THE BLIND PROTOCOL IS DROPPED (the user: "Blind is irrelevant").** A kinetics comparison may be presented as a comparison rather than as a blind prediction, and ¶178/¶264 stay as the record of what was done. **Narrowly:** the standing instruction *"just don't incorporate the kinetics data into your simulation work"* is a separate constraint and is NOT lifted.

**Which constructs they are on — answered by the user 2026-11-06, values still
withheld (¶230).** Asking for a construct name is not asking for a number, and
it was worth asking early because it decides what gets built:

- **Wild type: the truncated form**, which is the form this project already
  models. So the modelled and the measured construct agree and no caveat is
  needed on that axis — this had been the one premise resting on a decision
  rather than a measurement.
- **Mutant: both** the plain double mutant (the Zn2-site restoration) **and
  dmCSR-1 S214D** have kinetics. So the mutant arm can be built from **6NC5**
  as the plain double mutant and still have something to compare against, and
  our own S214D structure is not stranded — it has its own measured partner.
  This removes the awkwardness of ¶219, which disqualified S214D as the mutant
  arm's starting geometry; it is disqualified as a *starting structure* for the
  double-mutant comparison, not as a system worth computing later.
- **The mutant arm runs strictly AFTER the wild-type arm**, not in parallel
  (user's choice): the WT arm goes through QM/MM first. One thing in flight.

---

## 4a. Two radii, and the gate before any QM/MM (¶186)

**They answer different questions and must not share a number.**

| radius | key | question |
| --- | --- | --- |
| **3.0 Å** | `preprocess.inputs.cutoff` | what is close enough to be **affected** by the metal, and so must be held at its crystal distance. Wider than the sphere on purpose: 2.5–3.0 Å is where a non-bond becomes a bond if nothing holds it |
| **2.5 Å** | `postprocess.coordination.cutoff` | what is **bonded** — the coordination number. `LIGAND_MAX`, the longest Zn–O that is still a bond |

At 2.5 Å the site is **four**: two histidines, the hydroxide-derived oxygen,
one water. Asp92 OD2 at 2.80 and the product ligand's O4x/O5x at 2.92/2.94 are
outside it — restrained second-shell contacts, not ligands.

`postprocess.coordination` with no `cutoff` falls back to
`preprocess.inputs.cutoff`, which is now the restraint radius — so **always set
`coordination.cutoff: 2.5` in an analysis section.** `prodpostc` and `wtpostc`
do. `margin: 1.0` still shows everything out to 3.5 Å, which is how the held
contacts stay visible without being counted.

**The gate:**

1. **Four-coordinate at 2.5 Å**, at high occupancy.
2. **Asp92 OD2 near 2.80, not collapsed toward 2.0** — the artefact of ¶173/¶177. **Gate STANDS** (I withdrew it on 2026-11-05 and was wrong; the superposition reproduces 2.71–2.76 Å from three independent atom sets). Judge at **2.76 Å** — **NO: ¶216/¶326 void that number as a wild-type value, and this gate with it.** The artefact it was written against (a collapse toward 2.0 Å) is real and the gate should stay, but judged against 6DQH's **5.14 Å**: a run that lands near 2.76 is now *failing*, not passing. Re-derive the band before using it. Second gate unchanged and still never held: **Lys226 NZ – Asp92 OD within 2.8–3.0 Å**, since that bridge is what holds the carboxylate out and no run has ever held it.
   now restrained, so this tests whether 50 kcal/mol/Å² holds it. **Met by `eq6` at
   500 kcal/mol/Å²** (OD2 2.81, NZ-OD2 2.79), with the caveat in item 3.
3. **Asp92 OD1 near 3.81**, not pivoted in (¶120, ¶130).
4. **Product only: O4x/O5x near 2.9, O2x away** — its 4.75 Å migration onto the
   metal was the turnover of ¶173.
5. Hydrogens clean, `missing` list empty.

**Not a gate: a transient bulk water.** MM cannot be trusted for coordination —
that is why the restraints exist — and water comes and goes. What the MM
occupancy tests is whether the *restrained* contacts held. The coordination
behaviour that counts is QM/MM's.

### The gate was run on 2026-11-03 and BOTH ARMS FAILED (¶191)

| criterion | reactant `wt100c` (100 ns) | product `prod100c` (22.68 ns, NaN'd) |
| --- | --- | --- |
| 1. four-coordinate at 2.5 Å | **FAIL** — 6 in 3523/5000, 5 in 1477 | **FAIL** — 6 in 852/1134, 5 in 281 |
| 2. Asp92 OD2 near 2.80 | **FAIL** — mean 2.44, max 2.97 | **FAIL** — mean 2.37, max 2.75 |
| 3. Asp92 OD1 near 3.81 | pass — 3.73, 0.3% | pass — 3.82, 0.3% |
| 4. product O4x/O5x near 2.9 | — | pass — 3.11 / 3.15, never inside 2.5 |
| 5. hydrogens clean | pass | pass |

**And the criterion nobody wrote down, which is the one that matters: the
substrate has to still be there.** It is not. `O01–mer C4x` is inside 3.5 Å in
**0.2% of 5000 frames**, with mean 19.95 Å and max 50.69 Å — meropenem leaves
in roughly the first 0.2 ns and diffuses across the box. The product's ligand
goes the same way (`Zn–O6x` 6.44–8.10 Å). Nothing restrains the substrate,
because its closest zinc contact (`mer O1x`, 3.13 Å) is outside the 3.0 Å
radius and was correctly excluded by this section's own rule.

**Criterion 6, from now on: the substrate's attack distance must stay inside
3.5 Å in ≥90% of frames, or the run is not a Michaelis complex and nothing
downstream of it means anything.**

**The bulk water was not transient either.** E:2920 sits on the reactant's zinc
for **97.0%** of 100 ns and E:3189 on the product's for **89.3%** — resident,
not passing through, and the reason both arms read six-coordinate. The
paragraph above excuses a water that comes and goes; it does not excuse these.

**Why criterion 2 failed is now quantitative, and it is the force constant.**
Asp92 OD2 is restrained harmonically at 2.80 Å with k = 50 kcal/mol/Å², and
over 100 ns its distribution's *maximum* is 2.97 while its mean is 2.44: the
distance hardly ever reaches the restraint's own minimum. At 2.44 Å the
restraint pulls with 2·50·0.36 = 36 kcal/mol/Å and still loses, which is what a
formal +2 point charge against a carboxylate oxygen at 2.4 Å looks like without
a bond. ¶186 settled *which* atoms are restrained; **50 kcal/mol/Å² is the open
question, and holding a mean within ~0.05 Å of 2.80 needs of order 500.**

`prodqm` and `wtqm` were **not** submitted, although the standing authority was
to submit on a pass: 50 ps of QM/MM MD from a frame with no substrate in the
site is an expensive converged meaningless number (the ¶152 failure mode).

### Is the dissociation real, or a periodic-image artefact? SETTLED: REAL (¶192)

The claim above rests entirely on `wtpostc`'s monitored-contacts table:
`O01-mer C4x` 0.2% inside 3.5 A, min 3.14 / mean 19.95 / max 50.69 A, with
`Zn-mer O1x` and `Zn-mer O2x` saying the same thing. **It was written up as
settled before the obvious check was done, and that was wrong.**

`contact_occupancy` computes every distance as `separation(..., cell)`, and
`separation` applies the minimum image **only when `cell` is not None**.
`cell` comes from `coordination_rows(pdb_file)` -> `_coords_and_cell`, which
returns a cell only if the topology PDB carries a `CRYST1` whose three angles
are all 90 within 1e-3; anything non-orthorhombic or missing yields `None` and
**no wrapping correction at all**. Whether
`md_wt100c_results/NVTtrajectory_firstframe.pdb` satisfies that has not been
checked. If it does not, a ligand that never left the site but sits near a box
face reads as tens of Angstrom, which is exactly what maxima clustered at
50.69 / 51.25 / 51.62 A look like.

The maxima cannot discriminate. For a cubic box of side L the largest possible
minimum-image distance is L*sqrt(3)/2; this system is ~10,000 waters, so
L ~ 70 A and the ceiling is ~61 A. 51.6 A is therefore consistent with genuine
diffusion **and** with an uncorrected wrap.

**What does corroborate dissociation, independently of the ligand's absolute
position:** the reactant's coordination listing contains **twenty-plus bulk
waters at 3.1-3.5 A from the zinc** and `mer O1x`/`O2x` nowhere in it. That
scan examines every atom within cutoff+margin of the metal, so the substrate is
absent from a neighbourhood that bulk solvent has filled. A periodic wrap
displaces the ligand; it does not put water into the ligand's pocket.

**The test that settles it, in one read:** the per-frame series, which
`contact_occupancy` already returns as `_distances` and writes to the CSV.
Dissociation gives a smooth random walk away from 3.14 A; a periodic-image
artefact gives instantaneous jumps between ~3 A and ~50 A with no density in
between. Check the `CRYST1` angles of the topology PDB at the same time.

**Checked, and it resolves against the doubt (¶192).**
`md_wt100c_results/NVTtrajectory_firstframe.pdb` carries
`CRYST1 79.028 79.028 79.028 90.00 90.00 90.00` — orthorhombic, so
`_coords_and_cell` returns a cell and `separation` applies the minimum image.
The ceiling for a cubic box is L·√3/2 = **68.4 Å**, and the observed maximum of
50.69 Å sits well inside it. **The dissociation is real and no longer
provisional**, and the per-frame series is not needed to establish it.

**The cause is one line of config, not the pose (¶194).** `nac` and `wt100b`
carried `restraints: [['C:2:O01', 'C:1:C4x', 3.47]]` — the attack coordinate —
and with it the substrate held through 100 ns. **`wt100c` and `prod100c`
replaced it** with `[['B:1:ZN', 'A:92:OD1', 3.81, 50.0]]`. `restraints` is a
list and it was treated as a slot; both belong in it. The Asp92 OD1 restraint
was itself sound (¶120/¶130, the bidentate pivot twice), it simply went in
*instead of* rather than *beside*.

¶192's geometry is right — carbonyl `O2x` 5.43 Å, `O1x` 3.13 Å nearest,
confirmed by connectivity — but **its diagnosis is withdrawn**: 5.43 Å is
docked pose 2 as docked, chosen deliberately, with the carbonyl unrestrained on
purpose (§2a).

### `constraint_exclude_residues` is not for the molecule under study (¶193)

The reactant's ligand was named in `constraint_exclude_residues: {C: [1]}`,
kept deliberately and documented as costing nothing. **The reasoning was wrong
but the line was inert**, and the first version of ¶193 wrongly blamed it.
`constraint_exclude` is tested inside the loop over `shell`, which is already
filtered to within the cutoff, so the key can only act on residues inside it —
and `mer`'s nearest atom was 3.13 Å. **Neither run's log contains a single
`No restraint for ... (constraint_exclude_residues)` line.** The reactant's
restraint list lacks the ligand because nothing was *found*, not because
anything was *excluded*; the product's contains `O4x`/`O5x` because 2.92/2.94 Å
are inside the cutoff. mcube restrained everything within 3.0 Å on both arms,
exactly as built. **¶192 is the sole cause.**

**The rule:** this key is for atoms near the metal *by accident* — ¶8's
arginine, restrained as though it were a ligand, is why it exists. A substrate
carbonyl is the opposite case. "We are not sure it coordinates" is an argument
for holding it where the structure puts it and letting QM/MM decide, never for
letting it go; omitting a restraint is not neutrality.

**And a warning for "you excluded something inside the cutoff" is worse than
redundant**: it would fire on every exclusion that does anything, ¶8's arginine
included. The useful guard is the inverse — warn when an excluded residue has
*no* atom inside the cutoff, i.e. dead config that reads as load-bearing. Not
built; offered.

## 5. Open questions, with what would settle each

| Question | What would settle it | Blocked by |
| --- | --- | --- |
| Is the nucleophile hydroxide or water, and how does it form with no Zn2? | equilibrate each state, keep the one that holds the crystal's sphere (¶113/¶114), plus DFT at a larger basis on unconstrained geometries | items 1–3 |
| Can GFN2-xTB be trusted for coordination number here? | **partly answered (¶198)**: on the O1x contact, dd = GFN2 - DFT = **-5.92 kcal/mol**, i.e. GFN2 *under*-binds the hydroxyethyl - the opposite sign to the worry. Same magnitude as Imhof's 7.55 for AM1/d, so still a real error, and still one contact on one geometry pair rather than a statement about coordination number in general. Single points on MM geometries, not binding energies | the cluster benchmark — Imhof's own predicts ~7.5 kcal/mol error on 4→5 coordination, which is our contested observation | nothing |
| Does the re-formed carbonyl land where L1 puts it (2.53–2.63 Å)? | `recombine`, then `refstruct.py transfer` 7UHI as a check | items 1–2 |
| **What protonates the leaving nitrogen?** Still open, but ¶352 replaced guessing with a measured candidate set. **In:** HOH D:1902 (the only improving contact, 3.243 -> 2.502 A, 112 -> 128 deg), HOH D:2550 (nearest throughout but locked at 120 deg), the Zn1 position the attack vacates (where NDM-1's W2 binds, Das & Nair 2017), Ser186 HG (best angle anywhere, 150.8 deg, but 4.016 A out). **Out:** the nucleophile's own H03 (2.460 A at 79.6 deg - geminal on C4x, a 1,3-shift through a four-membered ring) - **¶380/¶394: THIS IS WRONG AND H03 IS THE DONOR, confirmed on two grids. ¶394 measures the transfer at C-N 1.4861 A - the ring INTACT - for >=20.60 kcal/mol, so the 1,3-shift through the four-membered ring DOES happen. ¶357 was right to retract this objection and wrong about why: it said coordinate 1 breaks the ring first, and the transfer does not wait for that**, meropenem's 6-alpha-hydroxyethyl (recedes to 4.024 A) - **¶402: WITHDRAWN, on the same frozen-proton defect ¶357 withdrew for H03 one row above it. On both frames held locally it is the NEAREST proton donor to N1x of anything, 3.399 A at 103.8 deg on `aspdft_final_nowat` (def2-SVP QM/MM) and 3.502 A on `relax10_nowat`, nearer than H03's own 4.147/5.307; and Kalita's cheapest branch of all is a 6-alpha-hydroxyethyl rotation at 6.3 +/- 0.3 kcal/mol, on a substituent meropenem shares. **¶404: THE SURFACE RAN AND THE HYDROXYETHYL IS OUT ON THE MERITS** - `ringopen_e`, job 34504745, finished 2026-12-11 in 6 h, **96/96 points converged** against `ringopen_d`'s three failures on the same shape. Minimum `H5x...N1x` over all 96 points **2.631 A**; on the only row where N1x is unprotonated, **3.462 -> 3.726 A and receding**; at the far row the pulled proton has no acceptor at all (N1x 2.72, O01 3.00, O4x 4.47, O3x 6.03 A); pulling it off its oxygen costs **+38.84 kcal/mol monotonically with no turnover**. **The validity control fired**: with `O01-H03` free for the first time on this grid the ACID transferred by itself on the shared i2=0 row at C4x-N1x 2.6806 A, `H03...N1x` 2.666 -> **1.006 A**, **-55.60 kcal/mol**, with the rival donor free in the same region 3.5 A away. `HOH D:2550` untouched a fourth time (2.388-2.923 A across all 96 points). **Two unplanned findings**: `e`'s i2=0 row reproduces `ringopen_d`'s to **<=0.110 kcal/mol at every one of points 0-9**, the first run-to-run reproduction in this project; and it retro-diagnoses `d`'s only non-converged point (10,0), where `O01-H03` was pinned at 0.9731 A while `H03...N1x` collapsed to 1.334 A anyway - `e` converges it **91.74 kcal/mol lower** with the proton free. **LIMITATION**: `scan.py` walks serpentine, so the N-protonated branch found at (10,0) was carried into all 84 points of rows 1-7 (`H03...N1x` 1.005-1.036 A there, including at the closed ring), which price the hydroxyethyl against an already-protonated nitrogen. **The hypothesis is refused on row 0 and on geometry, not on an energy.** ¶403's hazard, that `end2` 2.10 could not show a formed N-H, never bound - the proton never went that way. Submitted 2026-12-11 after both gates passed; It is `ringopen_d` with two keys changed (`same_as ringopen_d except [atoms2, monitor]`, gate-verified as 13 keys compared / 2 differ), same 132-atom region (confirmed in the job's own output), same input structure, same columns, rows O1x-H5x 0.963 -> 2.100 Å in 8 at 0.1624 Å against `ringopen_d`'s 0.1614 - so the only difference between the two surfaces is which proton is driven. `end2` 2.10 can reach ~1.65 Å of the nitrogen and NOT a formed N-H, deliberately (¶386); the validity control is whether the ACID transfers by itself on the shared i2=0 row. GFN2, so a shape and a ranking** - Lys226 (never inside 6 A, reproducing ¶107, and a fifth time at DFT in ¶402). And three things fail together as the ring opens: the metal abandons the nitrogen (3.899 -> 5.064 A), both substrate oxygens leave the zinc, and the water that reaches the metal is 5.052 A from N1x - **¶402: that water, `HOH D:3095`, is on the CANONICAL DONOR'S OWN POSITION. Carrying 7UHI and 5B15 into ¶235's def2-SVP QM/MM frame (two independent fits agreeing to 0.485-0.502 A) puts it 1.24 A from 5B15's bridging water and 1.32/1.73 A from canonical Zn1 - where the donor binds in Kalita, Tripathi & Nair and Das & Nair - and it is a metal ligand at 2.24 A, with a second water `HOH D:3171` on the canonical Zn2 position (1.90/2.07 A) at 2.09 A. Both survive the QM/MM optimisation. Neither has been tested as the donor and no census of ours has been taken in the INTERMEDIATE, which is where both papers put the donor's approach (~6 A from Zn1 in ES, ~3 A in EI)** | **¶353: the method is settled and it is a 2D relaxed scan** - `scan.py` already does 2D, `michaelis2d` already ran one here, and Ackerman & Gatti 2013 (PMC3556986) publish exactly this for **CphA, mono-zinc, with a carbapenem**: coordinates *"The C_BIA-O_BIA/WAT1, HN_BIA-N_BIA distances"*, 12 kcal/mol, no frequencies, limitation stated in their own words. Coordinate 1 = C4x-N1x, coordinate 2 = Hw-N1x, donor water into QM via `extra_qm_residues`, `charge: 2` unchanged at every grid point. **Caveat on ¶352's own candidate set: all three waters were located along a coordinate that forbids the proton to move**, so their angles are not verdicts - ¶351's 40.4° → 107.3° is the precedent. **D:2550 first** (2.654 A at the intermediate), D:1902 second | **¶404: three candidates now eliminated on driven coordinates (H03 in, hydroxyethyl out, D:2550 untouched four times) and the donor is still not proven.** What is untested is what ¶402 named: `HOH D:3095` on canonical Zn1's donor position (1.24 A from 5B15's bridging water, a metal ligand at 2.24 A) and `HOH D:3171` on canonical Zn2 (2.09 A), **neither ever driven**; no census of ours in the **intermediate**, where both meropenem papers put the donor's approach; and the diffusing water itself, which no relaxed scan on a fixed QM region can produce. **¶407: THE SOLVENT ROUTE IS NOW OUT OF SCOPE BY THE USER'S DECISION, 2026-12-14 - "Leave it unsampled"** (choosing among ¶406's three options). This supersedes the water-at-the-vacated-Zn route chosen 2026-11-30, which stays unwritten and unsubmitted. **It is a stated limitation of the work, NOT a planned check**: the WT claim is that the nucleophile-derived acid is the donor in our model, with the bulk-water route reported for meropenem in NDM-1 (Das & Nair 2017, CPMD QM/MM metadynamics) and for L1 (Kalita 2026, adaptive string method) named and untested rather than refuted. ¶406 adds the tooling half of the boundary: `umbrella` cannot bias the permutation-invariant coordination number such a route needs (`coordinate: distance` biases two NAMED atoms) and `metadynamics` is MM-only with channel CVs, so it is not purely a budget question. The mutant arm shares the same boundary, so the WT-vs-mutant comparison is unaffected |
| **ANSWERED (¶200): no.** 50 ps of GFN2 puts O1x inside 2.5 A in 10% of frames against MM's 97.9%, and it visits the sphere and leaves rather than being held. With ¶198's dd = -5.92 and DFT's +8.75 the contact is an MM artefact. The paper's Michaelis complex does **not** have the hydroxyethyl on the metal | - | nothing |
| ~~Does meropenem's 1-hydroxyethyl OH really coordinate the zinc, or is the 2.06 A an MM collapse?~~ | QM/MM from this frame and let GFN2 choose, OR restrain O1x out and re-run `eq5` to see whether OH-Zn-O2x opens past 107 degrees. The two answers differ in what the paper's Michaelis complex IS, so this is not a tuning question (¶197) | nothing |
| **ANSWERED YES (¶351): a Burgi-Dunitz attack angle DOES coexist with the carbonyl on the same zinc, because the zinc swaps ligands.** Measured along all 16 `scan_attack` frames with `attack_geom.py`: Nu-C=O **40.4 -> 91.0 at the maximum -> 107.3 deg** at the intermediate, inside the 95-120 window; the carbon pyramidalises to **323.6 deg**, past ideal sp3's 328.4; C4x-N1x 1.368 -> 1.485 A; and **Zn-O01 1.782 -> 2.361 while Zn-O2x 2.242 -> 1.862** - the metal releases the nucleophile and takes the oxyanion. **No trans arrangement occurs anywhere on the path**, so ¶200's "105 deg requires them trans" - withdrawn on the literature by ¶201 §2 and previously still stated in this row - is dead by measurement too. ¶201 §2's angle-versus-distance extrapolation is retired with it: ours reaches 95 deg at **1.885 A**, not the extrapolated 2.47-2.69 | - | nothing. What remains is that the reactant is 6.11 A from 7UHI's mode, so the barrier is an upper bound (¶351; 22.71 then, **24.535 / 30.133** since ¶369) |
| ~~Is the 56 degree attack angle fixable by geometry alone?~~ **superseded by the row above (¶200): a genuinely four-coordinate sphere was reached and the angle still closed, to 28.9 deg** | an OD1-O01 restraint plus O1x held out; if the angle still will not open with the carbonyl at 2.6, `carbonyl_on_metal` itself is in doubt rather than the structure | the question above |
| Is the N-terminal truncation question material? | residues 1–14 are modelled from no experimental coordinates, 9–13 Å from the zinc | unresolved, a referee will ask |

---

## 6. What is publishable now

**A mechanism now has numbers, but it is not finished and nothing is being
written yet** (the user's standing rule: writing comes once the method is
finalised). As of ¶369/¶370 both legs have a computed potential-energy barrier
- leg 1 at step 4's basis, leg 2 pending its DFT pair - with the bounds and the
missing pieces stated in §4z. What is **not** available: a verified transition
state on either leg, any free energy, and the mutant arm, which has not started.
So the list below is what stands on its own today, not the paper.

Two structural results and a methods paper.

1. **Zn2 is vacant in wild-type CSR-1**, from the `SEQADV` argument above.
2. **CSR-1's Zn1 site measured against the B3 references**, including the
   Asp92 conformer comparison across its own three crystals (¶179) with
   resolutions and B-factors.
3. **A methods/software note**, which should stay separate from the enzyme
   paper: restraint laundering, rigid-water constraints becoming convergence
   criteria, per-residue vs per-atom detection granularity, three upstream
   ASH/xtb bug reports, the silent-success class, and measured cost figures
   (750–760 ns/day for 49k atoms on an H100; 2.57 ps/h for GFN2-xTB QM/MM MD
   on 8 cores; ~26 min per ωB97X-D3(BJ)/def2-SVP/MM single point on 119 QM
   atoms; **110-118 min per ωB97X-V/def2-SVP/MM gradient step on 124 QM atoms
   and 32 cores, of which the SCF is 74%, improving to 91 min by step 13 as `pyscf.chk` is reused** - against 4.6 min for r2SCAN at ~50
   QM atoms in a larger box, which is the functional's cost, not the system's).

---

## 7. Operational facts that cost time when forgotten

- **The run root is `/scratch/user/uquadhik/CSR/`**, not `/scratch/user/uquadhik/`, and
  `mcube` is checked out at `/scratch/user/uquadhik/mcube/`. Nothing recorded this, and on
  2026-11-05 a dozen probes of the wrong root returned the code-server route's own
  `Not found`, which looks exactly like scratch being unmounted.
- **`QM_MM.dcd` is the whole system** (47,979 atoms), not the QM region, with a unit-cell
  record per frame: header 276 bytes, frame stride 56 + 3 x (8 + 4N). `xtb_.xyz` is a single
  frame of **130** atoms = 124 QM + 6 link atoms. Atom indices come from
  `QM_MM_lastframe.pdb`, whose atom order matches the DCD.

| Fact | Detail |
| --- | --- |
| The code-server pane dies | it is a Slurm `sys/dash` job with a walltime; the node/port **moves** (bun151:20685 → bun157:36073 on 2026-11-02, bun157:61214 on 2026-11-03). Read `location.href` first, every time |
| The compute node has **no outbound internet** | `curl` to files.rcsb.org returns 0-byte files. Download reference PDBs locally and measure them there |
| A GPU submission needs `-q gpu` | `run.slurm` hardcodes `--qos=normal`, which `gpu_cuda` rejects with `Invalid qos specification` |
| Running a command in the browser shell | do **not** type it: put it in an editor tab and use ctrl+shift+p → "Terminal: Run Selected Text In Active Terminal", which writes the selection into the pty with real Enters and no truncation. Typed newlines are not Enter, and long typed payloads truncate silently. Write the script without quotes, braces or parentheses, because monaco auto-pairs them |
| The browser shell **blocks** while a command runs | typing the next command sends it to the running command's stdin. Wait for the output file |
| Scratch | 269/300 GB and 655k/1M inodes on 2026-11-03, after ten redundant `.dcd` files were deleted (6 GB). Both have headroom now; the inode count had been the tighter one at 889k |
| **The run root is `/scratch/user/uquadhik/CSR/CSR_mich`, not `.../CSR`** | `CSR/` holds fifteen `CSR_*` arms and no `protdft` of its own. `run.slurm` puts every non-`md` stage in `protdft/<section>/` **relative to the submit directory**, and the submit directory is the arm. Five path guesses 404'd before a listing settled it (¶395) |
| **A 2D scan's grid files are `scan_<i2>_<i1>.pdb` - second coordinate FIRST** | `scan.py:293`, `name = f"scan_{k:02d}_{n:02d}.pdb"` with `k` = i2 and `n` = i1. So `hbar09`'s `scan_00_09.pdb` is **i1=9 on row i2=0**, which reads like (0,9). Guessing it the other way round prices the wrong column and every point still converges (¶395) |
| **`/pun/sys/dashboard/files/fs/<abs>/` with `Accept: application/json` gives DIRECTORY LISTINGS** | `vscode-remote-resource` serves files only. Finding the run root, the grid CSV and the four structures in ¶395 took **zero terminal keystrokes** through this route. `GET` only - it answers `HEAD` with 405 |
| **`scan_energies.csv` is CRLF, so its last header field is `pdb
`** | Indexing the header by the name `pdb` returns -1 and every row's filename reads empty. The data is there; the parser was not (¶395) |
| **A gate's report may print a name you cannot pass back to it** | `sections.py` takes the section KEY (`ringopen_d`), but its heading, its `WRITTEN` verdict and its `sbatch` line all read `scan_ringopen_d` - `<stage>_<name>`, the OUTPUT DIRECTORY. Passing that back gives `not in site.yaml: scan_ringopen_d` and exit 1. Only `--list`'s first column is the usable name (¶392) |
| Local tests | `PYTHONPATH=src <mcube-test python> -m pytest -q tests`; MDAnalysis-gated tests only run in the ASH env on Bunya |
| Reading the GPU queue | `sinfo -p gpu_cuda` showing `mix-` is **PLANNED**, not draining: Slurm is holding those nodes for a higher-priority pending job, which is why a job can sit at reason `Priority` while the partition looks idle. `scontrol show node <n>` prints the real state. `drain$` is a genuinely unavailable node |
| **`resume: true` + a killed run in the same output directory** | resumes the **dead run's system**, because a state file carries its own particle count. 31738904 built the right 47,979-atom system then died on `Called setPositions() on a Context with the wrong number of positions`, loading the cancelled 34,311-atom run's `OpenMM_MD_state.xml`. Clear `protdft/<section>/` before the first batch of anything with `resume` pre-set. Loud, but the message names positions, not the state file's provenance (¶199) |
| **`postprocess --qmmm`** | loads the **base** `qmmm` section, not the one the job ran as, and reads `results.opttraj`, which a `skip_optimize: true` run never writes. To analyse a QM/MM trajectory, give `pdb_file` and `trajectory` outright in the postprocess section - `postprocess` supports that and the result still lands in `config.yaml` (¶200) |
| `md` resumes | `resume: true` **in the section's inputs** - a config option, not a CLI flag; `cli.py` has no such flag. Same as `qmmm`, reading the `OpenMM_MD_state.xml` ASH writes as it runs. Opt-in on purpose (for a trajectory, continuing and replacing differ), but an unset `resume` with a state file present now warns rather than silently starting over (¶183). `nvt_time` is the total wanted; minimisation and NPT are skipped on a resume (¶182). So a long MD can be a chain of short jobs, which schedules far better on a partition whose nodes are held |
| A long walltime hurts backfill | asking 8 h for a 4.1 h run means it only starts when an 8 h window opens. A pending job's `TimeLimit` can be **lowered** (`scontrol update jobid=... TimeLimit=5:00:00`) but a user generally cannot raise it again, so it is not a free change |
| **CSR is not where the disk goes** | all eleven run directories are 14.5 GB of the 269 GB in use. Cleaning CSR is for clarity, not quota; the pressure is other projects (¶180) |
| **The run directories live in `CSR/`** | all thirteen, since 2026-11-03: `CSR/CSR_wt`, `CSR/CSR_crystal_v2`, `CSR/CSR_mich` and so on, with **nothing** left at the top of scratch. `CSR_mich` went in last, after its MD and its postprocess had both finished, because Slurm records a `WorkDir` at submit time and moving a running job's directory breaks it. Paths in the decision log and job inventory are as they were when the work ran, so prefix a `CSR_*` path with `CSR/` when following one. The absolute paths **inside** the moved `config.yaml`/`.slurm` files were rewritten (`.premove` copies kept) because the pipeline reads those; `.out` logs were not |
| Deleting run output | use `docs/csr/cleanup.sh` - it lists by default, never deletes without `--delete`, and protects every `*_results/` directory. Leave a `DELETED.md` saying what went, when, how much, and which entry to see |
| **The evidence for a live claim is not redundant** | however void the run that produced it. `md_wt100`'s trajectory is void as an equilibration and is the primary evidence for ¶177, so it stays until a better measurement supersedes the claim (¶180) |
