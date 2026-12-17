# CSR-1: what the decision log has overturned

**Why this file exists.** `csr-decision-log.md` is append-only and 207 entries
long. Its corrections live *inside* later entries, and in roughly forty cases the
corrected entry still **leads with the wrong claim** in its bold headline. A grep
therefore lands on the retracted half. That has caused four re-derivations of
discarded arguments — ¶130, ¶179, ¶194, ¶206 — and it happened again on
2026-11-05, twice in one session.

**How to use it.** Before quoting any decision-log entry, find it here. If it is
listed, read the superseding entry first. For a *current* value, do not use the
log at all — use `state.md`.

Built 2026-11-05 by auditing all 207 entries in five slices. Keyed by entry id,
which is stable; line numbers drift and are omitted deliberately.

---

## 1. The five open contradictions — ALL RESOLVED 2026-11-05 (¶208)

Resolved by measuring the deposited structures with `refstruct.py shell`, which
nobody had done, and by reading the restraint builder. Kept here because the
wrong values are still quoted throughout the log.

**(a) Asp92's distance from the zinc: 4.20 A (OD2) / 4.22 A (OD1).** Measured in
6NC5; 6NC5's ZN302 is four-coordinate (His87 NE2 2.22, His163 NE2 2.09, HOH485
1.90, HOH493 2.14) with no aspartate. **¶145 was right.** The **2.80 A** quoted
in a dozen entries is our own model's number and appears nowhere in the file.
**¶184's 2.68 A is void**: it superposes 6NC5's zinc into 6DN4, and 6DN4 and
6DQ2 both contain **zero metal atoms**. **¶151 was right** that 6NC5's ZN301
holds that carboxylate at 1.95 A as a Zn2 ligand, with HOH493 bridging both
zincs — so the 4.20 A carries the caveat that Zn2 is occupied, and it remains
the only measured value because the wild-type files are apo.

**(b) "No B3 enzyme has Asp120 on Zn1" — now measured.** 1SML 4.08, 5K0W 4.17,
5B15 4.05, 7UHJ 4.02 A from Zn1; 2.06–2.13 A from Zn2, monodentate in all four.
6NC5's 4.20 A is within 0.03–0.18 A of every one. Two by-products: **5K0W has
four zincs, both sites in both chains**, so "GOB-18's single zinc sits at Zn2"
is not what the deposit shows; and GOB-18's Zn1 is the HQH site, Gln98 OE1 2.04.

**(c) Does GFN2 over-coordinate the zinc? Open, and now secondary.** All four
closures are retracted or reclassed. But our runs put this contact at 1.77–2.11
A against 4.02–4.20 A in four experimental structures, so the geometry is wrong
whatever produced it; which component to fix is a separate question.

**(d) What put the fifth ligand on the zinc: two necessary causes.** The 3.0 A
cutoff admitted a second-shell contact, **and** the restraint builder's
per-residue default then held only the nearer carboxylate oxygen, leaving the
other free to pivot in. ¶120/¶130/¶174 blamed the cutoff alone; ¶175 named the
default and was substantially right; ¶176 over-corrected it. Fixed in
`find_coordinators` (`per_residue=False`).

**(e) ¶152's citation.** The 0.58 A Lys226/O4x overlap is **¶148's** finding.
Corrected in place.

**The consequence: Asp92 should never have been in a restraint list at all.** At
4.20 A it is outside the 3.0 A "affected by the metal" radius and far outside
the 2.5 A coordination radius. Every structure built to hold it at 2.80 A has
that contact 1.4 A too short; the ones that collapsed to 1.77–2.11 A are 2.1–2.4
A too short.

---

## 2. Entries whose headline still asserts something later overturned

The grep traps. Read the right-hand column before quoting the left.

| entry | what its headline/lead claims | overturned by |
|---|---|---|
| **Standing rule 3** | xTB over-coordination "is no longer the open question — ¶58/¶60 settled it"; "Asp92 binds the zinc at every level of theory" | ¶58 retracted (¶59, ¶206). **This is the read-before-any-run block.** *Now marked.* |
| **¶8** | Zn coordination cutoff 3.0 Å — "Revisit: **no**" | standing rule 1: "2.5 is defensible, 3.0 is not". The 3.0 Å laundered the carbonyl restraint (¶68) |
| **¶21** | a table headed **"Crystal"** with His164 NE2 at 1.73 Å | ¶23 — rebuilt from 6NC5; the `CSR_ligand` lineage is superseded |
| **¶29** | Lys226 protonates the Zn–OH⁻ at once; Asp92 bound in 99.5% of frames | ¶38/¶41/¶48 — computed in the degraded six-coordinate state |
| **¶35** | the transfer is −13.1/−15.5 kcal/mol at DFT, so H4 is dropped | ¶48 — −5.23; "roughly two-thirds was an artefact"; the hydroxide is "not comfortably excluded, only disfavoured" |
| **¶38** | the site is "over-coordinated", the complex "probably wrong"; there is no hydroxide in the model | ¶41 — "wrong, as stated": the motif is **H-R-H**, two protein ligands, so two waters is canonical |
| **¶40** | our mono-zinc site is "inference, not literature"; the non-truncated form is inactive | ¶41 — the zinc position **is** crystallographic; the inactivity claim was "relayed from a literature summary and not verified" |
| **¶48** | "the Zn-bound oxygens still cannot attack" — 38–40°, so H2/H3/H4 are geometrically dead | its own table still had Zn–O2x **constrained at 2.90 Å**; ¶73 gets O01–C4x 3.01 Å at **84°** once released |
| **¶51** | Asp92-as-base is not accessible, "tested twice from two different starting states" | ¶67/¶68 — both tests descend from the condemned 1.94 Å pose; ¶64 — both sat in one arbitrary docking basin |
| **¶52** | the zinc activates the electrophile; the proton leaves down a water wire | ¶53 (no MBL precedent), ¶54 ("withdrawn as implausible") |
| **¶57** | Asp92 is "a genuine zinc ligand, not loosely associated", minimum 2.18 Å | both axes of that curve are our own model; §1(a), §1(b) |
| **¶58** | "the six-coordinate zinc is **real**: DFT binds Asp92 harder than xTB" | ¶59, ¶206. *Marked inline; headline still reads the old way* |
| **¶60** | DFT at 96.2% efficiency; a DFT/MM single point costs 4–5 h on 16 cores | ¶70 — a **mixed** job; 37% on 64 cores, ~26 min per single point, "no speedup factor should be quoted". The 4–5 h killed tier-B DFT and drove the GPU detour |
| **¶61** | both removable ligands tested, neither helps; 22.4 kcal/mol for the carbonyl | ¶64 — "the cost of that hinge, not of reaching any alternative bound state" |
| **¶63** | the forced 1.94 Å "never propagated"; ¶59/¶62 overstated the constraint | ¶64, ¶67, ¶68. **This is why the clean re-do (job 30205872) was cancelled** |
| **¶66** | "nobody chose this" pose; pose 2 was inherited | ¶68 — chosen deliberately, `model: 2` in all three configs |
| **¶100** | the restraint mechanism "works" — Gln93 stayed out, no water intruded | ¶102 — 100 ns of the same scheme goes six-coordinate; "the 1 ns test was too short to rule it out" |
| **¶102** | the attack angle "rotated into the window. It was a sampling question" | ¶104 — "the near-attack geometry did not survive, and this reverses ¶102": 101° → 57° on release |
| **¶104** | GFN2 removed the classical over-coordination, six ligands to five, "confirmed rather than assumed" | ¶120 — both arms five-coordinate in 100% of frames against the crystal's four; "neither the QM/MM MD nor GFN2 created this; both inherited it" |
| **¶104/¶106/¶110** | GFN2 will not hand us a near-attack frame, so `scan_attack` is mandatory | ¶120, ¶122 (explained by the saturated shell and a pose with no Zn–carbonyl contact, "without any appeal to GFN2"); ¶126 — 3.17 Å at 106° reached with **no attack restraint at all** |
| **¶105** | the fix "needs no new setting: shrink `actradius`" | ¶106 — "the lesson is the opposite": 5 Å diverges (−240 → +1139 Eh); the 8 Å run was slow but healthy |
| **¶111** | "two things are rock solid" — the hydroxide stays on the zinc 100%, Asp92 OD1 holds it 100% | ¶131 — "measured with Asp92 restrained against the metal… has to be re-established on a correct shell before it can be cited" |
| **¶119** | M1 answered: the protonation state "is not the variable that decides this" | ¶120 — "moving one proton cannot open a coordination site that a restrained carboxylate is occupying, so both arms were always going to lose the substrate" |
| **¶120** | "the restraint whose purpose was to preserve the crystal's coordination sphere is what destroyed it" | ¶133 — "¶102's two newcomers were unrestrained, so a restraint is not the mechanism". Drove a cancellation, a cutoff change and the whole `CSR_wt` rebuild |
| **¶121** | acceptance criterion 1: a four-coordinate Zn1 with carbonyl O2x at 2.0–2.6 Å, "acceptance criteria, not preferences" | ¶131 — Zn1 is H-R-H with two coordinating residues, so the canonical-equivalent sphere is two His + hydroxide + one water. Encoded as a hard gate that has already rejected a valid structure |
| **¶122** | the docked pose "has exactly one defect", the carbonyl | ¶123 — the ligand is bound the other way round, O1x facing the metal; ¶126 — no pose puts any atom within 5 Å of the zinc |
| **¶123** | pose 2 puts the carbonyl **2.55 Å** from the zinc | ¶126 — FALSE: it is the May run's own restraint output, read from a file ¶123 itself calls unreusable; pose 2's closest heavy atom is 7.23 Å. *Now marked at the headline* |
| **¶124** | pose 2's 2.55 Å is inside the loose-coordination range thermolysin/CPA establish | ¶126 — pairs a real literature result with a false measurement |
| **¶125** | the criteria are "a command, not a habit"; "the closest substrate oxygen must be the β-lactam carbonyl"; regression test "pose 2 at 2.55 Å must be accepted" | ¶127 — that is a criterion for the hypothesis *under test*, and the gate rejected the best attack geometry in the project; ¶126 — the accept case is a false distance frozen into the suite |
| **¶128** | `md_subst` passed `site.py check`, submitted as job 30923516 | ¶130/¶131 (cancelled; restrains Asp92 harder than the run ¶120 condemned), ¶135 — "`md_subst` is DO NOT RUN" |
| **¶132** | `md_wt100`'s zinc carries the crystal's four ligands and nothing else — "the first time a run of ours has had the right sphere" | ¶134 — Asp92 bound in 100% of frames, 1.91 Å at the first written frame, CN mean 5.57, four-coordinate never. The sphere lasted under 20 ps |
| **¶133** | the standing xTB over-coordination question is answered | ¶59/¶206, and its own next paragraph. *Now marked* |
| **¶134** | removing the restraints "produces a worse-coordinated" zinc — "the question ¶132 was built to answer, and it is answered"; "rule 3 now has a restraint-free number behind it" | ¶144 — every MD-derived statement about Asp92 coordination is "inadmissible, not merely caveated"; and a non-bonded point-charge MM zinc is the method this log elsewhere says cannot answer coordination |
| **¶136** | `scan_aspout` will decide whether a relaxed scan reports the basin it started in | its start is `naclong`'s frame, which ¶120/¶122/¶130 all call the condemned shell and ¶131 says nothing measured on it can be cited |
| **¶137** | "a relaxed scan **cannot converge**" with `$set` rigid waters | ¶141 — "the sweeping version of ¶137's claim is wrong": 67 points across four scans converged. ¶142 narrows it to MD-frame starts |
| **¶138** | Asp92 bidentate in every frame, six-coordinate throughout; ¶120's artefact diagnosis "misattributed" | ¶144 — inadmissible |
| **¶143/¶144** | "the crystal's 2.80 Å sits 5.4–7.9 kcal/mol up this curve — the honest figure to quote"; restrain at 2.80 | ¶145 — the crystal geometry "is off the end of both arms, and the cost of reaching it has not been measured at all". §1(a) |
| **¶145** | the crystal has Asp92 4.20 Å from the catalytic zinc | ¶151 — measured in a mutant that **restores Zn2**. §1(a) |
| **¶147** | Asp92's position is "worth about 9 kcal/mol", settling ¶144's question 2 | ¶149 — "the trend ¶147 reported does not survive the last two rows": non-monotonic, peaking at 2.75 Å |
| **¶153** | Arg229's QM–MM electrostatics is +44.34 kcal/mol | ¶156/¶157 — computed on a structure whose ligand is 5.15 Å from the only experimental Michaelis complex |
| **¶157** | Gln93's contribution is −0.87 kcal/mol, "the last word on the Q of RQK"; the decomposition is "complete" | its own §4 — "the deletions and the PMF are both instruments pointed at a complex whose ligand is in the wrong place" |
| **¶170** | Gln93 "is in neither QM region" — presented as a defect to fix | ¶171 — the omission was the user's deliberate decision; Gln93 was removed again |
| **¶173** | Gln93 is 7–9 Å from everything, "which settles it" (neutral, remote, non-functional); and the NaN is explained by the rearranged site | ¶191 — Gln93 OE1 on the zinc in 3.0% of frames, min 1.98 Å; ¶195 — 1.79 Å in `CSR_unrestrained`. ¶191 — `prod100c` NaN'd again *with* the site restrained, so the rearrangement does not account for it |
| **¶175** | the per-atom option "existed from the day it was split out and was simply never passed" | ¶176 — "No: detection was never per atom for restraints. Per residue, always" |
| **¶184** | 6DN4 puts the zinc 2.68 Å from Asp120 OD2; all six site distances agree within 0.13 Å, so "the starting structure is right" | 6DN4 has **no metal** (¶179), so 2.68 Å is our own superposition; and "right" holds for one side chain — ¶192/¶195 condemn the pose and the sphere |
| **¶185** | both runs are live and "both restraint lists are exactly right" | ¶194 — the attack restraint `[C:2:O01, C:1:C4x, 3.47]` was **replaced** rather than added to |
| **¶185** | "the zinc stays four-coordinate" cannot be the test — a gate written three times is wrong | ¶186 — "the four-coordinate gate was never wrong; measuring it at the restraint radius was" |
| **¶186** | at the 2.5 Å radius the site is **four**-coordinate, so the gate stands as it was; and bulk water is not a gate | ¶191 — CN 6 in 3523/5000 reactant frames; and E:2920/E:3189 are resident 97.0%/89.3%, "not coming and going" |
| **¶189** | the HE2-on-every-histidine problem "never reached a production system — in every single run" | its own text admits six run directories were unaudited; "every single run" is five structures read |
| **¶191** | Lys226 NZ–O01 at 2.72 Å in **100% of 5000 frames** — the converged RQK result | ¶197 — inside 3.5 Å in only **10.3%** of frames, mean 4.93 Å. Measured in `wt100c`, the run condemned in the same entry |
| **¶194** | the cause is one line of config, the replaced attack restraint — "that is the whole of it" | ¶197 — with the restraint restored in `eq5`, every restraint held and the structure is **still** rejected; the pose's own O1x took the fourth site |
| **¶195** | GFN2 is not overbinding: 1.94 → 2.56 Å, "inside 0.07 Å of 7UHI/7UHJ" | ¶197 — "a bond-length relaxation within the coordinated basin, not a rejection". n = 1, our own run. *Now marked* |
| **¶196** | the first build whose resting sphere **is** the Michaelis sphere | ¶197 — over 10,000 frames the carbonyl is inside 2.5 Å in **0.3%**; the fourth site is held by the unrestrained hydroxyethyl O1x at **97.9%** |
| **¶197** | "PASS — Zn coordination number 4", the gate cleared for the first time | same entry, 120 lines later: "the number is correct and its membership is wrong" — the four are hydroxide + 2 His + O1x, carbonyl absent |
| **¶197** | the 2.60 Å carbonyl target and the 2.5 Å radius expose a conflict between two settled numbers | its own correction block — "the carbonyl at 2.60 Å is not in conflict with anything. It is ¶124's design criterion being met" |
| **¶198** | "GFN2 does **not** over-coordinate the zinc", answering the blocker open since ¶9; frame 4374 is the only qualifying structure | its own caveat limits it to one contact, one geometry pair, single points; ¶200 — batch 1's last frame also passes |
| **¶200** | batch 1's zinc site is the designed sphere; a Bürgi–Dunitz angle needs the ligands essentially trans | ¶201 §4 ("¶200 said it was, and that is wrong") and ¶201 §2 (1TMN and 7CPA are 57–60° **cis**) — 240 lines later |
| **¶204** | the reactant is Zn–OH₂ with neutral Lys226 "in a correctly built Michaelis complex and not only in a degraded one" | its own closing section (Zn–Asp92 at 1.78 Å) and ¶206, which rejects that geometry on the structural criterion |
| **¶225** | "**No 100 ns trajectory survives**, so the 10-vs-100 comparison cannot be made directly" | **¶226.** True of the DCD, false as written. `wt100c` finished its full 100 ns and its `NVTtrajectory_lastframe.pdb`, `NVTtrajectory_firstframe.pdb`, NPT frames and 5000-row `nvtsim.csv` are all on disk — in `CSR/CSR_wt/`, not `CSR_mich/`, which is why one directory's listing was reported as a general absence. The comparison was made from them. **Its conclusion — 10 ns is enough — survives and is now measured rather than inferred.** |
| **¶225 (box drift)** | "box volume drift **+5.396** nm³ ... eight times larger" marks `asppull3` as still relaxing, and *"the box is still accommodating the 1.3–2.2 Å displacement of the Asp92/Lys226 pair"* | **¶231.** The statistic is last-decile-minus-first-decile, and NPT box volume steps once then plateaus, so it measures how far the box had to travel, not convergence. All three runs plateau in decile 1 and reach the same ~480.7 nm³; by final-three-decile spread `asppull3` (0.51) beats `eq6` (1.07). The displacement needed no accommodation. **¶225's other reason — RMSD still climbing over 2 ns — stands, and is sufficient.** |
| **¶216** (mechanism) | *"deprotonating Lys226 removes what holds Asp92 off the metal, so Asp92 moving onto Zn1 is **downstream of the Lys226 proton transfer**"*, offered as the testable explanation of the collapse | **¶232.** The test ran. Over 32 ps of unrestrained GFN2 from the crystal geometry, **all three Lys226 NZ hydrogens stay on the nitrogen** (0.98-1.09 A), the hydroxide keeps exactly one H, the salt bridge holds at 2.87 A mean - and Asp92 chelates the zinc anyway, bidentate at 2.10/2.29 A from 8 ps on. The transfer is not a precondition for the collapse. The measurement that ¶216 was explaining stands; the explanation does not. |

---

## 3. Overturned, but not in the headline

| entry | claim | overturned by |
|---|---|---|
| **¶236** (mechanism/method) | *"the DFT gradient at the crystal-consistent geometry does not pull Asp92 onto the metal ... the first direct evidence that GFN2's chelate is the Hamiltonian's and not the enzyme's"* | **¶240, six hours later.** The matched GFN2 optimisation - same frame, same QM region, same active region, same optimiser, only `qm_engine` different - **moves Asp92 0.23 A further out where DFT moved it 0.07**, and tightens the same salt bridge to the same place. So `aspdft`'s three steps say nothing about DFT versus GFN2; what survives is that *neither* gradient points the carboxylate at the metal from this start. The numbers in ¶236 stand; the inference does not. `gfn2-over-coordinates-zn1-from-a-crystal-consistent-start` is narrowed accordingly, as ¶238 pre-registered it would have to be. |
| ¶204 | Lys226 hands its proton to the zinc-bound oxygen "within 2 ps of becoming quantum", stated as a property of the enzyme | **¶232.** Same QM region, same charge, 32 ps from a start with the carboxylate on the lysine instead of the metal: **no transfer at all**. Real, and conditional on the starting geometry rather than general - which matters because `nucleophile-is-zn-bound-water-with-neutral-lys226` rests on it. |
| ¶12, ¶13 | MBLs bind the C3 carboxylate with a Lys, and Lys226 is it | ¶107 — it is BBL Lys263, the Zn2 position *(marked)* |
| ¶32 | Arg90 NH1···O1x at 99% occupancy | ¶148 — 0% over 5,000 frames; pose-dependent |
| ¶44 | tier B: every published number re-optimised at DFT/MM | ¶47 — "tier B (¶44) is reversed" |
| ¶40 | no crystallographic Michaelis complex shows a firm Zn–O(carbonyl) bond | ¶121/¶123 — false for B3; 7UHI/7UHJ at 2.53–2.63 Å. *Marked in ¶40 — but ¶53 repeats it unmarked* |
| ¶49 | no water both attacks and donates to Asp92 | self-caveated in its text; the headline is absolute |
| ¶74–¶92 | the dissociation is a pose problem; the pose never made the canonical carboxylate–Arg contact — "the next scientific question" | later entries call that criterion circular and MM dissociation "uninformative by construction". Three weeks of pose-hunting rest on it |
| ¶97 | the 1.79 Å Zn–Gln93 contact sits ~5.6 kcal/mol up a repulsive wall | measured on "a broken model — run 1's MM end state, carrying the 1.79 Å artefact", with pre-merge zinc radii |
| ¶107, ¶112 | "a 2+ cation 4–5 Å away should **raise** a lysine's pKa" | ¶206 — sign error; the conjugate base is the neutral amine, so a cation **lowers** it. The bookkeeping is indeterminate, not evidence for `lysH` |
| ¶114 | a water does not fit where the hydroxide sits, so the geometry is available only to a hydroxide | the frame is `md_naclong`'s condemned restrained shell; ¶119 found the two arms indistinguishable anyway |
| ¶131 | the `SEQADV` records **prove** Zn2 is vacant in the wild type | they establish the deposited construct is a double mutant; vacancy in the wild type is an inference from that — and the same records are why the 2.80 Å reference may be a mutant artefact |
| ¶147 | `substituent_on_metal` at 3.17 Å / 106° "with nothing restrained" is the surviving hypothesis | ¶148 — that structure has Lys226 NZ **0.58 Å** from substrate O4x; "its structure is refuted" |
| ¶150, ¶155, ¶158 | Arg229+Lys226 are "a fixed clamp", 0.08 Å over 45 points — "the first thing that behaves like a real anchor" | ¶156 — all 45 points descend from pose 2, 5.15 Å from the experimental mode. The rigidity is a property of one docked pose |
| ¶151, ¶153 | Asp92 might be protonated, since the di-zinc pKa argument "does not transfer" | ¶154 — at pH 7 that carboxylate is deprotonated either way; the Zn1 contact itself lowers the pKa |
| ¶157 §3 | Asp92 stays on the metal at a third level of theory, confirming ¶102/¶134/¶138 | ¶144 — those three are inadmissible, so they cannot corroborate; 3 ps on the condemned pose |
| ¶159, ¶165, ¶166 | the product arm's start has "crystal geometry", Asp92 OD2 out at 2.80 Å | written after ¶145 retired that number. §1(a) |
| ¶171 | 34.14 ns answers the zinc-shell question as well as 100 ns would | ¶173 — the 34 ns "did not equilibrate the complex, it rearranged it" |
| ¶174 | the 3.0 Å cutoff caused the five-coordinate zinc | ¶175/¶176 — a per-residue default in `find_coordinators`; the same wrong blame as ¶120 and ¶130 |
| ¶175 | `prod100c` must be resubmitted, and the cost is GPU hours already spent | ¶176 — the job was still PENDING and used no GPU time |
| ¶178 | 7UHI becomes "the check, not the source" | ¶192 — "that makes 7UHI the source for the Michaelis geometry, not merely the check" |
| ¶179 | two independent lines say the carboxylate is mobile | one of the two is our own PMF; and the entry itself says the decisive Zn–Asp number "is geometry, not measurement" |
| ¶181 | `constraint_exclude_residues` stays — "the substrate must be free to react", and it "costs nothing either way" | ¶193 — "a QM/MM concern applied to an MM stage", and "costs nothing either way was circular" |
| ¶187, ¶188 | the cluster is net −1 with a substrate fragment, ~15 atoms to the substrate | ¶198 — both clusters are 51 atoms, C15H25N5O5Zn, charge **0** |
| ¶196 | removing `D:1:HOH` is "confirmed by measurement" to leave the five-donor sphere | ¶197 — the vacated site was taken by O1x at 97.9%. The "measurement" is a frame ¶195 accepts while recording CN 6 and a 26° attack angle |
| ¶198 | the site holds a fifth donor in MM whatever we do; Asn225 took O1x's place | ¶200 — Asn225 leaves (2.19 → 4.18 Å closest, 5.86 Å mean) |
| ¶200 | hysteresis narrowed: an anionic or chelating donor on the metal does not leave in 50 ps | ¶201 — Asp92 is anionic and crossed **inward** in that same run |
| ¶201 §4 | "Asp92 on the metal is a real feature of this model" *(bolded)* | ¶206 rule 3. This sentence justified starting `michrk` from a 2.00 Å Asp92 frame and ruling out CphA a third time |
| ¶204 | the coordination sphere corroborates the protonation state "independently" | both observables come from the same GFN2 trajectory on the same geometry — not independent evidence classes |

---

## 4. Claims stronger than their evidence (not overturned; do not quote as settled)

- **¶197** — "no GFN2 benchmark for zinc coordination number in enzymes appears
  to exist": a literature-absence claim with no recorded search.
- **¶199** — the O1x contact being a 12-6 artefact makes ¶197/¶198's conclusions
  "stronger, not weaker": an inference that immunises them against ¶198's own
  caveat.
- **¶201 §2** — "the project has been rejecting its own structures on a criterion
  both reference enzymes also fail": 1TMN/7CPA are measured, but the
  angle-versus-distance curve is our own extrapolation to distances those
  crystals do not occupy.
- **¶206** — promotes ¶48 to "best evidence" while its own rule 3 excludes that
  evidence class. Now distinguished in the entry: ¶48 was *handed* its geometry
  from the crystal and asked only about protons, a legitimate conditional;
  ¶58's was loaded by a geometry no structure supports.
- **Central hypothesis block** — Arg90 at 4.41 Å and Lys226 at 8.73 Å are called
  "two measured caveats" in the document's most-read section. They are one
  optimised frame of our own model, from a condemned lineage.
- **Cross-cutting, ¶170–¶197**: every structural conclusion in that range except
  the crystal comparisons rests on our own MD, optimisations or single points.
  The only non-model evidence quoted anywhere in it is 6DN4/6DQ2/6NC5,
  7UHI/7UHJ's 2.53/2.63 Å, GOB-18's four-to-five expansion,
  thermolysin/carboxypeptidase A, and Imhof's 7.55 kcal/mol.

---

## 5. Already marked inline

Not grep traps; listed for completeness. ¶12, ¶13, ¶40 (carbonyl bullet), ¶44,
¶58 (body), ¶105 (count claim), ¶123 (body), ¶124 (body), ¶137 (option 2), ¶151
(umbrella cost), ¶153 (pKa sign), ¶154 (`CSR_hydrolysed`), ¶155 (240 days), ¶159
(items 1 and 3), ¶165 (withdrawn section, **kept verbatim** — a grep for
"restrained at 2.80 Å" still hits it), ¶170 (Gln93), ¶178 (item 0), ¶181
(`md` resume), ¶191 (provisional), ¶192 (diagnosis withdrawn), ¶193 (causal
claim withdrawn), ¶196 (timestep), ¶197 (two corrections), ¶207 (its own
qualification).

---

## 6. Added after the 2026-11-05 audit

**¶261 - the SMB-1 cross-reference is wrong.** The entry calls our Ser186
"the CSR-1 analogue of SMB-1's Ser221/Thr223". **It is SMB-1 Ser175.**
Needleman-Wunsch over CA sequences (¶266): dmCSR-1 chain A against 5B15,
33.3% identity, maps our Asp92 -> SMB-1 Asp76 (the Zn2 aspartate, an
independent check on the alignment) and our Ser186 -> SMB-1 **Ser175**.

**What is NOT retracted in ¶261:** its BBL labels are right. The same
alignment against 6DN4 (98.8% identity) returns Asp92 -> **BBL 120** and
Ser186 -> **BBL 214**, exactly as ¶261's table has them. Only the SMB-1
equivalence in its prose is at fault.

**Open, not retracted:** the literature places the MBL superfamily's
metal-bridging ligand at **BBL 221**, but 6DN4 residue 221 is a **proline** and
the manuscript mutates **Ser214**. Those are different BBL positions. ¶266
leaves this unresolved on purpose: its intersite claim for Ser186 rests on a
measured 4.06/4.13 A symmetry to the two metals, not on the position number.

**¶267 - RETRACTED IN FULL by ¶269.** It claims "BBL = ours + 28, constant 
at all seven site residues" and clears ¶261's ambiguity flag. **Both wrong.**
The alignment it rests on is against **6DN4, which is sequential construct
numbering, not BBL** - 275 CA, range 29-303, strictly consecutive, zero
insertion codes. A constant offset over 275 residues is itself the proof, since
BBL is alignment-based. Deposits give our His164 -> 192 and Lys226 -> 254
(6DN4) or 260 (6DQH); the published BBL gives **196** and **263**. Do not quote
¶267's table, and do not treat the mapping row in state.md as settled.

**¶272 - ITS INTERPRETATION IS SUPERSEDED by ¶273; its measurements stand.**
It is headlined "what is actually wrong with `aspxtb8`" and most of what it
lists is not wrong. Differences from 7UHI at the lactam N and the C3
carboxylate are **expected** for a mono-zinc site, the 38.5 deg attack angle
**presupposes the canonical B3 mechanism** the project is testing, and its
headline defect - "the Ser186 OG-O4x contact the record calls 100% is gone" -
is **wrong**: the record holds both **100%** (a 791-frame run whose site was
over-coordinated, Asp92 on the metal at 2.11 A, CN 5.9) and **0.0%**
(`md_wt100b`, 100 ns, 4.78 / 6.91 / 8.50), and aspxtb8-s 6.464 matches the
latter. Do not quote ¶272-s "what is wrong" list. After ¶273 only Zn-OH being
short and Arg90 being 2 A out remain, and Arg90 carries a substrate-coupling
caveat. ¶272-s argument against route C is **withdrawn**.

**¶274 - TWO CLAIMS CORRECTED by ¶275; its lineage trace stands.**
It says "nothing QM/MM has ever descended from `eq6` ... the only two that run
dynamics are `naclong` and `rwon`, both from the condemned `nac` lineage".
**`naclong` is `stage: md`** - a 100 ns MM run - and `rwon` is a geometry
optimisation; the stage assignments came from a regex that got both wrong.
And **the `qmmm` stage dynamics key is `time`, not `nvt_time`**: eleven
sections already configure QM/MM MD, eight at `time: 50` (`ohH`, `pose2qm`,
`prodqm`, `aspqm`, `aspqm2`, `wtqm`, `michqm`, `michrk`). So QM/MM dynamics is
the established pattern, not a missing capability.

**What stands in ¶274:** the full crystal-to-aspxtb8 lineage, `eq6` being the
only crystal -> preprocess -> 10 ns MM run with no actuator, the
actuator-provenance correction to ¶273, and the conclusion that **no 50 ps
QM/MM has run from `eq6`** - the gap is the starting frame, not the method.

**¶273 - ITS ATTACK-ANGLE DISMISSAL IS WITHDRAWN by ¶276.** It cites
`burgi-dunitz-gate-at-reactant-was-wrong` to decline reporting `aspxtb8`-s 38.5 deg
Nu-C=O angle as a defect, and credits the record with catching the author. **The
record was wrong there:** that node-s 1TMN/7CPA reference tabulates **both oxygens
of one chelating functional group** (a carboxylate and a phosphinate in
transition-state analogues) as if they were a nucleophile and a substrate carbonyl.
Re-measured: 1TMN OG1/OG2 both on CB2 at 1.249/1.234; 7CPA OPV/OPW both on P3 at
1.603/1.531. So the replacement windows describe an already-formed gem-diolate.
¶273-s OTHER corrections stand (the Ser186 contact was never lost; the mono-zinc
site is not to be graded against 7UHI; restraining Asp92 in MM inside 3 A is the
rule working).

**¶274 - TWO MORE CLAIMS WITHDRAWN by ¶276** (beyond the two already listed above).
**(a) Its nomination of `eq6` as the Michaelis complex**, on the grounds that "no
actuator appears anywhere in its history": `eq6` pins Asp92 at both ends for 10 ns
at voided values, and its substrate pose descends from ¶68-s hand-pull. **(b) Its
coordination-number observation** that DFT pulls in two waters GFN2 leaves out:
only **124 of 4320 atoms moved** in `aspdft` (`actradius: 0`) and both waters have
displacement **0.0000 A** while sitting 2.091 and 2.238 A from the metal. They were
frozen at their MM positions. The difference is active-region size, not level of
theory, and `aspdft` cannot be an instrument of record for Asp92 while the
competing coordination sites are nailed shut.

## ¶292 - "no MD section here has ever restrained Zn-O01"

**Retracted in ¶293, 2026-11-20.** Every MD leg restrains it. `md_restraints`
applies `preprocess.results.coordination` - everything inside the 3.0 Å radius -
and a section's `restraints:` list is only the additions. The claim came from
reading config lists instead of the resolved restraint set the run reports in
`md.results.coordination_restraints`. The companion claim, that `poseeq` leaves
the carbonyl and hydroxide free, goes with it.

## ¶294 - the frozen second shell justifies an intervening MM leg

**Retracted in ¶295, 2026-11-20.** The evidence cited (¶244: freeing the active
region from 124 atoms to 479 moved the carboxylate rotamer up to 1.5 Å) is about
the size of a QM/MM active region at constant level of theory. It argues for a
larger `actradius` in Leg C, not for 10 ns of MM between two QM/MM legs. Leg B
is dropped; `poseqm` takes the scan endpoint directly.

## ¶295 - "never redetect on a structure whose geometry was imposed by a restraint"

**Withdrawn in ¶296, 2026-11-20.** Redetection is the check for intruders, which is
this project's largest invalidation (¶177: six-coordinate in 4995/5000 frames;
`md_naclong`: Asp92 OD1 at 1.99 Å, HOH557 at 2.27). A restrained pair is the pair
most worth checking, since a restraint holds a distance without holding the site.
Always redetect; put the laundering refusal in the ¶71 guard, which needs extending
to see a scan's driven coordinate. Leg B stays dropped - on level-of-theory
grounds, which is independent of this.

## ¶291 / ¶294 - "+22.1 kcal/mol" quoted as the cost of the approach

**Withdrawn in ¶297, 2026-11-20.** A `scan` energy is the work a restrained
optimiser did along a coordinate we invented in order to BUILD a structure, over
minima rather than ensembles, with everything beyond 8 Å frozen. It is not a
barrier, a binding penalty or an accessibility figure. Leg A's results are
`scan_10.pdb` for the reactant gates and the monitored distances; the ¶296 PMF
proposal along the same coordinate is withdrawn with it.

## ¶298 - "a five-coordinate endpoint is the state this project treats as invalid"

**Corrected in ¶299, 2026-11-21.** The `Zn coordination number` criterion is
`range: [4, 5]` and the Leg A endpoint PASSED it at 5 (¶196 tolerates 5
explicitly). ¶177's invalidation was SIX-coordinate. What fails at the endpoint is
which atoms are where - O4x nearer the metal than O2x, attack distance 3.99 Å,
angle 23 deg - not the coordination number.

## ¶301 - "Asp92 at 7.2 Å is the part that is not defensible"

**Withdrawn in ¶302, 2026-11-21.** The experimental 2.76-3.86 Å is a
BRIDGING-hydroxide geometry: Asp120 is close to the nucleophile because it ligates
the second metal. With one metal and a terminal hydroxide there is no bridge and no
second metal, so 7.2 Å follows from the vacant subsite rather than from a bad
pose. The residue identification was right (Asp92 = D120, agreed in all columns);
the comparison was not like for like.

## ¶300 - the "= 4" baseline rests on an unsettled two-histidine sphere

**Withdrawn in ¶302.** Our M1 is two-histidine by subclass definition: His88 [116]
and His164, with B3's third position, H118, being **Arg90** - the R of RQK. The
His192-vs-His196 conflict is about which number names His164, not about how many
histidines coordinate.

## ¶311 - "a hidden code-server pane can still read files and cannot run commands"

**Withdrawn in ¶312, 2026-11-23.** The pane's visibility had nothing to do with
it. The user's page interaction had given the terminal a **new shell** - `pwd`
came back `/home/uquadhik`, with the conda environment and every variable gone -
so commands referring to `$O` wrote nowhere, and the `o.txt` I kept fetching was
the OLD shell's file, still sitting in scratch with plausible content. That is
exactly the stale-log trap `BUNYA_BROWSER_SHELL.md` Å2 warns about: *"a
successful fetch proves the FILE exists, never that YOUR command produced it."*
`Screen Reader Optimized` was off, focus was correct, and typing worked
immediately once the shell was re-established. The measurements in ¶311 were all
taken from file fetches and are unaffected; only the explanation was wrong.

**The rule that should have been applied, and now is:** truncate the log with
`: > $CCL` as the first command of every round and put `date` at the top, use a
distinctive variable prefix rather than a bare letter, and probe a shell before
trusting it.

## ¶316 - "¶309's midpoint switch is not a no-op; it is where the defect lives"

**Withdrawn in ¶317, 2026-11-23.** Decomposing the same run's energies into
their xtb and OpenMM parts - from `Pooljob_image_N/energy`, already on disk -
shows the ~100 kcal/mol is entirely MM, and that NEB image 13 reproduces
`attackmin`'s own xtb and OpenMM components to 0.04 and 0.008 kcal/mol. A splice
that returns an endpoint identical in both components is not corrupting the
geometry it splices. ¶310 and ¶312 were right that the midpoint switch is a
no-op here, and ¶316 overturned a correct conclusion from a pattern it had not
decomposed.

The real cause is ours: the NEB frees 665 active atoms where `attackmin` relaxed
481, so 184 atoms move for the first time in the NEB and the MM energy falls
~112 kcal/mol at image 1. ¶316's measurements all stand - the endpoints ARE
correct, the interior images ARE ~100 kcal/mol below them, and `aspxtb8` really
did run 124 QM atoms against the NEB's 129 - and so does its conclusion that
nothing from job 33304392 is usable. Only the attribution was wrong.

**The rule this earns:** do not attribute a magnitude to a mechanism before
decomposing it, when the components are sitting in the run directory.

## ¶329 - "step1 NEB-CI converged in 46 iterations, against 63"

**Withdrawn in ¶330, 2026-11-24.** The line was ASH's IDPP interpolation
finishing - "converged in 46 iterations and **0 func. calls**", immediately
followed by "Final path: Number of images: 14". A NEB cannot converge on zero
energy evaluations, and 27930 path dimensions is 665 active atoms × 3 × 14
images. The NEB proper began 33,000 lines later, ran 99 iterations and hit
`maxiter=100` without converging, returning no saddlepoint. So the comparison
with ¶315's 63 NEB iterations set an interpolation against a NEB, and the
inference drawn from it - that corrected endpoints converge a path faster - has
no support here either way.

Everything else in ¶329 stands: the stale-file trap in the reused output
directory, the polarizability message, and the instruction to resolve both by
mtime.

**The rule this earns:** a convergence line means nothing without its
function-call count, and a progress table watched live is not identified until
something in the output names it.

## The brief I gave the literature agent - "every mono-zinc precedent holds its metal at Zn2"

**Withdrawn 2026-11-24, in ¶334, against ¶265.** I briefed a literature agent
with that sentence as the caveat to build its search around, and it returned
"**Your premise survives**" as its headline finding. The premise had been
**REFUTED ten days earlier, on 2026-11-14, by a counterexample the USER named**:
mono-zinc **BcII** (B1) carries its single metal at **Zn1 / 3H**, and Bounaga et
al. 1998 published a Zn1 Lewis-acid hydroxide mechanism for that species.
`claims/mono-zinc-mbl-precedents-are-zn2-enzymes.md` carries `status:
unsupported` and the heading "REFUTED 2026-11-14 (¶265)".

I did not read that node before briefing. I read `reference-structures.md:262`,
which still states the refuted form - "every mono-zinc MBL in the literature
carries its metal in the Zn2-site (GOB-18, Sfh-I, CphA), so none of those
analogies transfers" - and repeated it as settled.

**What survives, and it is ¶265's own narrow form:** no published mono-zinc
mechanism operates at a **two-histidine** Zn1 site. BcII's Zn1 is three
histidines; CSR-1's M1 is two plus Arg90. Everything the agent found leaves that
standing, and one find (SPS-1's two-histidine-plus-water Zn1, ¶334) bears on it
directly and must be checked before the claim is made.

**The rule this earns, and it is two rules.** A subagent sees only its brief, so
**a brief that asserts a conclusion gets the conclusion back** - any premise
handed to an agent as a caveat must be read out of the argmap first, not out of
memory, and the argmap's `status:` field is the thing to read. And a refuted
claim has to be struck wherever it is WRITTEN, not only where it was refuted:
¶265 updated the claim node and left `reference-structures.md` stating the
refuted form, which is what I then read.

## ¶331 - "the field reports a FREE ENERGY, so a NEB barrier is not the same quantity"

**First clause withdrawn in ¶334, 2026-11-24.** About a third of MBL mechanism
papers report **potential-energy** barriers, from relaxed PES scans or
stationary-point/TS searches: Ackerman & Gatti 2013 (CphA), Khrenova & Nemukhin
2018 and Levina et al. 2020 (both L1, **B3**; the parenthetical that used to
stand here, that they use our intended PES → saddle point → frequencies
protocol, is **ITSELF WITHDRAWN - see the ¶334 entry below in this same file**,
and was repeated here for two days after being retracted seventeen lines down),
Lai et al. 2025 (NDM-1, 18.62 kcal/mol),
Melia et al. 2015 (CphA) and Park, Brothers & Merz 2005 (CcrA). So a
potential-energy barrier is a publishable quantity in this field, and
`qm-levels.md` step 3 is not an outlier.

**¶331's actual claim stands and is now evidenced rather than asserted**: zero
MBL mechanism papers use NEB, CI-NEB, a string method or conjugate peak
refinement, across three independent search routes. It is *NEB* that is
unprecedented here, not a potential-energy path. ¶331's conclusion - report a
potential-energy barrier as a potential-energy barrier and never set it beside a
free energy - is unaffected and better supported than ¶331 knew.

**The rule this earns:** "no paper does X" and "no paper reports quantity Y" are
different claims with different evidence, and conflating them overstates the
first while hiding that the second was never searched.

## ¶334 - "Khrenova & Nemukhin 2018 and Levina 2020 use our exact scan → saddle → frequencies protocol"

**Unverified, flagged in ¶341, 2026-11-26.** That both papers are on L1, a B3,
and report potential-energy barriers stands. **What their PROTOCOL was is not
known to us.** Levina 2020 (RSC Adv 10, 8664, PMC9050041) states its QM
subsystem, functional and embedding and then defers the rest verbatim - *"Other
details of QM/MM computational protocol are presented in ref. 54"* - to Khrenova
& Nemukhin 2018 (JPCB 122, 1378, 10.1021/acs.jpcb.7b10188), which is **closed
with no repository copy**. Levina states no MD length, no equilibration, no
restraints, no frozen atoms and no active radius. So **whether that lineage froze
its environment is unknown**, and the claim must not be repeated - in particular
not as precedent for our own treatment of the environment - until the 2018 paper
is read. The same group's readable 2022 paper (Krivitskaya & Khrenova, Molecules
27, 7031, PMC9610450) runs 10 ns classical MD, frames from the last 2 ns, then
QM/MM MD with umbrella sampling and **no frozen shell and no ad-hoc zinc
restraints** - a different method, and not evidence about 2018.

## ¶334 / ¶339 / ¶340 - "in a well-behaved QM/MM calculation the MM terms cancel to under 1 kcal/mol (Ganguly)"

**Withdrawn in ¶341, 2026-11-26.** The paper is Ganguly, Boulanger & Thiel, JCTC
2017, 13, 2954 (10.1021/acs.jctc.7b00016), and it says a different thing,
verbatim: *"the inclusion of MM-DO polarization changes the QM energy of the
transition state relative to the reactant typically by less than 1 kcal/mol."*
That is **MM polarization's effect on the QM energy**, not the MM energy term
cancelling between reactant and transition state. **Do not cite it for anything
about the size of our MM term.** What the literature does offer in its place:
Ryde, JCTC 2017, 13, 5745 - the **"local-minima problem"**, with ~20 kJ/mol per
far-field hydrogen bond and a compiled spread of 0.6-97 kJ/mol across 24 studies;
and Calixto, Ramos & Fernandes, JCTC 2017, 13, 5486 - freezing outside a 6 Å free
region costs 0.8 kcal/mol on average, 1.6 maximum.

## ¶340 - "the reactant reference is what is wrong, and a free 8 Å reactant minimum is necessary"

**Withdrawn in ¶341, 2026-11-26.** The decomposition ¶340 did not do was in the
run directory. `saddle1` **held O01-C4x at 2.02 Å (+-0.07) across all 101
frames** - 0.015 Å start to finish - while the MM term fell 18.41 kcal/mol
**smoothly, no discontinuity anywhere**, the largest single step -6.75 kcal/mol
at the first step and every step after the ninth row under 1 kcal/mol. So there
was no basin hop and no roll-back toward the reactant: the run relaxed strain the
**scan's handoff geometry** was carrying, and that strain is in every scan point,
not in point 0 specially. A free reactant minimum moves the inconsistency rather
than removing it.

**Also wrong in ¶340, and each one a repeat:**
- It cited **¶316's attribution of the NEB's ~113 kcal/mol drop to the 124-vs-129
  QM-region mismatch. ¶317 withdrew that** (the cause was active-region size, 665
  free against 481 relaxed) and this file already listed it. That is the fifth
  re-derivation of a retracted claim.
- It attributed a magnitude to a mechanism **before decomposing it**, which is
  verbatim the rule ¶317 earned. And the mechanism named cannot apply: scan point
  11 and `saddle1` both ran 129 QM atoms and 476 active atoms.
- It attributed ¶333's water-topology measurement to ¶331.
- It read `attackmin` as evidence about the reference. `attackmin` is a
  **different chemical structure** (O01-C4x 1.4855 Å against 3.63) relaxing
  **481** atoms against the scan's **476**, so its 21.82 kcal/mol is not a clean
  statement about anything.

**What stands in ¶340:** the equilibration trace. Leg 1's lineage carries no
QM/MM MD (`aspxtb`/`aspxtb8` both `skip_equilibrate: true`), `aspqm2` chelated
Asp92 onto Zn1 within 8 ps from the same `relax10` frame, `eqqm` is written and
unsubmitted, and `relax10` holds five restraints outside the 3 Å metal rule. The
`attackmin` and `saddle1` energies themselves are correct as numbers; only the
inference from them was wrong.

**The rule this earns, and it is the third time this file has had to say a
version of it:** before writing an entry, grep THIS FILE for every entry id the
draft cites. ¶340 cited ¶316 and ¶331 and both are listed here.

## ¶333 - the first/second-shell movers, used to explain `saddle1`'s MM term

**Over-generalised; the scope was narrowed in ¶344, 2026-11-26.** ¶333's own
measurement is correct and is not withdrawn: on `step1`'s NEB, 39-90 of 47,979
atoms move past 0.1 Å, the largest displacement is 1.38 Å, and the movers are
16-19 residues **every one of them first or second shell** - the ligand, the
hydroxide, Asp92, Ser186, His88, His164, Asn225, the zinc, Ala224, Thr169 and six
ordered waters.

**What is wrong is carrying it onto `saddle1`.** ¶341 and the argmap node
`our-stage-energies-are-not-on-a-common-surface` both did, the node in the words
*"¶333 measured the same thing one stage up"*. **It is not the same thing.**
¶344 measured `saddle1`'s displacements radially and they are the opposite shape:

    scan_00 → scan_11   85% of the squared displacement INSIDE 6 Å of Zn1,
    (chemistry moves)   4% in 8-12 Å, decaying monotonically outward
    scan_11 → saddle1   **0.6%** inside 6 Å, **88% in 8-12 Å**; every reacting
    (chemistry FIXED)   atom under 0.031 Å, largest mover Trp21 0.517 Å at 8.78 Å

Both readings are right for their own instrument, and the difference has a cause:
the NEB's images have genuinely different chemistry, so the first shell must
move, while `saddle1` held O01-C4x at 2.02 Å and so could only move environment.
**¶333 is evidence about a reacting path; it is not evidence about what a free
optimisation does at fixed chemistry**, and the two must not be pooled as "the
environment relaxes" because they settle ¶332 in opposite directions - a
first-shell term is chemistry and cannot be frozen away, a far-field term is
Ryde's and cancels.

**The rule this earns:** a displacement measurement belongs to the instrument
that produced it. Before reusing one as the explanation of a second run, check
that the second run was free to move the same atoms - `saddle1` was not, by
construction, because its reaction coordinate was fixed.

## ¶345 - "the 16-core jobs were memory-starved", read off a superlinear speed-up

**Withdrawn at ¶346, 2026-11-27. The resource choice it justified is NOT
withdrawn - it has better evidence, two months older.**

¶345 compared `sacct` rows and wrote: **64 cores ran 7× faster on 4× the cores,
which is superlinear and therefore not a parallel-scaling result at all: the
16-core jobs were memory-starved**, since `pyscf_memory` hands PySCF 80% of the
request and 0.8 × 64G = 51 GB sent the density-fitting integrals to disk.

    30207244/45/46  spco0/4/8   64 cores, 128G  →  67.8-68.1 GiB, ~26 min
    31185324/25     spref/r229  16 cores,  64G  →  42.9 GiB,   3h02-3h06

**The two sides are not the same calculation.** 30207244/45/46 are the
carbonyl-scan DFT single points of ¶62; **31185324/25 are the Arg229
charge-deletion pair of ¶152** - a different QM setup on a different structure,
resubmitted after that entry's 8-second failure. A ratio between two different
calculations is evidence about their difference and about nothing else, so it
cannot show that cores helped, that memory hurt, or that anything was starved.

**What is still true, and was never in doubt:** `pyscf_memory` does hand PySCF
80% of `$SLURM_MEM_PER_NODE`, and the four `sp_bar*` jobs were observed taking
`max_memory 104857 MB` (102.4 GiB) at 128G, so they will not spill. That is a
statement about our jobs, not a diagnosis of anyone else's.

**What the 64/128G choice actually rests on**, and it predates ¶345 by two
months: ¶60 measured job 30053828 by `seff` at **96.2% CPU efficiency on 16
CPUs, 56 GB of 96**, and concluded that DFT *"genuinely saturates what it is
given"* and *"wants tens of GB for density-fitting integrals"*; ¶62 then chose
**64 cores each** for `spco0/4/8` on exactly that basis. The 128G follows from
those jobs' measured 67.8-68.1 GiB plus headroom for a **129-atom** region
against their smaller one.

**The rule this earns:** a speed-up ratio is only evidence about the variable you
changed if nothing else changed - check that both sides ran the same calculation
before explaining the ratio. And before measuring a resource, grep the log for
the entry that chose it: ¶345 spent a `sacct` pass re-deriving ¶60 and ¶62's
answer by a worse route, and the detour is where the bad mechanism entered.

## ¶346 - 64 cores for an `sp`, justified by ¶60's 96.2% CPU efficiency

**Withdrawn at ¶347, 2026-11-30. ¶346 was itself the correction of ¶345's
starvation claim, and it reached for a number this same file had already
retracted.**

¶346 wrote that the 64-core choice *"stands on older and better evidence: ¶60
measured DFT at 96.2% CPU efficiency on 16 CPUs and 56 GB of 96, and ¶62 chose
64 cores on that basis"*. **Line 82 of this file, in the table ¶346 did not
re-read, says ¶60's 96.2% was retracted at ¶70** - job 30053828 was a *mixed*
xTB-optimisation-plus-DFT job, so its efficiency was mostly geomeTRIC's linear
algebra and not the SCF - and adds *"no speedup factor should be quoted"*.

`docs/running-on-bunya.md`, which the decision log's own Resources anchor points
at, had been corrected on 2026-10-20 to the same effect: **"DFT scales, but not
to 64 cores"**, 36.9/37.2/38.1% measured on jobs 30207244/5/6, *"ask for 24-32
cores for a single point of this size, not 64"*. mcube printed it at run time
too, into every one of the four `.err` files: **"64 CPUs allocated but sp uses
about 32; the rest is wasted."**

**What ¶347 measured on the four jobs themselves**, which is the first clean
measurement at 129 QM atoms and wb97x-v rather than 119 and wB97X-D3(BJ):
**58.8-67.0% efficiency, mean 63.6%**, i.e. 38-43 cores' worth of work; 305
core-hours allocated against 194 used. So **~48 cores** is the right ask for this
calculation - the table's 24-32 is right for what the table measured and should
gain a line rather than be overwritten, and 64 was an over-request by about a
third rather than by half.

**Not withdrawn:** the 128G. Peak RSS was **74.9 GiB**, above the 68 GB the table
records for the smaller region, and the table's recommended 96 GB would have
capped PySCF at 76.8 GiB. ¶345's reason for the headroom - a 129-atom region
against those runs' smaller one - was right.

**The rule this earns:** the retractions rule is *before writing an entry, grep
THIS FILE for every entry id the draft cites*. ¶346 obeyed it for the ids in its
draft and then **introduced ¶60 and ¶62 while fixing the entry, without
re-grepping**. A citation added during a correction is a new citation. And when a
tool prints a warning that names a file, open the file.

## ¶348 - "two waters coordinate the zinc and both are MM: a standing rule broken"

**The FRAMING is withdrawn at ¶349, 2026-11-30. The atom positions it reported
are correct and are not withdrawn.**

¶348 reported that `HOH D:3095` (O 2.705 Å) and `HOH D:3171` (O 2.791 Å) lie
within 3.0 Å of Zn1 while `*qmreg_michrks` has no chain D entry, and concluded
that the user's rule - *"coordinating atoms in the metal's direct environment...
cannot be modelled by MM and require QM"* - was being broken, and that the
coordination gate's 2.50 Å radius "misses it".

**Neither water coordinates the zinc, so the rule does not reach them.** A
coordinating water in this enzyme's own crystals sits at **2.14 Å (6NC5 HOH493)
or 1.82 Å (5AXO)**; 7UHI's M1, the one real Michaelis complex of the class, has
**no water on the metal at all** (¶280). Over all 16 scan frames ours never come
closer than **2.507 Å**, which is +0.37 Å longer than 6NC5's, and `D:3171`
*leaves*, running 2.78 → 3.75 Å. The count inside ¶280's own 2.6 Å cutoff is
**zero in 13 of the 16 frames**.

**And this project had already decided the same question at the same distance.**
Asp92: *"at 2.80 Å it falls outside 2.5 and is left as the second-shell contact
the crystal says it is"* - not restrained, not a ligand. ¶348 classed two waters
at 2.705 and 2.791 Å the other way, in an entry that cited ¶280 in its own
text.

**So the gate is right.** The 2.50 Å radius draws the ligand boundary where the
crystals put it, and "the gate misses this" is wrong: there is nothing there to
miss. `*qmreg_michrks` needs no water and leg 1 needs no re-run.

**What survives:** the 14 distances, the absence of chain D from the region, and
the open question of what carries `scan_15`'s -13.586 kcal/mol MM term - now
*less* likely to be a QM-region defect, since the movers are not ligands.
¶349 adds the finding that actually matters: `D:3171` makes a discrete **0.574 Å
hop** between scan_09 and scan_10, 4.9× its next largest step, which is Ryde's
local-minima problem at close range and is invisible in the energy profile.

**The rule this earns:** before reporting a standing rule as broken, measure the
quantity the rule is about - here *coordination*, not proximity - and check how
this project last applied the same rule at the same distance.

## ¶352 - "meropenem's barriers are 20 ring opening / 25 water diffusion + Zn1 binding / 9 the transfer / 10 release (Das & Nair 2017)"

**Corrected in ¶353, 2026-11-30. The 25 and the 9 are CEPHALEXIN's**, from the
Results block that opens *"In order to study the hydrolysis of cephalexin"*. The
only barrier Das & Nair state for meropenem is **ES→EI1 = 20 kcal/mol**, and they
state it as identical for both drugs; meropenem's later steps appear only inside
Figure 3's image, with no number in the text. Verified twice on
`arxiv.org/html/1702.01239v1` with the surrounding paragraph read each time.

**Falling with the numbers:** "the cost is getting the water onto the metal, not
the transfer", as a statement about meropenem. The paper's rate-determining
sentences name nitrocefin and cephalexin; **it makes none about meropenem**.

**Surviving, because it is main-text and drug-specific:** the meropenem donor is
**W2, a bulk water that coordinates Zn1**; the Lys211 route is blocked for
meropenem by its R2 group; the ring-opening mechanism and its 20 kcal/mol are
shared, while *"the subsequent protonation step differs"*. The mechanism the
chosen route rests on is intact.

**Also corrected:** ¶352 called SI §17 "not read". The arXiv posting carries **no
ancillary files at all**, so SI §8 (the collective variables) and §17 are
unavailable from the free source and belong on the institutional-access list, not
the reading list.

**The rule this earns:** when a paper's own finding is that two substrates behave
differently - here the title is *"Substrate Protonation Mechanism is Drug
Dependent"* - no number from it may be quoted without the sentence that names the
substrate. A set of barriers handed over as a set is not a citation.

## ¶353 - "the donor water goes into the QM region with `extra_qm_residues: {D: [2550]}`"

**Corrected in ¶354, 2026-11-30, by reading the code rather than the key's name.**
`resolve_qm_region` (`src/mcube/qmmm.py:90`) returns on `qm_residues` **before it
ever reads `extra_qm_residues`**, and every scan section on this arm sets
`qm_residues: *qmreg_michrks` explicitly. So a section setting both would have run
with **the donor water in MM** - and MM cannot break an O-H bond, so the proton
coordinate would have been meaningless while the job converged and wrote a
complete, normal-looking 72-point profile. Where `extra_qm_residues` *is* read
(`qmmm.py:95`) it adds to the **preprocess** QM region, which is not
`*qmreg_michrks` either, so that route is wrong too.

**The fix:** a new anchor `*qmreg_michrks_w` = `*qmreg_michrks` + `D: {2550: HOH}`,
set as `qm_residues`. Safe in two further respects worth recording:
`build_qm_region` (`preprocess.py:1411`) matches on **chain and resid only**, so
the residue name is documentation and cannot silently mismatch; and a water is not
an amino acid, so it is added whole and boundary-excluded, with no link atom or
capping hydrogen.

**What would have caught it anyway, and what would not.** `atoms2: [D:2550:H1, ...]`
forces `resolve_stage_atoms` to resolve the atom, and `check_in_active`
(`scan.py:226`) requires it to be in the active region - both fail in the first
minute. Neither checks whether it is **QM**. Nothing in the pipeline does.

**The rule this earns:** a key whose name says it adds to the QM region is not
evidence that it does. Before relying on any config key for the first time, read
the function that consumes it and find the early return.

## ¶353 / ¶355 - "Ackerman & Gatti report a relaxed-scan maximum with no frequencies, which is the precedent ¶344's departure needs"

**Retracted ¶356, 2026-12-01, on the paper's own Methods.** They refined the
transition states and confirmed them:

> "transition states (TSs) were refined by the quadratic synchronous transit
> method (QST) ... and confirmed to correspond to a single negative frequency"

and verified each against its neighbours by **IRC in forward and reverse**. So
the one paper in our record that matches on mono-zinc, carbapenem and method
**did** do the vibrational analysis, for the surface it reports its mechanism
from (Simulation 3). The limitation they state is a different one - *"there was
no extensive sampling of the degrees of freedom perpendicular to the reaction
coordinates"*, plus end-point rather than FEP free energies - and it is not a
statement about scan maxima.

**What this costs:** ¶344's skip of `qm-levels.md` step 3, and the retirement of
the `ts` stage for leg 1, now have **no literature precedent from this paper**.
The departure may still be the right call on its own grounds, but it must be
argued as one, and `the-barrier-is-scored-along-the-scan` can no longer lean on
Ackerman & Gatti for it. Our leg 1 barrier has no frequencies; theirs does.

**The rule this earns:** a paper cited as precedent for *omitting* a step is the
one case where the Methods section must be read in full before the citation is
written. An abbreviation of a paper's coordinates is not an abbreviation of its
protocol.

## ¶355 - "28.01 kcal/mol is 2.3x Ackerman & Gatti's 12, measured the same way"

**Retracted ¶356, the same day it was said, on reading what their 12 is a
barrier FOR.** Their ~12 kcal/mol is the **ring-opening** step - reactant state
to ionised product state, with N4 still unprotonated - which is our **leg 2**,
not the nucleophilic attack our 28.01 scores. Set beside the right quantities:

    their first step        RS -> INT N4        ΔG‡ 13.66 kcal/mol
    their ring opening      RS -> ionised PS    ~12 kcal/mol, potential energy
    their LARGEST barrier   PS N4 -> PS NH4     ΔG‡ 28.73 kcal/mol, the N4
                                                protonation - "the largest
                                                barrier to be the step of N4
                                                protonation"

So a barrier near 28 is **published for the analogous enzyme**, and our 28.01 is
not an outlier against this paper at all. Note what that costs the paper too:
ΔG‡ 28.73 implies k ~ 5e-9 s⁻¹ at 298 K, nine orders below CphA's measured
turnover, and they flag the absence of FEP themselves. Our number is **typical of
the method's bias**, not anomalous - which is a weaker and more useful statement
than either "we agree with the literature" or "we are 2.3x high".

**The rule this earns, and it is ¶352's rule again:** a barrier is a number
attached to a *step*. No barrier may be quoted without naming the step it is a
barrier for and whether it is a potential or a free energy. ¶352 earned this on
substrates; this earns it on steps, which means the rule was not specific enough.

## ¶352 - "the nucleophile's own H03 is OUT, geminal on C4x, a 1,3-shift through a four-membered ring"

**Retracted ¶357, 2026-12-01, on Kalita et al., ACS Catal 2026, 16, 21177** - L1,
a **B3**, the same subclass as ours, DFTB3/MM with adaptive-string free energies.
They test exactly this route as **hypothesis ii** - *"the formed C6-carboxylic
acid transfers its proton intramolecularly to N4"* - and get a free energy
barrier of **14.7 +/- 0.4 kcal/mol**, which they note is *"below the ceiling of
the reported kcat for this chemical reaction"* (15.2 kcal/mol from k_cat 43.7
s^-1). So the route this project excluded is the route with a published, viable,
sub-ceiling barrier in our own subclass.

**Why the exclusion was unsafe, in both of its halves.** The angle (79.5 deg) was
read along `scan_ringopen`, **a coordinate that forbids the proton to move** -
¶353 had already flagged exactly that defect for the candidate waters and did not
apply it here, and ¶351's 40.4 deg -> 107.3 deg is the standing precedent for an
undriven angle correcting itself. And the four-membered ring is **what coordinate
1 breaks**: in L1 the transfer happens after amide cleavage, when the O-C-N angle
is free and the shift is an ordinary open-chain proton transfer, not a strained
1,3 shift across an intact beta-lactam.

**What it cost:** the cheapest and cleanest experiment on this arm went unwritten
for five paragraphs. `ringopen_i` needs no donor water, no new region anchor and
no precursor minimisation, because O01, H03 and N1x are all already in
`*qmreg_michrks` - and its surface is `ringopen`'s exactly, so its energies are
comparable with leg 1's 22.71/28.01 and with `ringopen`'s 53.03, which
`ringopen_h`'s are not.

**The rule this earns:** an exclusion carries the same burden of proof as a
claim. ¶352 excluded three candidates on geometry measured along a coordinate it
had already been established could not test them, and the exclusions were then
quoted as settled for five paragraphs while the inclusions carried a caveat.
**When a caveat invalidates a measurement, it invalidates the rejections as well
as the acceptances.**

## ¶356 - "the donor water must be re-protonated by the carboxylate, so our ionised Asp92 cannot do its half and the terminal route is a declared weakness"

**Retracted ¶357, the same day, on the B3 paper rather than the B2 one.** ¶356
took Ackerman & Gatti's CphA relay (*"from Wat2 to biapenem N4, and from Asp120
to Wat2"*) as the mechanism our model had to reproduce. **CphA is subclass B2.**
In **L1, a B3**, Kalita et al. test the aspartate relay as hypothesis i and
measure **26.2 +/- 0.7 kcal/mol**, too high against their 15.2 ceiling, and
conclude D120 *"is unlikely to be the direct proton donor for N4 protonation"*.
Their answer is direct transfer from a bulk water - the route `ringopen_h`
drives.

So the terminal route is the published route in our subclass, and our ionised
Asp92 is the correct state for this step. The relay monitors stay, as hypothesis
i watched rather than a limitation confessed.

**The rule this earns:** subclass is not a detail. B2 and B3 differ in zinc
count, in ligand set and - here - in which species protonates the leaving
nitrogen, so a mechanism transferred from one to the other must say why it
transfers. ¶356 had the subclass written down and used the paper anyway.

## ¶357 - "`ringopen_i`'s energies are comparable with leg 1's 22.71 / 28.01 and with `ringopen`'s 53.03"

**Corrected ¶359, the same day, by reading the engine default instead of assuming
the arm was DFT.** `resolve_qm_level` takes `qm_engine` with a default of
**`"xtb"`** (`src/mcube/qmmm.py:700`), and **no `scan` or `qmmm` section on this
arm sets it**. So `attack`, `ringopen`, `attackmin`, `attackmin_w`, `ringopen_i`
and `ringopen_h` are all **GFN2-xTB**. The running job confirms it: a QM energy
of **-203.67 Eh** for 132 atoms is a tight-binding number, where the def2-SVP
single points on 129 atoms read -5079.94.

**What survives:** `ringopen`'s **53.03 is GFN2 on the same region and the same
Hamiltonian**, so the comparison that the section exists to make - does driving
the proton bring that monotonic rise down - is valid, and it is the only one that
matters for the question.

**What does not:** **22.71 and 28.01 are DFT single points on GFN2 geometries**
(`bar01`/`bar11` at def2-SVP; `sp_tz01`/`sp_tz11` at def2-TZVPD). A GFN2 grid
cannot be set beside them. `ringopen_i`'s stationary points need their own `sp`
pair first, exactly as leg 1 took, and ¶347's **1.563x** GFN2-to-DFT factor
(14.53 -> 22.71) was measured on leg 1 only and is not a conversion to apply.

**The rule this earns:** the level of theory is **inherited and invisible** on
every section here, and ¶356 built a tool that prints exactly that - STATED
against INHERITED - one paragraph before this mistake was made. The report listed
18 keys for `attackmin_w` and **`qm_engine` was not among them**, which was the
answer in plain sight: a key absent from the resolved list is one the LIBRARY
default supplies, and that is the case the report does not yet cover. **Print the
library defaults too.**

## ¶361 - "there are no P1 sections in site.yaml", "`sp.py` always builds an MM system so P1 needs new mcube code", and "P1 was designed at ¶188 and never run"

**All three retracted ¶365, the same day, and all three from one bad habit.**

1. **The sections exist.** `clus_on_xtb`, `clus_off_xtb`, `clus_on_dft` and
   `clus_off_dft` are in site.yaml, and all four are written into
   `CSR_mich/config.yaml` as `sp_clus_*`.
2. **The gas-phase path exists.** `src/mcube/sp.py:110` - *"cluster: a gas-phase
   model, no MM, every atom in the QM region"* - gated on
   `if inputs.get("cluster"):`. The sections set `cluster: true` and
   `sp_engine: xtb|dft`. No new code was ever needed.
3. **It has already run.** Jobs **31738630-31738633**, all four **COMPLETED** on
   2026-11-03, with `cluster/cluster_o1x_{on,off}.pdb` on disk since 22:59 that
   day.

**The cause, which is the part worth keeping.** Both code claims came from
`grep -rniE "gas.?phase|qm_only|no_mm|cluster" src/mcube/*.py | head -20`. The
pattern matched 18 `zero_charges_qm_only` lines in `qmmm.py` plus one in
`exchange.py` - nineteen - and `head -20` cut the listing one line before
`sp.py`. The section claim came from a `grep ... | head -12` that stopped before
`clus_on_dft`. **I then asserted the absence of exactly what my own truncation
had hidden**, and recommended new code on the strength of it.

**The rule this earns, and it is absolute: never assert an absence from a
truncated listing.** `head` answers "what are some of these"; it cannot answer
"are there any". A question of the form *does X exist* is answered with
`grep -c`, or with no pipe at all, and never with `head`.

**What it cost:** nothing in compute, because the user independently declined the
gas-phase work on scientific grounds ("I don't see why you'd do gas phase
tests") and was right for a better reason than either of us gave - it was already
done. What it nearly cost was a code change to mcube that would have duplicated
`sp.py`'s own feature.

## ¶187 / ¶188 and `build-cluster.py` - "negative `dd` means GFN2 stabilises the O1x-bound form, i.e. it over-coordinates"

**The sign is inverted; corrected ¶365** in both `build-cluster.py` and
site.yaml's P1 comment. If GFN2 over-coordinates then E_on(GFN2) is relatively
low, so [E_off - E_on](GFN2) is relatively LARGE and **dd is positive**. Toy
case: GFN2 prefers `on` by 1.0 and DFT by 0.5, so dd = +1.0 - +0.5 = +0.5.

**Positive dd = over-coordination. Negative dd = under-binding.** The measured
value is **-5.92 kcal/mol**, so the conclusion the uncorrected docstring would
have produced is the exact reverse of the truth. This is why a sign convention
gets a worked toy case next to it and not a sentence.

## ¶347 / ¶356 - "leg 1's barrier is 22.71 kcal/mol at def2-SVP and 28.01 at def2-TZVPD", and ¶347's "GFN2 gave 14.53, so DFT is 1.563x steeper"

**Superseded ¶367, closed ¶369, 2026-12-02.** Both barriers were measured at
`scan_11`, which is **GFN2's maximum and not DFT's**. The def2-SVP grid was only
partly scored when 22.71 was quoted; completing it (jobs 34018940/41/42/43) gives
a clean single top one point further along:

    scan_00 -0.033   scan_01 0   scan_10 +19.933   scan_11 +22.706
    **scan_12 +24.535**   scan_13 +22.955   scan_14 +19.844   scan_15 +15.306

**So the def2-SVP barrier is 24.535 and the def2-TZVPD barrier is 30.133**
(`tz12` against `tz01`, job 34026546). 22.71 and 28.01 were **lower bounds**, and
both were quoted as the barrier - 28.01 in a heading. The +2.12 the top gains
from scan_11 to scan_12 at def2-TZVPD tracks the +1.83 the def2-SVP series gives
for the identical move, which is the check that makes the replacement pair
believable rather than two unrelated numbers.

**And ¶347's "1.563x steeper" is withdrawn as a framing, not merely as a
conversion.** ¶357's entry above already says it "was measured on leg 1 only and
is not a conversion to apply"; that was too generous. The two methods put the
maximum at **different geometries**, so 22.71/14.53 is a ratio of two numbers
measured at two different points and is not a ratio of anything. What is
measurable is the DFT-minus-GFN2 difference point by point, and it **grows**
along the path - +6.17, +8.18, +10.74, +11.91, +14.45 - so no single factor
exists to quote
(`claims/gfn2-and-dft-disagree-about-where-the-maximum-is.md`).

**The lesson, which is ¶342's in a new place.** A maximum read off a partly
scored grid is a lower bound, and it was reported as a barrier twice, one basis
apart, because the grid's shape was assumed from GFN2's. Score the neighbours
before quoting a maximum.

## ¶364 - "the metal fit leaves ONE contact under 2.0 Å where the pocket fit left thirty"

**Retracted ¶373, 2026-12-02, by re-running ¶364's own script on ¶364's own
inputs.** The real counts are **metal 28, pocket 30**.

    basis    ¶364 recorded    actually reports
    metal        **1**              **28**
    pocket        30                  30

The pocket number is right; the metal number is wrong by a factor of 28. The
clash-counting code at `a0a6746` is **byte-identical** to the current code, and
the geometry reproduces ¶364's table exactly (Zn1-O01 2.237, Zn1-O2x 2.859,
Zn2-N1x 5.444, O01-C4x 3.481), so this is not a code change and not a different
superposition - the number was simply recorded wrongly.

**What it cost: the argument ¶364 said was decisive.** That entry opened by
saying ¶363's reasoning "was right but it understated the case", and the case it
added was this contact count - *"it leaves **one** contact under 2.0 Å ... where
the pocket fit left **thirty**"*, and *"with one clash instead of thirty, the
pocket evidently accommodates the ligand anyway, so the trade cost much less than
¶363 feared"*. **All of that is void.** 28 against 30 is no difference, the
pocket does not "evidently accommodate the ligand", and the cost ¶363 feared -
whole-chain CA RMSD rising to 3.609 Å against the pocket fit's 0.886 - now stands
with nothing offsetting it.

**What survives, and why the decision does not change.** The metal basis still
wins on the only comparison ¶363 made the choice on: the catalytic zinc lands
**0.289 Å** from the crystal's Zn1 against the pocket fit's 1.692 Å, and
**Zn1-O01 is 2.237 Å** against 3.053 - a chemically sensible hydroxide distance
against one that is not. A barrier is more sensitive to the Zn-nucleophile
distance than to where the R2 tail sits, which was ¶363's argument and is
untouched. The user's decision ("Metal site", 2026-12-01) stands; what changes is
that it rests on ¶363's reasoning alone, not on a clash count that favoured it.

**And the single worst contact is real:** `C:1:mer:C1x` against **Pro190 HD2 at
1.39 Å** is the shortest of the 28 and is correctly described in ¶364. It was
never the only one.

**The lesson is ¶342's and ¶361's together.** A number that makes a decision look
easy is the one to re-derive before writing it down, and this one was never
re-read against the script's own output. 28 and 1 do not resemble each other;
nothing but a transcription would produce it.

## The double mutant's improved catalysis as a refutation of "Asp92 on Zn1 interferes with hydrolysis"

**Retracted ¶374, 2026-12-03, as a category error.** The claim node
`asp92-on-zn1-interferes-with-hydrolysis` carried a standing `refuted by` edge
from `restoring-the-zn2-site-drastically-improves-catalysis`, and its part 5
called it "the serious one": the Q121H/K226H double mutant is *"exactly the
construct where Asp92 becomes a true bridging ligand at 1.95 Å"* and it
*"drastically improves the catalytic efficiency to a level comparable to that of
other B3 MBLs"*, so a carboxylate on a metal was taken to be demonstrably
harmless.

**Measured in that construct on 2026-12-03 (`dmCSR_2metal.pdb`), Asp92 is
1.92 Å from Zn2 and ~4.4 Å from Zn1.** It is not on Zn1. The claim is about the
aspartate occupying a coordination position on the **catalytic** zinc; the mutant
puts it on the **other** metal, which is the state the claim calls good. A better
enzyme with the carboxylate parked away from Zn1 is **consistent** with the
claim and cannot be a counter-example to it.

The error was treating "the aspartate on a metal" and "the aspartate on Zn1" as
one state, which the word *bridging* made easy - in a two-metal site the
carboxylate bridges both, but the claim is about a mono-zinc site where there is
only one metal to be on. The edge is removed from both nodes with the reason
recorded on each.

**What stays refuted, and where.** The same observation does refute the
**thesis's** original clause - *"allowing MBL activity"* - because a better
parker giving a better enzyme means the lysine is not what makes CSR-1 work.
That edge is kept on `thesis-lys226-restrains-asp92-in-place-of-zn2`, which was
reworded the same day to the parking formulation (¶374): the aspartate's
affinity is for Zn2, the job is to park it away from Zn1, and the Krco result is
a **bound** on how good an ammonium is at that job rather than a counter-example
to it.

**And a second, separate thing was never in the literature at all.** It was put
to me on 2026-12-03 that Asp92-on-Zn1 inhibiting activity is known from the
published work. It is not. `asp120-mutants-lose-activity-in-b1-and-b3` measures
the cost of **removing** the aspartate (10 to 10^4-fold in kcat, B1 and B3)
under the explanation that it positions **Zn2**. No published study puts Asp120
on Zn1, because every other MBL has a Zn2 holding it. The claim has to be
demonstrated, and what stands in the way is a second reactant rather than a
method: there is no Michaelis complex in this project with Asp92 on Zn1 and the
substrate still bound, so one has to be constructed. **¶374 called constructing
it "restraint laundering" and ¶375 withdraws that** - laundering is a chosen
restraint becoming a detected one, and a declared, symmetric counterfactual is
not one.

**What it cost: nothing yet, and that is the point of catching it now.** The
edge made the load-bearing conjunct of the thesis look refuted while it was only
untested, and the node stayed `open` either way, so no number and no decision
rests on it. The user's priority (2026-12-03) is to prove this claim because it
is what justifies the R-Q-K site existing; it would have been argued against a
refutation that does not apply.

## ¶369 - "hypothesis iii's coordinate FAILED: two adjacent `ringopen_h` points 0.12 Å apart differ by 70.6 kcal/mol, so the system dropped into another state"

**Retracted ¶380, 2026-12-04, by reading the two structures.** The step is real
and its interpretation was exactly backwards. At i2=0 the points are i1=9
(C4x-N1x 2.5612 Å, +47.881) and i1=10 (2.6806 Å, **-22.739**), and the water
coordinate is untouched at 2.5956 Å throughout. What changed is that **H03
transferred from O01 to N1x**: O01-H03 goes 0.971 -> 3.606 Å and N1x-H03 arrives
at 1.007 Å.

**That is not an instrument failure. It is the reaction** - and specifically it is
**Kalita's hypothesis ii on L1**, *"the formed C6-carboxylic acid transfers its
proton intramolecularly to N4"*, occurring unforced, after cleavage, with the
O-C-N angle free, in our own system. ¶369 called it a dropped state and threw the
surface away.

**And the surface ¶369 kept does not contain that transfer at all.** ¶380 measured
`ringopen_i` at 14 grid points: H03 leaves O01 at the first step of coordinate 2
and goes to **O4x, meropenem's own C3 carboxylate**, never to N1x until i2=5. So
¶369's two conclusions are both inverted - *"the construction is sound and the
failure is specific to the relay coordinate"* has it the wrong way round.

**The rule this earns, and it is a general one for mcube.** `ringopen_i` had *all
72 points converged and no energy step anywhere*, and that is exactly how the
carboxylate hop passed unseen: **a state change that LOWERS the energy is
invisible to an energy-continuity check.** ¶369's own 70.6 was also a drop, so
the two events differ in size and not in kind. A scan's points must be checked
for *what the driven atom is bonded to*, not only for convergence and continuity.
Nothing in the pipeline does that today.

## ¶374 / ¶378 - "`rbar11` is leg 2's relaxed basin", and every leg-2 energy quoted against it

**Retracted ¶380.** `rbar11` is `scan_01_01`, where H03 sits on **O4x** at
0.971 Å - the substrate's carboxylate - not on O01 and not on N1x. ¶374 named it
"the basin", ¶378 referenced all six row energies to it, and both were comparing
real species against an intermediate nobody had identified.

**The energies themselves are untouched** - the four `[DONE]` jobs passed every
pre-registered check and ¶317's identity - so this is a relabelling, not a
recomputation. What survives is stated in `state.md` §4z: ΔE(O01-H -> N1x-H) =
**-18.217** at C-N 1.605 Å, and the O4x -> N1x step at **+3.825**. What does not
survive is "the proton transfer is downhill by 9.609", which measured O4x-H
against N1x-H.

**What it cost:** ¶378 and ¶379 were both written on it, and ¶379 built a thesis
argument on top ("the published order exists because Zn2 stabilises the anion;
we have no Zn2, so the proton need not wait"). That argument was about a
transfer the grid never performed.

## ¶379 - "the route agrees with the literature and the ORDER is ours alone, which the thesis predicts"

**Retracted ¶380, the next day.** Both halves fail on the geometry read.

The **route** our grid computed is not Kalita's: it is a relay through the
substrate's C3 carboxylate, which no source proposes. And the **order** is not
ours alone - `ringopen_h` performs the published order (cleave, then protonate)
unforced at C-N 2.6806 Å, in this project's own files, and had done so since
2026-12-01.

**The "no Zn2, so the proton need not wait" inference is withdrawn with it.** It
was reasoning from a computed result to a mechanism, where the computed result
was a mislabelled reference. The thesis may still predict something here, but
not from this.

**The rule this earns:** ¶379 answered "is this consistent with the literature?"
by comparing *numbers and orderings* without checking *what species the numbers
belonged to*. A consistency argument needs the structures, not the profile.

## ¶382 - "WT 1 is ALA and DM 16 is SER, so the correspondence has to be established and not inferred"

**Retracted ¶383, 2026-12-07, by comparing the two chains properly.** The
premise is true and the conclusion does not follow. ¶382 compared the **first
residue of each file** - WT position 1 against DM position 16 - and read their
disagreement as evidence that the mapping was unknown. DM 16 is not WT 1's
counterpart; it is WT 16's. Compared number against number, the mutant crystal
is **already in our numbering**: 257 of 259 residue types identical at shift 0,
the two differences being the mutations themselves (ours 93 GLN->HIS, ours 226
LYS->HIS), and the next-best offset -8 at 28/259. The mutant lacks residues 1-15
and 275, which is what a crystal that does not resolve its N-terminus looks
like.

**What it cost:** five days. ¶382 handed the arm back for a user decision on the
strength of this, and the decision had already been taken on 2026-12-02 and
implemented in `build-mutant.py` and `dm-config.py`. What was actually wrong was
three mechanical things - a stale upload, a missing `import os`, and a
left-justified atom-name field.

**The rule this earns:** compare the same residue number in both files, never
the first residue of each. And before reporting a decision as outstanding, read
the code that would implement it - ¶382's own two scripts already carried it.

## ¶382 - "resolving 86 duplicated atoms is a structural decision, not a mechanical one"

**Retracted ¶383.** It would be, with no rule. `build-mutant.py`'s `read_pdb`
docstring already states one - highest occupancy, altloc letter as tie-break -
and `dmCSR_2metal.pdb` supplies the occupancies: ours 82 (crystal Arg81) altloc
A 0.83 against B 0.17, ours 120 (crystal Arg119) A 0.45 against **B 0.55**. The
build keeps the higher-occupancy conformer in both, so the tie-break never ran
and the choice is the crystal's. Mechanical, and already made.

## ¶381 - "the increments flatten 5.91 / 3.40 / 1.98, so the row approaches a plateau and the proton transfer caps it rather than a maximum being passed"

**Retracted ¶384, 2026-12-07, by scoring the row at def2-SVP.** The flattening
is GFN2's. Against `hbar00`, DFT gives i1=8 **+48.129** and i1=9 **+60.318** - an
8 -> 9 increment of **+12.188** where GFN2 gave +1.984 - so the row is climbing
steeply at the point GFN2 placed on a plateau. GFN2 understates i1=9 by 12.4
kcal/mol.

**What follows from the retraction.** The five-point bracket was chosen on the
plateau reading, to span a maximum expected at i1=8, 9 or 10. With no plateau,
the five points **bound the maximum from below and do not contain it**: the
transfer happens inside the single 0.1194 Å step from i1=9 to i1=10, across
which DFT falls 102.982 kcal/mol, and no structure exists between them. +60.318
is a lower bound.

**The rule this earns:** a *shape* read off the cheap surface - a plateau, a
flattening, a single maximum - is no more transferable to DFT than a *value* is.
¶378's rule said a DFT barrier may only be read from a grid scored at DFT; this
extends it to the argument about where to put the points.

## ¶378 - "the grid origin `scan_00_00` would tie the row to the chain `attackmin` -> `ringopen` point 0", read as making leg 1 and leg 2 comparable

**Retracted in part ¶384, 2026-12-07, by scoring it.** `rbar00` did supply the
common point and it does put leg 2's row on a real reactant - that half holds,
and ¶378's row re-referenced is in ¶384. What does not hold is the comparability
the tie was wanted for. `bar15` and `rbar00` are the **same chemical species**,
the tetrahedral intermediate, on the same Hamiltonian, and they differ by
**-21.818 kcal/mol**: `bar15` is a restrained point of `scan_attack`, `rbar00`
descends from `qmmm_attackmin`, the free QM/MM minimum of that same point, and
site.yaml records them 0.004 Å apart along O01-C4x. The gap is relaxation of the
other 480 active atoms.

**So the junction between the legs carries a 21.8 kcal/mol step that is not
chemistry**, and a combined profile drawn through it would be reporting that step
as mechanism. Leg 1's +24.535 and leg 2's internal numbers are untouched; what is
barred is subtracting across the two grids.

**The rule this earns:** two energies are comparable when they share a
Hamiltonian **and a relaxation level**. Checking `same_as` catches the first and
is silent on the second, because the second lives in the provenance of the
`pdb_file` and not in any key.

## ¶384 - "bracketing it needs a finer grid along C4x-N1x between 2.5612 and 2.6806 Å"

**Retracted ¶386, 2026-12-07, from ¶380's own measurement.** Every energy ¶384
reported stands; what does not stand is the probe it named, and the reason is
in the record three days earlier.

**The grid does not drive the coordinate the event runs along.** The row is on
`ringopen_h`, whose two driven coordinates are C4x-N1x and **the DONOR WATER's
proton** - `atoms2: [D:2550:H1, C:1:N1x]`. Meropenem's own acid proton **H03 is
in the QM region and driven by nothing**. ¶380 measured what the i1=9 -> i1=10
step is: H03 leaves O01 (**0.971 -> 3.606 Å**) and arrives at N1x (**1.007 Å**),
while C4x-N1x moves **0.1194 Å** and the water coordinate is untouched at
2.5956 Å. The event therefore spans **2.635 Å on a coordinate this grid does not
drive** and 0.1194 Å on the one it does.

So a finer C4x-N1x spacing cannot bracket it. **Nothing in the grid decides when
H03 goes over** - each point's optimiser does, starting from the previous point's
geometry - so halving the spacing moves the jump to some other step and
reproduces the same discontinuity at higher density and higher cost. And because
`scan` is GFN2, every new point would need its own def2-SVP `sp` (~2 h x 64
cores) before anything from it could be quoted at all (¶381).

**The rule this earns.** Refine the coordinate the event **runs along**, not the
coordinate it was **found in**. A 2-D scan reports a discontinuity in the index
it happened to be stepping, which says where the event was noticed and not what
moved; only the structures say what moved. ¶384 had those structures - ¶380 read
them - and wrote a next step without re-reading its own grid's `atoms2`.

**What survives of ¶384's paragraph.** "+60.318 is a lower bound on the row's
maximum and nothing here is the top" stands, and so does the reason: no
structure exists between the two points. Only the prescription is withdrawn.

## ¶387 - "Leg 2 never got its NEB. That is a fair criticism of the work and not of the method"

**Retracted ¶388, 2026-12-07, from `site.yaml` and `state.md`.** Both halves are
false. **`step2` IS leg 2's NEB** (`site.yaml:2443`, `stage: neb`, 12 images,
idpp, `actradius: 9`, `maxiter: 300`) with **`saddle2`** (`stage: ts`, `tsopt` +
`freq` + `irc_method: mode`) behind it, so leg 2 has the whole chain written -
NEB, TS, frequencies, IRC. And it has not run for **three recorded reasons**, the
strongest of which ¶387 then went on to propose as if it were a new idea:

  1. **¶341: there is no product to NEB to.** `ringopen` climbs MONOTONICALLY
     0 → 53.03 kcal/mol over C4x-N1x 1.4855 → 2.80 Å and is **still rising at
     the last point**. No interior maximum, so no product basin.
     `scan_SET_FROM_CSV.pdb` stays unset and `saddle2` is blocked on the same
     fact.
  2. **¶311/¶314: the product endpoint is a CONSTRAINED scan point**
     (`scan_ringopen/scan_11.pdb`), not a free minimum, so the restraint's own
     energy would enter the barrier.
  3. **¶317's artefact: that file was made at `actradius` 8 and `step2` is a 9 Å
     path.** `region_check.py --strict` still FAILS it, and `state.md` says the
     FAIL is *"moot rather than fixed. Do not relax the check to hide it."*

Nor was NEB untried. **`step1` was submitted twice and failed twice** - 33319693
hit ASH's `maxiter=100` at iteration 99 with dE still falling (¶330), and
33404655 at `maxiter: 300` was **CANCELLED at iteration 163** (¶335). *"Endpoints
were proven to 0.051/0.063 kcal/mol - the endpoints were never the problem."*

(¶311 carries its own retraction in this file, on the unrelated code-server-pane
claim. The tetrahedral-intermediate and scan-point findings cited here are live.)

**Rule earned: a concession is a claim, and takes the same checking.** ¶387
conceded a criticism of the work without grepping `site.yaml` for the stage or
`state.md` for its status row - the one place that would have shown the sections
exist, the jobs were submitted, and the blockers were measured. Conceding
flatters the person correcting you, which is exactly why it slips past the check
an assertion would get.

**Second rule, and ¶337 earned it first:** *"Reading a section's config proves
nothing about whether its code runs."* ¶387 read four `neb` and four `ts`
sections and inferred from their existence that the capability was available and
merely unused. `ts` had in fact **never run at all** before 2026-11-24, because
`ts.py` used its `result` dict eighteen lines before creating it and every
submission died in under a second with `UnboundLocalError` (¶337, fixed in
a2fb1dd).

**What survives of ¶387.** The sequence - scan for the topology and the minima,
then NEB, then DFT on the saddle - stands, and ¶341 is a better argument for it
than the one ¶387 gave. So does everything about the precedent, `ringopen_d`
itself, and the scan-versus-sampling cost argument. Only the claim that leg 2's
NEB was never written, and the concession built on it, are withdrawn.

## ¶387 / ¶388 - "the sequence is `ringopen_d` at GFN2, then `neb`/`nebts` for a saddle with a frequency, then def2-SVP on that saddle"

**Retracted ¶389, 2026-12-08, from ¶336 - the user's own decision.** There is no
NEB step in this project's route and has not been since **2026-11-24**, when the
user chose **"Yes, scan then ts"** and ¶336 abandoned the NEB. ¶387 proposed the
NEB as the fix for a gap that did not exist; ¶388 corrected that claim **and
repeated the same wrong sequence inside its own correction.**

**The route is `scan` → `ts`, and leg 2's `ts` section is already written and
already waiting.** `saddle2` (`site.yaml:2632`): `tsopt: true`, `freq: true`,
`irc_method: mode`, 129 QM atoms, `actradius: 8` locked to `saddle1` through
`require.same_as` with `actradius` deliberately NOT excepted. Its `pdb_file` is
`scan_ringopen/scan_SET_FROM_CSV.pdb`, an invalid path on purpose, so
`sections.py` refuses the section until leg 2 has a maximum to name - and
¶336's comment says why in terms that apply exactly to what ¶387 proposed:
*"`neb_step2/saddlepoint.pdb` became [a path pointing at a lineage existing in
no run directory while looking valid] when the NEB was abandoned. A path that is
obviously wrong is safer than one that is quietly wrong."*

**Nothing has changed since ¶336 that reopens the NEB.** ¶335's trace is not an
iteration-count problem: dE floored at 3.913 at iteration 122 and then CLIMBED
for forty iterations, dS grew 6.74 → 14.11 and never settled, and **MaxF_CI never
came within 6× of its 0.0260 tolerance in 163 iterations**. ¶332's diagnosis -
the 665-atom active region's MM surface is rugged enough that twelve
independently optimised images cannot stay in one basin - is untouched, and
¶318/¶319/¶330/¶331 had already closed every endpoint and radius defect:
*"the endpoints were never the problem."* ¶334's survey stands too, including
**zero MBL mechanism papers using NEB at all** - and ¶387's own literature
search added none.

**Rule earned: a correction must re-read its subject for more than the error it
set out to fix.** ¶388 grepped `site.yaml` for whether `step2` existed, found it,
and stopped. One more grep - for what the user had DECIDED about it - was the
whole answer, and it was four lines from the text ¶388 did read. A correction
that inherits the surrounding frame of the thing it corrects will re-ship the
rest of its errors with a new entry number on them.

**¶386's option 2 goes with them, and it carries a SECOND error that does not
depend on ¶336 at all.** It reads: *"`nebts` optimises the climbing image with
a partial Hessian and is **the only route in mcube to a frequency**."* That is
simply false. **`ts` is the route to a frequency** - `tsopt: true`, `freq: true`,
`irc_method: mode`, with `ts.py:157` taking `hessatoms = hessian_atoms or
qm_atoms` - and it is what `saddle1` and `saddle2` are built on. ¶386 wrote a
list of options without checking what the stage beside the one it recommended
actually does.

**What survives.** `ringopen_d` itself, the precedent, the DFT-sampling cost
argument, and the SHAPE of the sequence - a surface first, then a stationary
point, then DFT. Only the middle step changes, from `neb` to `ts`, which is what
it already was. ¶386's options 1, 3, 4 and 5 are untouched.

## ¶387 / ¶390 - "`ringopen_d`'s i2=0 row IS the stepwise path whose points `hbar00`/`hbar08`-`hbar11` already carry def2-SVP energies"

**NARROWED by ¶393**, measured 2026-12-08 from the running job's own
`scan_energies.csv` against `ringopen_h`'s.

**True for i1 = 0..7**, where the two rows agree to 0.18 kcal/mol or better and
point 0's absolute energies agree to 3.1e-7 Eh. **False from i1 = 8**, where
they differ by **17.110 kcal/mol** - different structures, both GFN2 - because
the two sections pin different second coordinates and `ringopen_h`'s held the
system out of a lower basin. The def2-SVP points sit at i1 = 0, 8, 9, 10, 11
(¶384), so **only i1=0 is shared** and the reuse buys nothing at the points it
was invoked for.

**What survives.** `ringopen_d` itself; the 132-atom region (¶207 IS satisfied,
which is what makes the gap a geometry result rather than a two-surfaces
artefact); and +48.129 / +60.318 as the benchmark the concerted path must beat,
since that needs one surface and not one geometry. Withdrawn: `hbar08`-`hbar11`
as points ON `ringopen_d`'s grid, and any Δ-correction built on them.

## ¶283 - "the carbonyl is off the metal, with Arg90 polarising it at 2.98 A instead", "the arginine's role is carbonyl polarisation"

**POSE-BOUND, narrowed by ¶397 on 2026-12-10.** The 2.984 A contact is real and is
measured on the **crystal-derived pose**, whose ligand is 7UHI's MX0 - hence the
`O1`/`N1` atom names, which are not our `mer`'s `*x` names. That pose has
**Zn-O1 = 3.153 A**, ¶283's own number: the carbonyl is off the metal there, which
is the condition under which an arginine can hold it.

**In the lineage that produced every barrier it is the METAL that holds the
carbonyl.** Measured over 112 optimised structures: Zn-O2x **1.86-2.24 A**, Arg90
NH1-O2x **5.140-6.547** on the route and 3.776-6.547 over all 96 ring-opening
frames, with Arg90's actual substrate contact being **O1x at 3.243-4.582 A**.
`aspxtb8_nowat.pdb` contains only `mer`, verified, so the two sets of numbers are
two different ligands in two different poses and not a disagreement about one.

**Do not quote "Arg90 polarises the carbonyl" as a property of CSR-1.** It is a
property of a pose in which the metal has let the carbonyl go.

**What survives.** The node's negative half - Arg90 cannot reach the leaving
nitrogen - is confirmed far more strongly than ¶283 could: NH1-N1x **6.990-7.786
A** across all 112 structures. And ¶397 supplies the role ¶283 was reaching for,
measured on the route: Arg90 closes 1.385 A onto **O01** in the step that makes
that oxygen anionic, which is ¶395's -10.630 kcal/mol, and is through-space rather
than a contact.

## ¶190 - "Arg90, Lys226, Arg229 and Gln93 all go to MM, so the RQK set can be decomposed by charge deletion as one set"

**NEVER APPLIED TO THE LIVE LINEAGE, and the headline reads as though it were.
Added ¶395, 2026-12-10, after the headline's reading was quoted to the user as a
statement of fact.**

¶190 is a **decision**, not a state of the config. It wrote `charge: 0` and the
cation-free region onto nine **product-lineage** sections - `prodqm`, `prodopt`,
`recombine`, `expel`, `pstep1`, `pstep2`, `psaddle1`, `psaddle2`, `wtqm`.
**¶191, the next entry, killed that lineage**: the substrate dissociated over
100 ns, and `prodqm` and `wtqm` were never submitted. The Michaelis family that
carries every piece of live work never received the decision, so as of
2026-12-10 `*qmreg_michrks` (129) and `*qmreg_michrks_w` (132) **both still
contain `90: ARG, 226: LYS`**.

**Why that cost something.** ¶190's own body says charge deletion *"cannot reach
a residue that is already quantum"*, so with the live region unchanged only
Gln93 and Arg229 were ever measurable - which is exactly what ¶190 reports. But
`rqk-cations-replace-zn2-electrostatically` carried the **headline's** reading,
"all four of R, Q, K and Arg229 are in MM as of ¶190", as current fact, and that
paragraph was read out to the user on 2026-12-09 as evidence that the central
hypothesis's decisive test was blocked only on a reaction coordinate. It was
blocked twice. **A node citing an entry is not that entry.**

**What survives, which is the whole entry minus the tense.** The decision itself
is sound and ¶395 finally applies it to the Michaelis lineage, as the new region
`michaelis_s_w` at charge 0. ¶190's two numbers stand as single-geometry QM-MM
interaction energies - Gln93 **-0.87**, Arg229 **+44.34** - together with
¶190's own warning about them: *"an absolute QM-MM interaction at one geometry is
not a catalytic contribution, which is the error Arg229's +44.34 would be if
quoted as one."* So does ¶190's requirement that the deletions run at **both**
ends of a coordinate, which ¶395 is the first run to satisfy.

## ¶380 / ¶381 - "the donor question is answered and the cost has moved entirely onto the cleavage", "the cost is the cleavage, not the protonation"

**INVERTED by ¶394**, on the surface ¶380 itself asked for: *"A surface in
C4x-N1x against O01-H03 is what would settle it."* `ringopen_d` is that surface,
it completed 2026-12-09, and it settled it the other way.

**The donor stands** - H03 from O01, unchanged and now confirmed on a second
grid. **The ORDERING and the COST ATTRIBUTION do not.** ¶380 read the proton as
moving only once C4x-N1x passed ~2.68 Å and concluded the price was the
cleavage, at 47.881 GFN2 / +60.318 def2-SVP. Driving `O01-H03` directly puts the
proton on N1x at **C-N 1.4861 Å, the amide intact**, for **>= 20.60 kcal/mol**,
after which the ring opens with no interior maximum. The cleavage-first ordering
was an artefact of no grid ever driving that proton, which ¶380 said in its own
last paragraph.

**Consequence for ¶381.** *"The ~48 kcal/mol climb is the cost of separating
charge with nothing to stabilise it"* describes the cleavage-first row
correctly and **is no longer the enzyme's cost**, because on the cheaper route
the charge is never separated: Zn-N1x is 3.901 Å at the reactant and **3.651 Å
at the top of the climb**, where ¶381's row had 4.832. *"That is the thesis's
structural claim, measured"* therefore overstates it - the metal's retreat is
real on that row and is not the rate-limiting physics.

**What survives.** The donor; the Lys226/Asp92/Ser186 distances in ¶381, which
are measured and unaffected; and the thesis, which is about **positioning Asp92**
and is helped rather than hurt - see ¶394. **Not yet established:** that
protonation-first really is cheaper, because both numbers are GFN2 and ¶384
measured GFN2 understating this surface by 12.4 kcal/mol.

## ¶394 / ¶395 - "¶394 predicts both ~0", this project's own pre-registered prediction for the charge-deletion decomposition

**WRONG ON BOTH, measured by ¶398.** Arg90 reads **-10.630 kcal/mol** and
Lys226 **+6.632** - wrong in magnitude on the first and **wrong in sign** on the
second. The prediction was mine, pre-registered in ¶395 beside the hypothesis's
own, and recorded here rather than left inside the entry that made it.

**The reasoning that failed, because it will recur.** ¶394 observed that neither
cation is in contact with anything that changes along leg 2's step and inferred
that neither contributes to it. **Distance is not contribution.** Arg90 never
comes closer than 5.221 Å to O01 and still supplies -10.6 kcal/mol, through
space, by closing 1.385 Å onto that oxygen in the step that makes it anionic
(¶397). A field falls off as 1/r and a contact criterion does not.

**What survives.** ¶394's structural findings are untouched: H03 reaches N1x
with the amide intact, no anionic nitrogen is formed on this route, and Asp92 and
`D:2550` are idle along it. The half-prediction that the ANIONIC-NITROGEN leg of
the hypothesis has nothing to act on also survives - what fails is the inference
from that to "both cations read zero".

## ¶384 - "GFN2 understates THIS surface by 12.4 kcal/mol", used as the direction of GFN2's error

**NOT A DIRECTION, measured by ¶398.** On the i1=0 column at the same level
(wB97X-V/def2-SVP, `*qmreg_michrks_w`, 132 atoms) the def2-SVP minus GFN2
difference runs **-2.644 at i2=1, +5.166 at i2=2, -7.987 at i2=3**. The error is
signed both ways within a single column, so it cannot be removed by an offset,
and it **misranks two adjacent points by 10.366 kcal/mol**.

**What survives.** The 12.4 kcal/mol itself, as one measured difference at one
geometry (i1=9), and the use ¶394 made of it - that a GFN2-only ordering is
*indicated and not established*. What must not be carried forward is the
sentence's shape: "GFN2 understates" is not a property of this surface.

## ¶394 / ¶395 - i2=3 as the top of the i1=0 column, and ">= 20.60 kcal/mol" as the cost of the protonation route

**SUPERSEDED by ¶398.** At def2-SVP the column maximum is **i2=2 at 22.978
kcal/mol** and i2=3 sits **10.366 below it**, at 12.612. GFN2 had the
proton-arrived geometry highest; DFT has the in-flight geometry highest, which is
where a proton transfer's maximum belongs.

**Consequences.** ¶395 chose `scan_03_00` for arm B *"at the maximum
(+20.599)"*; it is not the maximum, so ¶398's decomposition is of the
reactant-to-proton-arrived step and **not of the barrier**. And ¶394's *">=
20.60"* is not the route's cost: neither 20.599 nor 22.978 is a transition-state
energy, because the i2 = 2->3 step crosses a **1.434 Å discontinuity** in
H03-N1x and the saddle is inside it, off the grid.

**What survives.** That the proton goes first with the amide intact; that a
maximum exists on the column at DFT, which ¶394 could not say; and the GFN2
ordering 20.599 vs 42.311, which is a like-for-like comparison ¶398 does not
touch.

## ¶284 - "3.00 A with the lysine present, 4.12 A with it gone", and the conclusion that the Zn2 aspartate is CLOSER to the M1 metal when the lysine is there

**WITHDRAWN BY ¶285, AND MISSING FROM THIS FILE UNTIL ¶399.** ¶284 obtained the
3.00 A by **superposing metal-bearing 6NC5 onto metal-free 6DN4** and reading the
distance from the transplanted metal. Measured in place the distance is
**4.20 A** (6NC5) / **4.12** (`refine_16`) / **4.28** (6DQH) - see
`the-zn2-aspartate-is-42-angstroms-from-the-m1-metal-with-or-without-the-lysine`,
which states the withdrawal in its own body. **It is the same instrument ¶184 was
voided for**: a metal carried between lattices by superposition.

**Why this entry exists, and it is the point.** The withdrawal was recorded in
one node's prose and **nowhere else**. The retracted number stayed live, bolded,
in a different node (`neither-aspartate-coordinates-the-metal-in-our-own-
crystals`, `supported` / `experimental`) and in that node's own H1, with **no
`refutes` edge between the two**. Check 2 needs a supported refuter, check 4
needs an entry in this file, and neither existed, so **the validator reported
"No findings" for five weeks across a live contradiction between two
`experimental` nodes.** A correction is not recorded until it is an index row
here AND an edge in the graph.

**What survives, and it is most of the node.** The in-place measurements are
untouched and good: in `refine_16` the Zn2 aspartate is **4.12 A** from M1 and
Ser186-as-Asp **4.13**, in `refine_12` **4.23**, and where a canonical M2 exists
it takes a metal of its own at **2.06-2.13 A**. So *neither aspartate coordinates
the M1 metal in either original* stands. The **comparative** claim does not, and
the confound ¶284 itself flagged - `refine_16`'s second metal is engineered -
was always the better reason to doubt it.

## ¶397 / ¶398 - "the sign of each contribution is the sign of its motion relative to the charge that forms", and Lys226's +6.632 explained by its retreat from O01

**WRONG INTERVAL, corrected by ¶399.** The charge-deletion difference spans
**i2 = 0 -> 3**. ¶397's contact table is annotated for the **2 -> 3** sub-step,
and ¶398 used those annotations to explain the 0 -> 3 quantity. Over the interval
actually decomposed, **both cations CLOSE on O01** - Arg90 by **1.686 A**,
Lys226 by **0.527 A**. Lys226 does not retreat from that oxygen at all.

**So the motion-sign rule is void** and the mechanistic account of **+6.632** is
withdrawn. A naive monopole sum over Lys226's two dominant contacts returns the
**wrong sign** (-4.4 kcal/mol for the Asp92 bridge, +8.5 for the substrate
carboxylate), so no cause is attributable from these data.

**What survives.** All ten energies and all four dE values, re-derived twice:
Arg90 **-10.630**, Gln93 **-3.807**, Lys226 **+6.632**, Arg229 **+2.303**, sum
-5.503, reference -2.207. The **opposition** between the two cations is an
arithmetic fact about the measurement and is unaffected. Arg90's account also
survives, because it closes on O01 over either interval. What is gone is any
structural story for the lysine's sign. The one observation that matches it is
that Lys226's field is **-91.986 kcal/mol**, dominated by a **2.640 A** bridge to
a **quantum** Asp92 that lengthens 0.096 A across the step - a 7% erosion, not a
story about O01.

## ¶398 - "Settled: a barrier exists on the protonation column at def2-SVP (22.978)", and i2=2 as the column maximum

**WITHDRAWN BY ¶399.** `hop` (¶384) drives the **same** coordinate, C:2:O01 to
C:2:H03, and in the overlap it and `ringopen_d` are the same geometry family
(at 1.2824/1.2931 A: H03-N1x **2.548** vs **2.564**, O01-C4x 1.410 vs 1.395,
O01-N1x 2.466 vs 2.451), agreeing to **1.4 kcal/mol** within each scan's own
reference. hop then continues on that branch to **+27.027 at 1.3868** and
**+33.965 at 1.4912 with the proton still on O01**. `ringopen_d` skips
1.2931 -> 1.4545 in one step and lands on the **transferred** branch (H03-N1x
**1.130**).

**i2=2 and i2=3 are therefore on DIFFERENT BRANCHES**, exactly as ¶384 said of
hop's own points 5 -> 6. Neither 20.599 nor **22.978** is the top of anything;
22.978 is the last sampled point on a branch that was still rising. ¶398(d)
nearly said this - *"neither is a transition-state energy"* - and ¶398(a) and
its ledger line undid it.

**What survives, and one thing is strengthened.** The def2-SVP energies
themselves (0.000 / 1.079 / 22.978 / 12.612) and the finding that **GFN2
misranks i2=2 against i2=3 by 10.366 kcal/mol**, which is now better explained -
they are two branches, not two points on one curve. **Leg 2's barrier is
unmeasured and >= 22.978.** The protonation-first ordering is **not refuted** -
¶207 forbids setting hop's 33.965 against `ringopen_d`'s 42.311 - but it is **no
longer indicated**, because its 21.7 kcal/mol margin is measured against a
maximum that was never sampled.

## Kalita et al., ACS Catal 2026, 16, 21177 - cited throughout as the L1 precedent for meropenem-like chemistry

**THE SUBSTRATE IS FAROPENEM, A PENEM. Established ¶399**, from the University
of Bristol research portal and the ACS title: *"Hydration Changes are Essential
for Efficient Breakdown of **Faropenem** by the L1 Metallo-β-lactamase"*. The
volume, issue, pages and authors in our citation are correct; **the substrate was
never written down in this project**, and meropenem was assumed.

**Why it bites.** ¶357 retracted ¶352 and ¶356 on this paper and earned the rule
*"subclass is not a detail"*. Substrate class is not either. Faropenem's reaction
yields *"alternative enamine and imine products"* on the paper's own abstract,
and the paper presents carbapenems as an **extrapolation** - *"a framework for
understanding hydrolysis of other carbapenems with similar binding modes"*.

**And the mechanism we cite it for may not be its mechanism.** The accessible
abstract's headline is that **a water molecule diffuses into the active site and
is essential for efficient product formation** - Das & Nair's bulk-water donor,
not the intramolecular acid transfer we call its "hypothesis ii". **The barriers
14.7 +/- 0.4 and 26.2 +/- 0.7 kcal/mol, the 15.2 ceiling and the k_cat 43.7 s^-1
could not be found in anything readable**, and the ACS page refuses automated
fetches.

**¶401 READ IT IN FULL AND CORRECTS THIS ENTRY TWICE OVER.** The barriers ARE in
the paper and match what this project quoted: hypothesis i **26.2 ± 0.7**,
hypothesis ii **14.7 ± 0.4**, attack 10.4 ± 0.3, ceiling **15.2** from
k_cat **43.7 s^-1**, DFT-corrected overall 16.5. So *"could not be found in
anything readable"* is withdrawn. **And the D120 reading was right**, verbatim:
*"it is unlikely to be the direct proton donor for N4 protonation"*, *"not
necessarily a general base for the nucleophile but instead positions the bridging
hydroxide"*. The abstract's "back-and-forth proton-transfer events" is D120
exchanging with the substrate's C6-carboxylate, a different claim, and both are in
the paper.

**WHAT IS STILL WRONG IS BIGGER.** The substrate is faropenem, a penem - that
stands. And **hypothesis ii is not the mechanism the paper concludes**: *"The
direct reaction of EI, however, involves a large energy barrier; the second stage
is facilitated by diffusion of a water molecule into the active site."* The imine
route goes by a 6α-hydroxyethyl rotation at **6.3 ± 0.3**, *"substantially lower
than the 14.7"*. Our nodes present hypothesis ii as the published route; it is a
route they tested and **did not adopt**, and their answer agrees with Tripathi &
Nair on **meropenem** in NDM-1, where *"a bulk water molecule coordinates to
Zn1(2+) and protonates N4 in EI"*.

**What survives.** The citation, with the substrate named; the 14.7 as the barrier
for a route that was tested and rejected in favour of a cheaper one; and the
structural observation it was first brought in for - that a 1,3-shift's bad angle
relaxes once the amide opens - which is our own measurement.

## ¶107 and others - "that intermediate is long-lived and its decay is rate-determining (Lisa 2017; Das & Nair 2017)"

**THE DAS & NAIR HALF IS REFUTED BY OUR OWN ¶353**, which sits four paragraphs
above the citing sentence in the same node: *"The only barrier the paper states
for meropenem is ES->EI1 = 20 kcal/mol ... and the paper makes **no
rate-determining statement about meropenem**."* Removed in ¶399.

**The Lisa half is UNVERIFIED and contested.** Two independent reviewers report
that "rate-determining" and "rate-limiting" do not occur in Lisa 2017 at all;
that what it says of Zn2 is *"providing electrostatic stabilisation for the
negative charge of two ring opened anionic intermediate species"*; and that its
kinetic claim concerns the **first** step - *"the step involving the nucleophilic
attack (ES -> EI1) is faster in these enzymes compared to mono-Zn(II) species"*,
with *"Mono-Zn(II) enzymes additionally reveal accumulation of the Michaelis
complex"*. **Two concurring agent reads are not a verification.** PMC5599593 is
open access; read it before this premise carries any more weight.

**If it is right, it reverses the sign of one of our conclusions.** Leg 1's
attack at **24.535 / 30.133** being the higher barrier would be **agreement**
with the only experimental mechanistic study of a mono-zinc B3 with carbapenems,
where ¶396 and the root node both file it as the thesis's prediction *"inverted
on the numbers we have"*.

## ¶400 - "CSR-1 keeps the half of the di-zinc machinery that makes the nucleophile", with the nucleophile assigned to Zn1

**WRONG ABOUT B3, corrected by ¶401 from Kalita's text.** In subclass B3 the
nucleophile **bridges both zincs**: *"W1 bridges the two metal ions"*, *"a
zinc-bridging hydroxide acts as the nucleophile"*, with Zn1-Zn2 at
**3.55 ± 0.12 Å** as hydroxide against 3.71 ± 0.36 as water. **Zn2 is half of the
nucleophile's coordination sphere**, so there is no "nucleophile half" for a
mono-zinc enzyme to keep, and ¶400's table misstates the canonical division of
labour at its most load-bearing row.

**The root ¶400 proposed is withdrawn with it.**
`csr1-retains-the-zn1-nucleophile-and-lacks-zn2s-catalytic-roles` presupposes the
canonical Zn1/Zn2 role split, and
`our-single-metal-sits-between-the-canonical-zn1-and-zn2-positions` - `supported`
since ¶284 - says that split does not apply here: our metal is **1.87 Å** from
7UHI's Zn1 and **1.77 Å** from its Zn2, a pair **3.17 Å** apart, and *"the Zn1/Zn2
label is about ligands, not position"*. Never installed, so nothing rests on it.

**What survives from ¶400.** Everything it established about Lisa 2017 - the
scope of the mono-zinc result, Zn2's three roles, the two anionic intermediates,
and the removal of the `Refutes` edge from our nucleophile, which turned on
Lisa's reasoning and not on the role split.

## ¶352 - "Out, by measurement: meropenem's 6α-1-hydroxyethyl (recedes 3.449 -> 4.024 Å)"

**WITHDRAWN ¶402, on reasoning this project had already applied twice to the row
directly above it.** ¶352's candidate set was read along `scan_ringopen`, which
¶353 flagged as *"a coordinate that forbids the proton to move"*; ¶357 withdrew
the H03 exclusion on exactly that ground; ¶380 wrote *"'recedes' is the frozen
proton"* into `no-donor-reaches-the-leaving-nitrogen-along-the-ring-opening` -
**about H03, in the table row immediately above `mer O1x H5x`, and never about
O1x/H5x.** A frozen proton recedes whoever carries it.

**And the group is the nearest proton donor to N1x in both frames held locally**,
nearer than the nucleophile's own proton: `donors_near.py --target C:1:N1x
--radius 6.0` gives **3.399 Å at 103.8°** on `aspdft_final_nowat` (¶235's
def2-SVP QM/MM optimisation) and **3.502 Å at 95.7°** on `relax10_nowat`,
against H03's 4.147 and 5.307. The angles are poor, and ¶351's reactant angle
read 40.4° and corrected itself to 107.3° once driven, so they are not verdicts
either.

**Kalita's cheapest branch is a rotation of this substituent, 6.3 ± 0.3
kcal/mol** - less than half their hypothesis ii - reaching Lisa 2017's
**second** anionic intermediate, and meropenem carries the same 6α-hydroxyethyl.
No surface of ours has ever driven it. The group is already inside every QM
region we use.

## ¶400, ¶401 and the root - "the vacant Zn2 subsite", used as an empty pocket

**TRUE OF THE METAL, FALSE OF THE SITE (¶402).** `csr1-is-mono-zinc-with-zn2-
vacant` is correct that no metal occupies Zn2 and that this is an inference from
the engineered construct. What does not follow, and what every cation-substitution
formulation of the thesis assumes, is that the **pocket** is empty for a distant
cation to reach across.

Carrying 7UHI's and 5B15's metals into our own def2-SVP QM/MM frame and
enumerating every heavy atom within 3.0 Å of the canonical Zn2 position finds,
inside **2.4 Å**: the substrate carbonyl O2x (**1.04 / 1.19 Å**), our zinc
(1.70 / 1.92), a metal-bound water `HOH D:3171` (1.90 / 2.07), the nucleophile
O01 (2.19 / 1.97) and the scissile carbon C4x (2.23 / 2.31). The two independent
fits place their Zn2 positions **0.485 Å** apart and their Zn1 positions
**0.502 Å** apart, so a 1.2 Å core-CA fit error cannot turn that shell into an
empty pocket.

**Also corrected: `HOH D:3095` "arrives at the metal and on the wrong side".**
That phrase is in `no-donor-reaches-the-leaving-nitrogen-along-the-ring-opening`.
In canonical coordinates the water is **1.24 Å from 5B15's bridging water** and
**1.32 / 1.73 Å from canonical Zn1** - the position the donor water binds in
Kalita, in Tripathi & Nair and in Das & Nair. It is the canonical side, not the
wrong one.

## ¶402 §9 - "the def2-SVP column and the TS chain are mid-flight"

**FALSE, and asserted from memory rather than read (¶403).** The OnDemand
dashboard's active-jobs listing, read before anything was typed on 2026-12-11,
held exactly one job: the code-server session itself (34501849 on `bun147`).
**The queue was empty.** So the compute-discipline reason ¶402 gave for not
proposing the 6α-hydroxyethyl surface described a cluster state that did not
exist. The real reason was ¶342's, which ¶402 also gives.

Nothing else in ¶402 depends on it. The surface is now `ringopen_e`, submitted
and running as job **34504745** (¶403).

## ¶405: ¶402's "both waters are metal ligands" was measured on another lineage

**Withdrawn as a statement about the scan lineage, not as a measurement.** ¶402
reported `HOH D:3095` at **2.24 Å** and `HOH D:3171` at **2.09 Å** from the zinc and
used that - correctly for what it measured - to argue both are candidate donors.
It was measured on `aspdft_final_nowat`, ¶235's def2-SVP **aspartate** structure.

Every ring-opening scan runs on the **`attackmin_w`** lineage instead, and there,
read off `ringopen_d`'s own frames:

    D:3095  O-Zn  **2.516 Å** at the reactant, **4.056 Å** at C4x-N1x 2.800
    D:3171  O-Zn  **3.754 Å** at the reactant, **4.315 Å** at C4x-N1x 2.800

Neither is a ligand on the lineage the argument was made for, and D:3095 *leaves*
the metal as the ring opens. **A distance was carried across lineages without
saying so** - the same class of error as ¶284's crystal-pose numbers being quoted
for an equilibrated structure, and ¶381's scope note exists for exactly this.

The candidacy it was offered to support is separately dead on ¶405's census: in
the intermediate, where both meropenem papers locate their donor, D:3095 **recedes
from the nitrogen**, 5.092 → 6.228 Å. Nothing else in ¶402 depends on this.

## ¶406: "umbrella and metadynamics are both already mcube stages" - half false

¶405 closed by naming both as instruments that could sample the diffusing water,
*"both already mcube stages"*. **Asserted from `mcube --help`'s stage list rather
than from the code.** `umbrella` does support a reaction coordinate -
`COORDINATES = ("z", "distance")` at `umbrella.py:79`, with `engine: qmmm`, and a
CSR section (`asp`) already uses it. **`metadynamics` does not**: `CVS =
("n_coo", "z")` at `metadynamics.py:82`, `cv_list` refuses anything else, and the
module has **no `engine` key at all** - it is `openmm.app.Metadynamics` on the
**MM** system. An MM force field cannot break a bond, so that stage cannot do
this chemistry at any cost.

The practical claim was therefore wrong in the direction that invites work: it
offered the user a choice between two things when only one exists, and the one
that does exist cannot bias the coordination number the question actually needs.
The same failure mode as ¶353's `extra_qm_residues` - a capability read off a
name instead of a code path. See ¶406 for what each stage can and cannot do.

## ¶410: "minimisation only" - wrong about what `dmmin` executes

¶410 described job 34722111 as minimisation only, in site.yaml's own words
(*"minimisation ONLY"*, and *"this run produces the first minimisation-only
timing in the project"*), and said so again in `state.md`. **The job's output
says otherwise**: after the minimisation, `md.py` runs `Gentle_warm_up_MD` on
`inputs.get("gentle")` alone - independently of `skip_npt` and `skip_nvt` - and
`gentle: True` is INHERITED from `md.inputs`. The log's own MD-steps are 10 at
1 K, 50 at 10 K and **10000 at 4 fs at 300 K = 40 ps**.

Withdrawn: the description, and with it the claim that this run yields the
project's first minimisation-only timing. **What it yields is a minimisation +
40 ps restrained warm-up timing**, which is still a number the project did not
have. Not withdrawn: that the run is gated, that both zinc spheres are restrained
by `coordination_redetect` with no hand list, and that it is step 4 of the arm's
chain.

The provenance table printed `gentle True ... INHERITED from md.inputs`, from the
gate fixed in the same entry for exactly this hazard (D317/D320). It was printed
and read, and the inherited key that changes what the stage *does* was not
noticed in it. A tool that makes a hazard visible does not remove the reader's
job. See the ¶410 addendum.

## ¶413: the WT comparison that made it a pose-transfer finding

¶413 reported the mutant's C3 carboxylate at **7.379 Å** from Ser186 OG *"against
the WT's 3.640"* and concluded that *"the mutant's carboxylate is anchored by
nothing"*, that this is *"a pose-transfer finding, not only a force-field one"*,
and that it is *"a second and a third variable"* in the WT-versus-mutant
comparison under ¶323.

The 3.640 was measured in `CSR_mich/preprocess_results/finalsystem.pdb`, whose
config names its input as `csr_crystal_restrained_end.pdb` - **the crystal-derived
pose, not the structure the transfer used**. The transfer's WT input is
`relax10_nowat.pdb`, identified by the transferred group's internal distances
(invariant under any rigid fit): 0.0012 Å against 0.81 Å for the def2-SVP frames.
There, **Ser186 OG - O4x is 6.851 Å**, so the transfer is faithful to **+0.53 Å**,
with the carbonyl at +0.25 Å and the nucleophile at +0.20 Å.

Withdrawn: "anchored by nothing"; the pose-transfer framing; the second and third
variables; and the site.yaml comment on `dmmin` that carried them. Not withdrawn:
O3x and O4x being the two oxygens of one carboxylate; the collapse mechanism;
O3x arriving by rotation rather than independently; and the metal-model answer -
none of which rests on the WT comparison.

**It is ¶405's error, committed two entries after citing it, with an explicit
claim of immunity**: *"same stage, same construction, so this is not a
cross-lineage comparison (¶405's error)"*. Both files are a `preprocess` output
named `finalsystem.pdb`, and the matching stage name is what hid the mismatched
lineage. Matching on filename or stage is not matching on provenance. What the
right reference does show is a fact about the **wild type** - its own 10 ns NVT
moved the carboxylate 3.640 -> 6.851 Å and the carbonyl 1.940 -> 2.610 Å - which
both arms inherit, so it is not a confound in the difference. See ¶415.

## ¶411: "O2x left Zn1" - a census artefact, not a measurement

¶411 read the 40 ps warm-up's `coordination_end` and reported **`LEFT: Zn1-mer
O2x (was 2.86, restrained)`**; state.md carried it as *"the attacked carbonyl
**O2x left Zn1**"*.

`coordination_shell(pdb_file, inputs, radius=None, per_residue: bool = True)`
(`src/mcube/preprocess.py:599`) reports **one donor per residue**. In that frame
`C:1:mer`'s nearest donor to Zn1 became **O3x at 2.173 Å**, so O2x dropped off
the printed list without moving. Measured directly in
`warmup_MD_cycle2_lastframe.pdb`: **Zn1-O2x 2.851 Å**, against 2.859 at setup.
**It did not leave; it held to 0.008 Å.**

Withdrawn: that the carbonyl left the metal during the warm-up, and state.md's
sentence. Not withdrawn: that O3x and O4x arrived, that Asp185 collapsed onto
Zn1, or that everything inside the restrained set held to 0.07 Å.

**The general rule this establishes:** no claim of the form "X left the
coordination sphere" may be read off `coordination_end` when another atom of the
same residue arrived nearer - the census hides it by construction. Measure the
named pair in the frame. ¶412 did exactly that for the minimisation-only run
("O2x 2.89 HELD") and so was never wrong about it; ¶411 did not, and was.
