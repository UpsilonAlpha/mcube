---
type: question
status: supported
entries: [¶124, ¶200, ¶201, ¶204, ¶351]
checked: [¶124, ¶200, ¶201, ¶204, ¶351]
---

# Can a nucleophilic attack trajectory coexist with the carbonyl on the same single zinc?

**ANSWERED YES, ¶351, by measurement on the driven path** - which is the exit
condition this node itself stated and which the sections below were written
before. Along `scan_attack` the approach angle goes **40.4 → 91.0° at the barrier
maximum → 107.3° at the intermediate**, inside the 95-120° window; the scissile
carbon pyramidalises to **323.6°**, past ideal sp3; and the **metal swaps
ligands**, Zn-O01 1.782 → 2.361 while Zn-O2x 2.242 → 1.862
([[the-driven-attack-reaches-a-burgi-dunitz-angle-and-a-tetrahedral-carbon]]).

**That is the resolution, and it is none of the three ways out listed below.**
The nucleophile does not need a trans arrangement, a five-coordinate zinc or a
second metal: it leaves the metal as it attacks. The cis pair is not an
obstruction because it does not have to persist.

**Read the rest of this node as the history of a wrong question.** Every
measurement in it is of a **reactant**, and the argument was re-derived five
times from reactant geometry while the path that answers it was already on disk -
`scan_attack` finished 2026-11-21 and ¶351 read it on 2026-11-30.

**All four of this node's original sources are overturned, and the answer rests
on none of them** - it rests on the path, which is a measurement none of them
had. Taken one at a time:

- **¶124** is cited here for the thermolysin/carboxypeptidase-A precedent. Its
  own pose-2 measurement is retracted for pairing a real literature result with
  a false one; the literature result - both oxygens on a single zinc - stands and
  is carried by
  [[thermolysin-and-cpa-hold-both-oxygens-cis-on-one-zinc]].
- **¶200** supplied the trans requirement restated below. It was withdrawn by
  ¶201 §2 on the literature (1TMN and 7CPA are 57.2° and 60.1° cis, *more* cis
  than our 87.7°, and still reach 119.5° and 117.2°), and ¶351 kills it a second
  time by measurement: no trans arrangement occurs anywhere on our own path.
- **¶201** is doubly compromised. Its §4 ("Asp92 on the metal is a real feature
  of this model") is retracted by ¶206 rule 3, and its §2 angle-versus-distance
  curve is flagged in `retractions.md` §4 as our own extrapolation to distances
  those crystals do not occupy. That curve put 95° at Nu-C 2.47-2.69 Å for us;
  **the measured value is 1.885 Å**, so the extrapolation was wrong by 0.6-0.8 Å
  and is retired rather than relied on.
- **¶204** contributed reactant numbers (16-33° in `michrk`) and its protonation
  and coordination claims are retracted by ¶206 and ¶232. Nothing in the answer
  uses them, because **the answer does not rest on reactant geometry at all** -
  which is the whole point of it.

**REOPENED ¶276**, the reference that closed it being a misread
([[burgi-dunitz-gate-at-reactant-was-wrong]]). What survives independently of
any angle threshold, measured on the three tracked frames: the hydroxide sits
**31-35 deg out of the lactam carbonyl plane** (relax10 30.7, aspdft 32.2,
aspxtb8 35.1), near the nodal plane of C=O pi* and on the oxygen-s side rather
than over the carbon, where pi* addition wants ~75-85 deg. That is a statement
about position relative to the pi system, so it does not depend on a threshold.
It does not prove the pose wrong - the Zn-O(carbonyl) bond can lengthen along
the path - but a barrier from this reactant will be dominated by
reorganisation.

The central geometric question of the mechanism, and the one that decides
whether CSR-1 can run a Zn1-bound-nucleophile route at all.

**The obstruction, measured.** With the nucleophile and the carbonyl oxygen
both on the metal and cis, 82 degrees apart and 2.86 A from each other, the
attack angle is fixed near 29 degrees (¶200). Across every structure we have:
24-54 degrees over 791 frames (¶34), 28.9 mean over 50 ps (¶200), 16-33 in
`michrk` (¶204).

**The gate that made it look impossible was wrong** - see
[[burgi-dunitz-gate-at-reactant-was-wrong]]. The two mononuclear hydrolases
that run this chemistry are **more cis than we are**
([[thermolysin-and-cpa-hold-both-oxygens-cis-on-one-zinc]]), and 95 degrees
arrives at Nu-C = 1.64 A in thermolysin, 2.06 in CPA and 2.47-2.69 in ours, so
our geometry reaches the window *earlier* along the approach than either
reference.

**So the question is live rather than answered either way.** What has not been
done is to drive the approach and read the angle off the result instead of
gating a reactant on it - which is ¶207's exit: "a reactant whose proton
interconverts over a barrier of order kT does not need its protonation state
settled in advance, because the path settles it."

**Three ways out that no run has yet chosen between** (¶200): the pose is wrong
and a trans arrangement is accessible on a five-coordinate zinc (axial-axial in
a trigonal bipyramid, two His and Asp92 equatorial); the carbonyl is polarised
without being a ligand (the position ¶53 held and ¶121/¶123 withdrew); or the
mono-zinc assumption fails and the second site matters after all (plan item
10, a di-zinc comparison at identical level - **not started, a scope
decision**).

**That third branch bears directly on the thesis**, since it is the one outcome
that would return CSR-1 to the canonical mechanism.


**`aspxtb8`, the converged GFN2 QM/MM minimum (¶272):** O01-Zn-O2x **87.7 deg**,
O01...O2x 2.781, O01...C4x 3.626, **O01-C4x-O2x 38.5 deg**, the hydroxide 2.04 A
(34 deg) above the beta-lactam ring plane. Worse than batch 1-s 48.1, and
**still not a gate** - thermolysin and CPA reach 119.5 and 117.2 deg from
O-Zn-O of 57.2 and 60.1, i.e. more cis at the metal than we are. Logged as a
number. This argument has now been re-derived five times; the record caught it
each time.

## Supports
- [[no-usable-michaelis-complex-exists-yet]]
