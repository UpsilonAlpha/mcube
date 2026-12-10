---
type: observation
status: supported
evidence: ours
entries: [¶1, ¶17, ¶144, ¶207, ¶308, ¶339, ¶341, ¶344, ¶369, ¶398]
checked: [¶144, ¶341, ¶344, ¶369, ¶398]
---

# No reaction coordinate has ever been computed in this project

**¶398 LOCALISES WHAT IS MISSING ON LEG 2, which is the first time this node has
said anything specific about where.** The def2-SVP column at i1=0 reads 0.000 /
1.079 / **22.978** / 12.612 kcal/mol, so the maximum is at i2=2 and the
proton-arrived point is 10.366 below it - and the i2 = 2->3 grid step moves
H03-N1x from **2.564 to 1.130 A, a 1.434 A jump**. A restrained scan cannot
resolve a saddle inside a step that large. **So leg 2's missing transition state
now has an address:** between `scan_02_00` and `scan_03_00`, which is where the
`scan` -> `ts` route of record (¶336) would be started, and which no finer grid
has yet been run across.

Leg 1's position is unchanged by this: ¶344 settled it and the limitation there
is stated, not removed.

**The claim still holds and all three of its original grounds are now
obsolete - updated 2026-11-26.** There is still no barrier, no transition state,
no IRC and no intermediate, but not for the reasons first given: the scan HAS
run (¶308, 16 points, all converged, so `scan_attack/scan_15.pdb` exists), and
`ts` HAS run - twice, 33410233 OOM-killed at 32G and 33419978 at 128G failing on
`tsopt_maxiter: 100`. What is now in the way is different and larger.

**The NEB was abandoned** after ¶335 measured it diverging rather than
converging, and ¶334 found no MBL mechanism paper uses NEB at all. CI-NEB had
been in the plan since ¶1 and survived every revision; it is out on measurement,
and the sections are kept in `site.yaml` so the decision is reversible (¶338).

**And the `ts` route's second failure was a result, not a resource problem.**
`saddle1` held the reaction coordinate still and drained 18.41 kcal/mol of MM
strain out of the geometry the scan handed it
([[our-stage-energies-are-not-on-a-common-surface]], ¶341). So the obstacle is
no longer "no path method has completed" but **"no two stages here produce
numbers that can be subtracted"**, which ¶332 had to settle first.

**¶344 settled ¶332, and it changes what this node means for leg 1.** The
relaxation was located radially and it is far-field, so the scan's own profile is
internally comparable and the barrier is taken from it
([[the-barrier-is-scored-along-the-scan]]). **This claim therefore stops being an
obstacle to remove on leg 1 and becomes a LIMITATION TO STATE**: leg 1 will
report a potential-energy barrier from adiabatic mapping, with no saddle
optimisation, no frequencies and no IRC, because a free TS optimisation at 8 Å
in this system drains the far field in preference to climbing. ¶334 evidenced
that about a third of MBL mechanism papers report potential-energy barriers, so
the quantity is publishable; what is not available is a verified transition
state.

**¶369 brings leg 2 under the same description, and it is no longer
barrierless.** What this paragraph used to say - "leg 2 is untouched by this and
has no barrier at all, `ringopen` climbs monotonically to 53.03 kcal/mol with no
interior maximum (¶341)" - was true of `ringopen` and false of the step.
`ringopen` drove the ring open along a coordinate that forbade the proton to
move. With the proton coordinate added and nothing else changed, `ringopen_i`'s
surface has an interior ridge **+9.72 kcal/mol** over its relaxed basin and a
product **14.02** below it, all 72 points converged, and its own
ring-opening-first corner reproduces the 53.03 to within 0.4 kcal/mol
([[question-what-protonates-the-leaving-nitrogen]]).

So **both legs now have a computed reaction coordinate** and both will report
adiabatic-mapping potential-energy barriers. This node's claim narrows to what
it was always actually about: **no saddle optimisation, no frequencies and no
IRC, on either leg** - and on leg 2 the additional caveat that its barrier is
read off a 0.282 Å grid, so it is a lower bound.

**The diagnosis worth keeping** (¶207): each blocker was investigated on its
own terms rather than as a question about the endpoint. Asp92's coordination
got three campaigns, the protonation state got three, and the loop could not
terminate because every attempt to settle the reactant used our own minima as
the evidence - which ¶206 rules inadmissible for exactly that. **A question
whose only admissible evidence class cannot settle it will reopen
indefinitely**, and it did.

**And a correction to how the number should be framed.** NEB was our
substitution for Imhof's path network, not the field's method. No MBL mechanism
study in this project's survey uses NEB; CphA's ~14 kcal/mol - the mono-zinc
number we would compare against - is a **PMF** barrier, and ¶32 was a user
decision to replicate that. So a minimum-energy barrier quoted beside it
compares two different quantities (¶207, as qualified by the user the same day).
¶334 later evidenced the first half of this and corrected the second: about a
third of MBL mechanism papers DO report potential-energy barriers, so a
potential-energy barrier is publishable in this field - it is NEB that is
unprecedented, not the quantity. **¶334's further claim that Khrenova & Nemukhin
2018 and Levina 2020 used our exact protocol is unverified and withdrawn**
(¶341): Levina defers its whole protocol to a closed paper and states no
equilibration, restraints, frozen atoms or active radius.

## Supports
- [[thesis-mechanism-differs-from-canonical-b3]]

## Supported by
- [[our-stage-energies-are-not-on-a-common-surface]]

## Refutes
- [[rqk-cations-replace-zn2-electrostatically]]
