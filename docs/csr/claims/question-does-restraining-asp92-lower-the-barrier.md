---
type: question
status: open
entries: [¶157, ¶213, ¶214]
---

# Does holding Asp92 off Zn1 actually lower the hydrolysis barrier, and by how much?

Open, and it is the question the thesis turns on. Everything structural is
measured in crystals; the claim that the restraint **allows activity** is causal
and nothing computed has tested it.

**Why no existing result answers it.** No reaction coordinate has ever been run
in this project ([[no-reaction-coordinate-has-ever-been-computed]]). The one
relevant profile that does exist, `scan_znasp` in `CSR_crystal_v2`, is along the
Zn-Asp92 distance rather than along the reaction, and it is on the lineage whose
pose was pulled onto the metal by hand (¶68): 2.05 -> 3.05 A costs
**+8.46 kcal/mol, monotonically uphill, minimum at 2.175 A**. That says the
energy function prefers the carboxylate on the metal; it says nothing about
hydrolysis.

**What would answer it, in increasing order of cost.**

1. **Two barriers in one system at one level** - the hydrolysis step computed
   with Asp92 restrained off the metal, and again with it on. The difference is
   the answer, and the shared system cancels most of the systematic error.
2. **The double mutant as the experimental arm.** Q93H/K226H puts a real zinc
   where the lysine was and holds Asp92 at 1.95 A
   ([[engineered-zn2-holds-asp92-at-195-angstrom]]). Its barrier, computed on the
   same protocol, is the comparison the kinetics can be checked against - and
   unlike route 1 it does not require inventing a restrained reference state.
3. **A PMF along the Asp92 approach** in the equilibrated wild-type complex,
   which gives the free-energy cost of the collapse itself rather than its
   effect on the barrier. Scoped as `aspcg` -> `asp`, 26 QM/MM windows, ~8,500
   core-hours at the measured rate.

Route 2 is the user's stated priority (2026-11-06): both systems through the
same pipeline first, barriers after, and the PMFs as additional evidence.

**2026-12-03 (¶374): route 1's blocker has moved from the instrument to the
structure, and route 2 does not substitute for it.** "No reaction coordinate has
ever been run" is no longer the obstacle - leg 1's attack barrier is computed at
wb97x-v/def2-tzvpd (~30 kcal/mol, upper-bounded) and leg 2's surface is mapped,
so the same protocol can score a second reactant. What route 1 lacks is a
**Michaelis complex with Asp92 on Zn1 and the substrate still bound**: ¶232's
chelate frame has lost its substrate, so a second reactant has to be built.
**¶375: building one by restraint is NOT laundering** - this node's own route 1
says *restrained* - provided the restraint is declared, symmetric across both
arms and carried with `coordination_redetect: false`. Its cost is that the
restraint stores strain in the Asp92-on arm; the alternative is to restrain
`Zn-O2x` instead and let the carboxylate chelate freely, so the state under
study is found rather than imposed. **And route 2 answers a different question** - in the
double mutant Asp92 is on **Zn2** at 1.92 Å, not on Zn1, so its barrier tests
whether a metal parks the aspartate better than an ammonium does, not what
Asp92-on-Zn1 costs.

## Required by
- [[asp92-on-zn1-interferes-with-hydrolysis]]
- [[thesis-lys226-restrains-asp92-in-place-of-zn2]]
