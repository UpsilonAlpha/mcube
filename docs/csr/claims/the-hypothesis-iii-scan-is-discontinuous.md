---
type: observation
status: supported
evidence: ours
entries: [¶369]
checked: [¶369]
---

# The hypothesis-iii scan is discontinuous, so it tested nothing

`ringopen_h` - the water-relay route to the leaving nitrogen, 132 QM atoms,
`*qmreg_michrks_w` - ran its full 6 x 12 grid and **cannot be read as a
surface**.

In the first row, at fixed H03-N1x 2.596 Å, two **adjacent** grid points differ
by **70.6 kcal/mol**:

    C-N 2.561 Å    -444.78703 Eh
    C-N 2.681 Å    -444.89957 Eh      <- 0.12 Å away

A restrained scan cannot change by 70 kcal/mol over 0.12 Å. The system dropped
into a different state partway along the row, and **every row after it sits on
that new branch** (all subsequent points lie in the -444.85 to -444.89 band
while the reactant row starts at -444.863). The reactant row and the rest of the
grid are therefore not mutually comparable, and no barrier can be extracted from
either.

## Why this is stated as a scan failure and not a verdict

**The mechanism was not tested; the coordinate failed.** Reporting this as
"hypothesis iii has a high barrier" would be the ¶361 error in its exact form -
asserting a conclusion that the instrument's own failure concealed. The route
remains untested here.

What it would take to test it: a coordinate that does not require the relay to
re-form across a step, or the same grid run from converged neighbours rather
than sequentially. Neither is scheduled, because
[[question-what-protonates-the-leaving-nitrogen]] now has a continuous surface
on hypothesis ii and ¶342's rule applies - before proposing a job, name the
existing measurement that fails to answer the question.

## For contrast, on the same question

`ringopen_i` (hypothesis ii, 129 QM atoms, no water added) ran the same grid
shape with **all 72 points `converged: True`** and no step anywhere, and its
ring-opening-first corner reproduces `ringopen`'s independently measured 53.03
kcal/mol to within 0.4. So the grid construction is sound and the failure is
specific to the relay coordinate.

## Supports
- [[question-what-protonates-the-leaving-nitrogen]]
