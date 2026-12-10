---
type: observation
status: open
evidence: literature
entries: [¶22, ¶304, ¶399]
---

# ITC puts the CSR-1 beta-site metal affinity ~75-fold weaker than the alpha site

**DEMOTED TO `open` BY ¶399: NOBODY IN THIS PROJECT HAS READ THESE NUMBERS.**
¶304 checked them against the paper: *"**NOT confirmed, and this is the part the
recommendation was built on.** The agent reported ITC affinities of α ~2 µM against
β ~150 µM ... The main text says only that the mutations' effect on metal binding
"was confirmed using isothermal titration calorimetry (ITC; **Fig. S5, Table
S4**)". The numbers are in supplementary..."* They came from a subagent's report,
not from Pedroso 2020, and a later entry still lists **Table S4** as unverified.
**The flag never propagated from that `open` entry to this `supported` node** -
the same defect ¶399 found on ¶284.

**Why this matters more than a missing citation.** Both wild-type deposits are apo
at **both** sites, so the structural record is **symmetric** between "Zn1 occupied,
Zn2 vacant" and "both vacant" - [[wild-type-csr1-binds-no-zinc-in-any-crystal]]
says so itself. **This split is the only evidence breaking that symmetry in the
direction the whole project models.** Krco et al. 2023 corroborates only the
qualitative claim - CSR-1 has *"strongly decreased metal ion affinity when compared
to AIM-1"* - and places the numbers in a supplement nobody has opened.

Wild-type CSR-1 by isothermal titration calorimetry: alpha (Zn1) site
Kd ~ **2 uM**; beta (Zn2) site Kd ~ **150 uM** - weak, and not inhibitory
(¶22, from Pedroso 2020).

This is independent of the crystallography and points the same way: the second
site is not occupied under conditions where the first one is. It is also the
mechanism offered for why the wild-type crystals came out apo
([[wild-type-csr1-crystals-contain-no-metal]]) - Arg118 and Lys254 are
protonated at optimal pH, so neither site binds strongly.

**Evidence class `literature`, deliberately.** The ITC numbers are read from
the paper, not re-derived here, and no raw data has been inspected. Under ¶206
that places them below a deposited structure and above anything of ours.

## Supports
- [[csr1-is-mono-zinc-with-zn2-vacant]]
