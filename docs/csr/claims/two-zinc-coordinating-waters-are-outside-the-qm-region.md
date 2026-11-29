---
type: observation
status: supported
evidence: ours
entries: [¶347, ¶348]
checked: [¶348]
---

# Two waters coordinate Zn1 inside 3 Å on leg 1, and both are in the MM region

Measured directly on `protdft/scan_attack/scan_01.pdb`, the reactant these four
single points reference, as distances from Zn1 at (25.224, 35.608, 53.380). All
14 atoms within 3.0 Å, which is the same count `shell_shift.py`'s 0-3 Å shell
reports independently:

    QM (12):  His88 NE2 2.058, CE1 2.858; His164 NE2 2.007, CE1 2.731,
              HE1 2.884; Ser186 HG 2.833; hydroxide O01 1.779, H03 2.360;
              meropenem O2x 2.226; Zn1 itself
    MM  (4):  HOH D:3095  O 2.705, H2 2.886
              HOH D:3171  O 2.791, H1 2.427

`*qmreg_michrks` (`site.yaml`:471) is `B: {1: ZN}`, `C: {2: OH, 1: mer}`,
`A: {88 HIS, 164 HIS, 92 ASP, 225 ASN, 90 ARG, 226 LYS, 186 SER}`. **It has no
chain D entry**, so no water is in the QM region of any leg-1 calculation - the
scan that produced the path, or the `sp` points that scored it.

## Why the coordination gate passes anyway

The gate is `Zn coordination number, range [4, 5]` at a **2.50 Å** radius. Inside
2.50 Å there are exactly four donors - His88 NE2, His164 NE2, the hydroxide O01
and the carbonyl O2x - and **all four are QM**, so the structure is
four-coordinate on the gate's own terms and
[[the-michaelis-complex-is-four-coordinate-at-the-zinc]] describes it correctly.

The user's standing rule is stated at a different radius: coordinating atoms in
the metal's direct environment, *roughly 3 angstroms*, *"cannot be modelled by MM
and require QM"*, and *"we don't use classical MD for coordination"*. **The two
waters sit in the 2.50-3.00 Å band, which the gate does not examine.** So this is
not a gate failure; it is a sphere the pipeline never checks.

## What it bears on

It is the leading candidate for the tetrahedral intermediate's MM term
(-13.586 kcal/mol, 88.8% of that point's total, ¶347), and the candidacy is
measured: `D:3171` moves **1.652 Å** from scan_01 to scan_15, `D:3095` 0.851 Å,
both larger than Ser186's 1.078 Å and Asp92's 0.962 Å over the same pair.

**It is not a demonstrated cause.** No per-residue decomposition of the MM energy
exists, and the displacements do not track the term: the same waters move
0.79-1.21 Å by scan_11, where the MM term is only -3.887. `retractions.md`'s
¶333 entry is the precedent - a displacement measurement is not an energy
attribution, and belongs to the instrument that produced it.

**The barrier does not depend on it**: `scan_11`'s MM term is 17.1% of the
barrier and passes Sun & Ryde's criterion either way
([[the-barrier-is-scored-along-the-scan]]).

## What this does not say

It does not say the waters should be made QM. That changes the QM region on every
leg-1 section, is outside mcube defaults, and cannot be done to one point of a
barrier without destroying the comparison (¶323). It also says nothing new about
whether the six-coordinate zinc at 3 Å is physical or an MM artefact - the
question ¶52, ¶191 and ¶256 each met from a different direction.

## Supports
- [[the-barrier-is-scored-along-the-scan]]
