---
type: observation
status: supported
evidence: ours
entries: [¶351]
checked: [¶351]
---

# Driving the attack takes the approach angle to 107 degrees and the scissile carbon past tetrahedral

Measured on all sixteen `protdft/scan_attack/scan_*.pdb` frames with
`docs/csr/attack_geom.py`, which was verified first against seven numbers already
in the record for `aspxtb8` (¶272) and reproduced all seven exactly.

    frame      Nu-C    Nu-C=O    oop    sum(ang)   Zn-Nu   Zn-O     C-N
    scan_00   3.626     40.4    36.5     360.0     1.782   2.242   1.368
    scan_05   2.900     61.3    50.6     359.3     1.781   2.183   1.373
    scan_10   2.175     86.3    63.8     353.1     1.874   2.016   1.384
    scan_11   2.030     91.0    60.5     348.8     1.935   1.975   1.397  <- max
    scan_12   1.885     95.7    57.1     343.3     2.020   1.916   1.415
    scan_15   1.450    107.3    47.6     323.6     2.361   1.862   1.485

Four things happen together, and each is independently what addition to a
carbonyl looks like:

1. **The approach angle corrects itself**, 40.4 → 107.3°, entering `site.yaml`'s
   own 95-120° window between `scan_11` and `scan_12`. Bürgi-Dunitz is ~105°.
2. **The carbon pyramidalises**, the three heavy-atom angles at C4x summing
   360.0° (planar sp2) → **323.6°**, past ideal sp3's 328.4°. This is what makes
   the product of this step a tetrahedral intermediate rather than a close
   contact, and it is the strongest single number here.
3. **The amide activates**, C4x-N1x 1.368 → **1.485 Å**, from 7UHI's intact 1.37
   to a bond ready for leg 2.
4. **The metal swaps ligands**, Zn-O01 1.782 → **2.361** while Zn-O2x 2.242 →
   **1.862**. The zinc releases the nucleophile as the bond forms and takes the
   developing oxyanion - the Lewis-acid role, unforced, with nothing restrained
   along this scan. ¶311 measured Zn-O2x 1.860 at the intermediate by a different
   route.

## Why nothing had measured this

`scan`'s `monitor` list takes atom **pairs**, so it records distances only. All
five of `attack`'s monitors are distances. Both angle criteria in `site.yaml`'s
attack-geometry hypothesis were therefore invisible along every scan in this
project, and the barrier was scored at DFT (¶347) without either being read off
the path.

## The out-of-plane column's limitation

`oop` is the angle between Nu→C and the C4x/O2x/N1x plane, which ceases to be the
carbon's plane once the carbon pyramidalises. It peaks at **63.8°** (`scan_10`)
and then under-reports. It is the honest diagnostic early, where the objection
to this geometry was raised; Nu-C=O and the angle sum are the honest ones late.

## What it does not say

It says nothing about the pose. The reactant's meropenem centroid is still
**6.11 Å** from 7UHI's experimental mode
([[aspxtb8-is-substrate-bound-but-not-a-near-attack-complex]]), and the 2.8 Å of
hydroxide travel and 67° of angle change measured here are the reorganisation
¶281 predicted would inflate any barrier computed from this reactant. That cost
is inside the barrier, so the number is an **upper bound with a known
sign** - not evidence against the path. (22.71 when written; **24.535** at
def2-SVP and **30.133** at def2-TZVPD since ¶369)
([[the-barrier-is-scored-along-the-scan]]).

It also says nothing about leg 2, whose coordinate has no proton source, and
nothing about sampling: one snapshot, no QM/MM MD
([[no-crystal-derived-pose-has-ever-been-equilibrated]]).

## Supports
- [[question-can-burgi-dunitz-coexist-with-carbonyl-on-one-zinc]]
- [[the-barrier-is-scored-along-the-scan]]
- [[nucleophile-is-zn-bound-water-with-neutral-lys226]]
