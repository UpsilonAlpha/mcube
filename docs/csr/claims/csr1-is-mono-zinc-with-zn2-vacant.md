---
type: claim
status: supported
entries: [¶22, ¶39, ¶40, ¶107, ¶131, ¶208, ¶402]
checked: [¶40, ¶107, ¶131, ¶402]
---

# CSR-1 is mono-zinc: the Zn2 site is vacant in the wild type, with Lys226 in it

The Zn2 ligand set in wild-type CSR-1 is **D-Q-K** (Asp92, Gln93, Lys226)
against the canonical D-H-H, so only one of the three can ligate a metal
(¶40). The positive evidence is the deposited construct itself: 6NC5's
`SEQADV` records mutate Gln93->His and Lys226->His, and only then does a metal
appear in the Zn2 pocket (ZN301, Asp91 OD2 1.95, His92 NE2 2.01, His225 NE2
2.04, HOH493 2.08; ¶39). **The only way anyone put a metal in Zn2 was to
engineer two of its ligands back.**

Vacancy in the wild type is still an inference from that, not a direct
observation - the wild-type files are apo and so cannot show an empty site
either (retractions.md section 3, on ¶131). The ITC affinity and the apo
wild-type crystals corroborate it from two further directions.

**Consequence for the mechanism:** there is no second metal to stabilise the
anionic leaving nitrogen, and no bridging position for the hydroxide. That is
the half of the canonical mechanism this enzyme does not have.

**¶402: VACANT OF A METAL, NOT OF ANYTHING - AND THE DIFFERENCE IS LOAD-BEARING.**
Every cation-substitution formulation of the thesis pictures a distant cation
reaching across an empty Zn2 pocket. Carrying 7UHI's and 5B15's metals into
¶235's def2-SVP QM/MM frame and enumerating every heavy atom within 3.0 Å of the
canonical Zn2 position finds, inside **2.4 Å**: the substrate carbonyl O2x
(**1.04 / 1.19 Å**), our zinc (1.70 / 1.92), a metal-bound water `HOH D3171`
(1.90 / 2.07), the nucleophile O01 (2.19 / 1.97) and the scissile carbon C4x
(2.23 / 2.31). The two independent fits place their Zn2 positions **0.485 Å**
apart, so a 1.2 Å core-CA fit error cannot empty that shell. **The reacting
group is in the pocket.** This node's claim about the metal is untouched; what is
withdrawn is the use of "vacant" to license an empty-pocket picture
(`retractions.md`).

## Supports
- [[thesis-mechanism-differs-from-canonical-b3]]
- [[lys226-occupies-the-zn2-site]]

## Supported by
- [[zn2-ligand-set-restored-by-q93h-k226h]]
- [[wild-type-csr1-crystals-contain-no-metal]]
- [[csr1-zn2-metal-affinity-is-weak]]
