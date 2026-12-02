# Local copies of CSR coordinate files

`*.pdb` here is **gitignored, with no exceptions** — this directory is for
having frames to hand locally (PyMOL, measurement, figures), never for version
control. Structures belong on Bunya, where they are inputs to further jobs.

**⚠ THE RULE CHANGED ON 2026-12-02 AND MOST OF THIS FILE DESCRIBES THE OLD
ONE.** The user: *"don't put structures in the mcube repo going forward - that's
for the tool only - use something like the binder-physics repo for transferring
files."* So the git transport described under "How these got here" below is
**RETIRED**. It is left in place because five structures still travel by it
historically and the regeneration commands are still correct, but **do not add a
structure to this repo.** Use a data repo, or the code-server upload for
anything that must not be published at all.

## Which repo a structure belongs in

**Library holds reference structures; simulation work stays in mcube.** The
user's rule, 2026-12-02. A crystal structure, a PDB-deposited reference, an
experimental coordinate set - those live in the private `UpsilonAlpha/Library`
checkout under `University/Year1/Structures/CSR`. Anything this pipeline
*produced* - minimised frames, scan points, built complexes, transferred poses -
belongs here, under `mcube`, whatever its provenance.

`dmcsr_mich_metal.pdb` and `dmcsr_mich_pocket.pdb` are therefore **here**: they
are builds, not references. The crystal they were built from,
`dmCSR_2metal.pdb`, is the reference and lives in Library.

**And that is why the GitHub route cannot carry them.** `mcube` is a PUBLIC
repo. The transport described below - `*_nowat.pdb` tracked, pushed on Bunya,
pulled here - publishes whatever rides it. `dmcsr_mich_*.pdb` are derivatives of
an unpublished in-house crystal structure, so they are held by
`.gitignore:11  docs/csr/structures/*.pdb` and **must not be given a name that
the `!*_nowat.pdb` exception lets through**. The first build was called
`dmcsr_mich_nowat.pdb` and that exception would have committed it.

Moving them into Library is not the way out of this, because it puts simulation
output in the reference repo. Nor do they belong in **this** repo, which is for
the tool. A **data repo** - binder-physics or one like it - is where a structure
that needs to travel goes, and anything derived from unpublished crystal
coordinates needs that repo to be private, or the code-server upload instead.

`dmcsr_mich_metal.pdb` went up by code-server upload on 2026-12-02 and now lives
at `/scratch/user/uquadhik/CSR/CSR_dm/dmcsr_mich_metal.pdb`, verified
byte-identical to the local copy by md5 (`fb0de589...`). It stays gitignored
here.

## What is here, pulled through the code-server read route

| file | source on Bunya | what it is |
| --- | --- | --- |
| `l1_in_relax10.pdb` | written by `refstruct.py transfer`, ¶247 | 7UHI's moxalactam (`MX0`, 23 atoms) fitted onto `relax10`'s zinc site, RMSD 0.310 Å. The experimental Michaelis geometry **in our frame** — the reference ¶247 measured the 6.20 Å centroid separation against |

Regenerate `l1_in_relax10.pdb` with, from `CSR_mich/`:

    F=A:105:NE2=A:88:NE2,A:181:NE2=A:164:NE2,A:109:CG=A:92:CG
    python $R/refstruct.py transfer /scratch/user/uquadhik/refs/7UHI.pdb \
      md_relax10_results/NVTtrajectory_lastframe.pdb \
      --ligand=A:303:MX0 --zn=B:1:ZN --fit=$F --out=l1_in_relax10.pdb

The ligand residue name is **`MX0`**, not `MOX` — searching for the latter
finds nothing.

## How these got here: the remote, not a download  [RETIRED 2026-12-02]

**This mechanism is no longer to be used** - see the warning at the top. It is
recorded because the five tracked files arrived this way and because the
`.gitattributes` note below still matters to anything that does the same thing
in a data repo.

Both this machine and Bunya have the same `mcube` checkout and the same GitHub
remote, so a stripped frame travelled by `git push` on Bunya and `git pull`
here. `*_nowat.pdb` was **tracked** for exactly that reason; full solvated
frames, trajectories and `.csv` never were.

`.gitattributes` marks `*.pdb`, `*.xyz` and `*.cif` as `-text` so no
line-ending conversion happens and a round-tripped frame is byte-identical.

Each file was checked after arriving by recomputing distances the decision log
already records — `relax10` Zn-OD2 5.153 / Zn-OD1 4.327 / Zn-CG 5.192 /
Zn-NZ 5.276, `aspxtb8` 5.092 / 5.830 / 5.777 / 5.044, `prodpull` 4.465 / 4.852
/ 5.131 / 5.474 — all reproduced to the third decimal. That is also the test
that `strip_water.py` is faithful.

## The full solvated frames, and how to get them

There is **no SSH private key on this machine** — `~/.ssh/` holds only
`known_hosts`, with `bunya.rcc.uq.edu.au` in it. So `scp` cannot authenticate
non-interactively, and the code-server read route returns file contents through
the assistant's context, which a 4 MB frame will not fit in usefully.

Run `pull-from-bunya.sh` yourself to fetch them; it will ask for your Bunya
credentials, which is the step that cannot be automated from here.
