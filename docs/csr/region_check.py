#!/usr/bin/env python3
"""CSR-1 wrapper: the generic gate is `mcube region-check` (src/mcube/region_check.py).

    python docs/csr/region_check.py docs/csr/site.yaml --strict

is the same as

    mcube region-check docs/csr/site.yaml --strict

argv is forwarded verbatim and the exit code is the gate's own. `--outputs`
already defaults to `protdft`, which is what `docs/csr/run.slurm` writes under,
so nothing is pinned here either.

**Why this gate exists, in this project's own history.** The defect is a
structure optimised with one movable set, consumed by a calculation using
another, and it was found by hand three times, each time one stage further on:

    D207   endpoint optimisations held active-region waters rigid while the NEB
           left them free                                  -> rigid_water: false
    D317   aspxtb8/attackmin relaxed 481 atoms at 8 A while step1 freed 665 at
           9 A. Every interior image came out ~100 kcal/mol below both
           endpoints, all of it in the MM term, and the run was unusable
    D320   saddle1/saddle2 inherited `actradius: 8` from the base `qmmm.inputs`
           while refining a 9 A path. That one would have landed on the
           PUBLISHED barrier rather than on an intermediate quantity

D318 is why it is a tool rather than a habit. Run it at each stage handoff, as
`frozen_check.py` is run.
"""
import sys

from mcube.region_check import main

if __name__ == "__main__":
    sys.exit(main())
