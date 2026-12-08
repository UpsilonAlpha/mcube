#!/usr/bin/env python
"""CSR-1 wrapper: the generic tool is `mcube convergence` (src/mcube/convergence.py).

    python docs/csr/convergence.py md_eq6_results

is the same as

    mcube convergence md_eq6_results --site-residues 88,90,92,93,164,186,225,226

The residue list is the one project-specific thing the old script carried, as a
module constant: the active-site residues this project's argument turns on, in
our own numbering (see `docs/csr/README.md` on numbering). It lives here now,
and the package knows no residue numbers at all. Pass `--site-residues`
explicitly to override it.

`convergence.sh` and `conv_relax10.sh` call this file, so they are unaffected.
"""
import sys

from mcube.convergence import main

# Our numbering, not the alignment's. See docs/csr/README.md.
SITE_RESIDUES = "88,90,92,93,164,186,225,226"


def _with_default(argv):
    """Add this project's site residues unless the caller named their own."""
    if any(a == "--site-residues" or a.startswith("--site-residues=")
           for a in argv):
        return argv
    return argv + ["--site-residues", SITE_RESIDUES]


if __name__ == "__main__":
    sys.exit(main(_with_default(sys.argv[1:])))
