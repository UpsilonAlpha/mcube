#!/usr/bin/env python3
"""CSR-1 wrapper: the generic gate is `mcube sections` (src/mcube/sections.py).

Nothing in the gate was ever project-specific, so it moved into the package
where every project can use it. This file stays so that the command typed by
hand from a run directory keeps working unchanged:

    python docs/csr/sections.py docs/csr/site.yaml <name> --dry-run

which is the same as

    mcube sections docs/csr/site.yaml <name> --dry-run

It forwards argv verbatim and returns the same exit code. Nothing is configured
here: `sections` needs no project defaults, because the site file given on the
command line already says which protein it is.
"""
import sys

from mcube.sections import cli

if __name__ == "__main__":
    sys.exit(cli())
