#!/usr/bin/env python
"""CSR-1 wrapper: the generic gate is `mcube frozen-check` (src/mcube/frozen_check.py).

    python docs/csr/frozen_check.py REACTANT.pdb PRODUCT.pdb --origin B:1:ZN

is the same as

    mcube frozen-check REACTANT.pdb PRODUCT.pdb --origin B:1:ZN

argv is forwarded verbatim and the exit code is the gate's own (0 pass, 1 not
computable, 2 the pair is not one system in two geometries, 3 fail). The origin
is this project's catalytic zinc and is given on the command line, as
`docs/csr/site.yaml` records next to each endpoint pair.
"""
import sys

from mcube.frozen_check import main

if __name__ == "__main__":
    sys.exit(main())
