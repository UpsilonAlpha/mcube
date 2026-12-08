#!/usr/bin/env python3
"""Does every section run the region of the section that produced its structure?

    mcube region-check site.yaml                     # from the run directory
    mcube region-check site.yaml --config config.yaml --strict

The defect this reports is **a structure optimised with one movable set,
consumed by a calculation using another.** It has no symptom in the output: the
consuming run completes normally and its energy is measured against a geometry
that is not a stationary point of its own surface. Found by hand three times in
the CSR-1 project, once at ~100 kcal/mol of pure MM term and once on a barrier
that was about to be published; `docs/csr/region_check.py` keeps that history.

`mcube frozen-check` checks the companion condition - that the region contains
every atom differing between two endpoints. Nothing checked this one.

It is a separate gate rather than a `require:` key in the site file because
`require` refuses keys it does not know, so adding one would reject every site
file written before it. Run it at each stage handoff.

**What it compares.** For each section with a structure input, the producing
section is read off the path - a job script writes `<stage>_<name>`'s output
under `<outputs>/<stage>_<name>/`, `--outputs` naming that tree - and these keys
are compared as the two runs EFFECTIVELY resolve them, the section's own value
first and the base `qmmm.inputs` second:

    qm_residues        the QM region
    actradius          the active region's radius
    actregion_origin   what it is centred on

Resolving against the base is the whole point. A section that sets no
`actradius` at all reads as consistent if only its own `inputs` are consulted,
while it silently inherits a different one from the base block.

A difference is not automatically wrong: a re-minimising stage may widen its
region on purpose, and says so in `require.same_as.except`. This gate does not
try to read intent; it prints what differs and leaves the judgement to the
reader. `--strict` exits 1 on any difference in a frozen or barrier-reporting
stage, for use as a gate.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import yaml

# The region a run resolves, in `resolve_actatoms`'s own terms.
REGION_KEYS = ("qm_residues", "actradius", "actregion_origin")

# Structure inputs, in the order a section's own region is derived against.
STRUCTURE_KEYS = ("pdb_file", "reactant_pdb", "product_pdb")

# Stages that resolve no QM region at all, so comparing one is meaningless.
NO_QM_STAGES = ("preprocess", "md", "postprocess")

# **Severity is a property of the CONSUMING stage.** A stage that re-minimises
# what it is given may widen the region freely - that is how a region gets fixed,
# and is the FIX rather than the defect. A stage that holds the structure fixed
# cannot:
#
#   neb   FREEZES both endpoints. A structure optimised with a narrower region
#         is not a stationary point of the path's surface, and every interior
#         image is measured from it. Measured once at ~100 kcal/mol, all MM
#   ts    re-optimises, but it reports the barrier, so a region narrower than
#         the path that produced the guess puts the mismatch in the reported
#         number
#
#   qmmm  a free optimisation - it relaxes whatever the new region frees
#   scan  constrained per point, but still re-minimises the region
#
# So `neb` and `ts` differences are failures and the rest are information. A
# `scan` or `qmmm` difference still matters when its OUTPUT feeds a `neb`, and
# that shows up as the neb's own row rather than as the scan's.
STRICT_STAGES = ("neb", "ts")

# A job script writes a section's output under `<outputs>/<stage>_<name>/`, which
# is the only link from a consumed file back to the run that produced it. mcube
# does not create that tree, so which directory it is belongs to the project's
# job script; `run.slurm` and the README both use `protdft`, which is therefore
# the default, and `--outputs` names another.
DEFAULT_OUTPUTS = "protdft"


def output_dir_re(outputs: str = DEFAULT_OUTPUTS):
    """The pattern that reads a producing section off a consumed path."""
    return re.compile(r"(?:^|/)%s/([a-z]+_[A-Za-z0-9_]+)/" % re.escape(outputs))


def producing_section(path: str, outputs: str = DEFAULT_OUTPUTS):
    """The `<stage>_<name>` that wrote this file, or None if nothing did."""
    found = output_dir_re(outputs).search(path or "")
    return found.group(1) if found else None


def effective(inputs, base, key):
    """A key as the run resolves it: its own value, else the base block's."""
    if key in (inputs or {}):
        return (inputs or {})[key]
    return (base or {}).get(key)


def declared_except(body):
    """Keys the section already says, in its own `require`, may differ.

    Two signals, both existing vocabulary, because adding a `require` key would
    make `sections.py` reject the file (it refuses keys it does not know):

      `same_as.except`  names keys that differ from a named reference
      `equals`          pins a key to a value, which is the author stating it

    `equals` counts only for a re-minimising stage. For a `neb` it would let a
    section declare its way out of the one condition that matters: pinning
    `actradius: 9` says nothing about whether a frozen endpoint is a minimum of
    9 A, which is precisely the thing that goes wrong.
    """
    require = body.get("require") or {}
    same = require.get("same_as") or {}
    keys = set() if isinstance(same, str) else set(same.get("except") or [])
    if body.get("stage", "qmmm") not in STRICT_STAGES:
        keys |= set((require.get("equals") or {}).keys())
    return keys


def describe(value):
    if value is None:
        return "(unset)"
    if isinstance(value, dict):
        # A QM region: chain -> {resid: name}. Summarise, since the full dict is
        # unreadable in a table and the point is only whether two differ.
        return "{%s}" % ", ".join(
            "%s:%s" % (chain, ",".join(str(r) for r in sorted(residues)))
            for chain, residues in sorted(value.items()))
    return repr(value)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("site")
    parser.add_argument("--config", default="config.yaml",
                        help="the run's config.yaml, for the base qmmm.inputs "
                             "and for sections already written (default: ./config.yaml)")
    parser.add_argument("--strict", action="store_true",
                        help="exit 1 if any section differs from its producer")
    parser.add_argument("--only", help="check just this section")
    parser.add_argument("--outputs", default=None,
                        help="the directory a job script writes `<stage>_<name>/` "
                             "under, which is how a consumed path names the run "
                             "that produced it (default: %s)" % DEFAULT_OUTPUTS)
    args = parser.parse_args(argv)

    outputs = args.outputs or DEFAULT_OUTPUTS
    print("[INFO] producing-run directory: %s (%s)"
          % (outputs, "--outputs" if args.outputs else "default"))

    site = yaml.safe_load(open(args.site)) or {}
    sections = site.get("sections") or {}

    config_path = Path(args.config)
    written = {}
    base = {}
    if config_path.is_file():
        written = yaml.safe_load(open(config_path)) or {}
        base = ((written.get("qmmm") or {}).get("inputs")) or {}
    else:
        print("[WARN] no %s, so the base `qmmm.inputs` is unknown and a section "
              "that inherits a key will read as `(unset)` rather than as what it "
              "will actually run. An inherited key is exactly the case this gate "
              "exists for, so this run cannot rule it out." % args.config)

    def inputs_of(section_key):
        """A written section's inputs, else the site file's, else None."""
        from_config = (written.get(section_key) or {}).get("inputs")
        if from_config is not None:
            return from_config, "config.yaml"
        for name, body in sections.items():
            if "%s_%s" % (body.get("stage", "qmmm"), name) == section_key:
                return (body.get("inputs") or {}), "site.yaml"
        return None, "nowhere"

    rows, differing, informational, unknown_producer = [], [], [], []
    for name, body in sorted(sections.items()):
        if args.only and name != args.only:
            continue
        stage = body.get("stage", "qmmm")
        if stage in NO_QM_STAGES:
            continue
        inputs = body.get("inputs") or {}
        allowed = declared_except(body)
        for key in STRUCTURE_KEYS:
            path = inputs.get(key)
            if not path:
                continue
            producer = producing_section(path, outputs)
            if producer is None:
                unknown_producer.append((name, key, path))
                continue
            produced_inputs, where = inputs_of(producer)
            if produced_inputs is None:
                unknown_producer.append((name, key, path + "  [no such section]"))
                continue
            diffs = []
            for rk in REGION_KEYS:
                mine = effective(inputs, base, rk)
                theirs = effective(produced_inputs, base, rk)
                if mine != theirs:
                    diffs.append((rk, theirs, mine, rk in allowed))
            rows.append((name, stage, key, producer, where, diffs))
            if any(not declared for _, _, _, declared in diffs):
                (differing if stage in STRICT_STAGES else informational).append(
                    "%s (%s <- %s)" % (name, key, producer))

    print("Region consistency: does each section run the region of the section "
          "that produced its structure?")
    print("Compared as each run resolves them (section value, else the base "
          "`qmmm.inputs`): %s" % ", ".join(REGION_KEYS))
    print()
    for name, stage, key, producer, where, diffs in rows:
        if not diffs:
            print("  [OK]    %-12s %-6s %-14s <- %s" % (name, stage, key, producer))
            continue
        print("  [%s] %-12s %-6s %-14s <- %s   (producer read from %s)"
              % ("FAIL   " if stage in STRICT_STAGES else "differs",
                 name, stage, key, producer, where))
        for rk, theirs, mine, declared in diffs:
            print("        %-18s %s: %s" % (rk, producer, describe(theirs)))
            print("        %-18s %s: %s%s"
                  % ("", name, describe(mine),
                     "   [declared in require.same_as.except]" if declared else ""))

    if unknown_producer:
        print()
        print("  Not checked - the structure was not written by a section "
              "(a crystal, an md_* result, or a hand-built file):")
        for name, key, path in unknown_producer:
            print("    %-12s %-14s %s" % (name, key, path))

    print()
    if differing:
        print("FAIL - a frozen or barrier-reporting stage runs a different "
              "region from the run that produced its structure:")
        for item in sorted(set(differing)):
            print("    %s" % item)
        print("  A NEB endpoint that is not a minimum of the path's own region "
              "has been measured at ~100 kcal/mol, all of it in the MM term, and "
              "a TS refined with fewer atoms free than its own path puts the "
              "mismatch in the reported barrier. Fix it by re-minimising the "
              "structure with the consuming section's region, never by widening "
              "the consumer to match - that re-creates the same defect from the "
              "other side.")
    else:
        print("No strict-stage differences: every `neb` endpoint and `ts` guess "
              "runs the region of the run that produced it.")
    if informational:
        print()
        print("Information - a re-minimising stage widening or changing its "
              "region, which is usually deliberate and is how a region gets "
              "fixed. It matters only where the OUTPUT then feeds a `neb`:")
        for item in sorted(set(informational)):
            print("    %s" % item)
    return 1 if (args.strict and differing) else 0


if __name__ == "__main__":
    sys.exit(main())
