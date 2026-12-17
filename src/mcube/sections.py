"""Add calculations from a site file to config.yaml, checking every selector first.

    mcube sections site.yaml <name> [<name> ...]
    mcube sections site.yaml --list

Nothing here knows which protein it is: the sections, the selectors and the
structures all come from the site file given on the command line, so one tool
serves every project. A project that types a longer path by hand can keep a
one-line forwarding wrapper beside its own site file (see `docs/csr/sections.py`)
and the invocation it has always typed keeps working.

Replaces the one-off `mk_*.py` scripts: a new calculation is a few lines of YAML
in site.yaml rather than a new Python file. Each named section is written to
config.yaml as `<stage>_<name>`, which is the section name to pass to mcube.

Nothing is written unless every structure the section names exists and every
atom selector in it resolves in that structure. The selector check exists
because a scan whose second coordinate starts beyond hydrogen-bond distance is
not a proton transfer, and two days of compute were lost to exactly that before
it was added.

The structure is `inputs.pdb_file` (for `neb`, `reactant_pdb` and
`product_pdb`), which is also what mcube reads: there is no separate `start` key
any more and no structure on the command line, so one place says which structure
a calculation used and that place is checked here. Paths are read against the
config's directory, as mcube reads them.

Two optional blocks beside `stage` and `inputs` keep a new calculation from
needing a hand-written launcher, which is what the per-run shell scripts this
replaced were, and why they kept diverging:

    require:                    # refused before anything is written
      unset: [restraints, opt_constraints, constraints]
      equals: {charge: 2, rigid_water: false}
      same_as: {section: ref, except: [qm_engine, dft_basis, opt_maxiter]}
      producer: {section: md_relax, rmsd_spread_last4: {max: 0.10}}
    submit: {cores: 8, mem: 16G, time: "24:00:00", partition: general}

`unset` names keys that must be absent or falsy, `equals` keys that must hold a
given value, and `same_as` says this section is another one with a named list of
differences - which is the only way a two-arm comparison can be trusted, since a
comparison with a second variable changed by accident decides nothing. `same_as`
compares against the reference section **as written in config.yaml**, i.e. what
the job will actually read, falling back to site.yaml if it has not been written
yet and saying which it used.

`producer` is the one check that reads an OUTCOME rather than a configuration:
it reads the named section's own `results` in config.yaml and bounds a recorded
number, so a stage can refuse to start from a run that did not settle. Every
other key here would have passed a chain of three runs whose structure was being
destroyed, because nothing about the configuration was wrong - what was wrong was
what came out. A bound on a key the producer never recorded is a refusal, not a
pass.

`equals` and `unset` read deliberately different things, and the report names
which for every key. `equals` is about the value the run USES, so it is checked
against the base-merged view - a key the section never states still counts, at
whatever `<stage>.inputs` says, because that is what mcube hands the stage.
`unset` is about what the SECTION states, so it is not merged: it exists to stop
a hand-written list from silently overriding something the stage detects for
itself, and a value the base supplies is not that mistake.

`submit` is the resources, and `--submit` runs the `sbatch` line this script
prints (`--dry-run` prints it and writes nothing). So a new arm is a section in
site.yaml and nothing else.

**Every check names itself and says what it came out as (¶356).** This used to
print `Checks passed` on a dry run and `9 selectors checked` on a write, and
neither says *which* checks or *which* selectors - so the only way to learn what
a pass covered was to read this file and find that the selector check sits above
the `--dry-run` branch. A gate that reports only its failures leaves "passed"
meaning "some unnamed set of checks, possibly empty", which is how
`0 selectors checked` went unread until ¶128. The report is identical on
`--dry-run` and on write, because the checks are identical and only the writing
differs.

It also prints, for every key the stage will read, whether the value is STATED
in the section or INHERITED from the base `<stage>.inputs` block. Those two look
identical in every other output and are not the same thing: a section that
inherits `actradius` runs correctly today and changes meaning the day the base
block does, with nothing printed to say so. That is D317 and D320.
`region_check.py` already resolves keys this way; this prints the provenance
instead of leaving the reader to know it.
"""
from __future__ import annotations

import os
import sys
import textwrap
from pathlib import Path

import yaml

# `restraints` belongs in this list and was missing until ¶128: an `md` section
# whose only selectors are in its restraint list printed `0 selectors checked`
# and wrote the section anyway. That is the one place a bad selector is most
# expensive - `md.md_restraints` passes the list through `resolve_atoms`, so a
# name that does not resolve surfaces hours into a run rather than here. The
# third element of each row is a distance, not a selector, and `walk` ignores
# it because it only collects strings with exactly two colons.
SELECTOR_KEYS = ("atoms", "atoms2", "opt_constraints", "constraints", "coordination",
                 "monitor", "monitor_angles", "hessian_atoms",
                 "partial_hessian_atoms",
                 "actregion_origin", "restraints")

# Structure keys, in the order a section's selectors are checked against: for a
# NEB the two endpoints are one system in two geometries, so the reactant's
# atom order is the one the selectors have to resolve in.
STRUCTURE_KEYS = ("pdb_file", "reactant_pdb", "product_pdb")


def selectors_in(inputs):
    """Every 'chain:resid:atom' string anywhere in a section's inputs."""
    found = []

    def walk(value):
        if isinstance(value, str) and value.count(":") == 2:
            found.append(value)
        elif isinstance(value, (list, tuple)):
            for v in value:
                walk(v)
        elif isinstance(value, dict):
            for v in value.values():
                walk(v)

    for key in SELECTOR_KEYS:
        if key in inputs:
            walk(inputs[key])
    return found


# Whole-residue selectors, which are `chain:resid:RESNAME` and so look exactly
# like an atom selector to `walk` - three fields, two colons - while resolving
# against a different index. They are checked here for the same reason the atom
# ones are: `remove_residues` DELETES what it names, so a selector written
# against an earlier build is the one mistake that cannot be noticed by reading
# the output (¶196).
RESIDUE_KEYS = ("remove_residues",)


def residues_in(inputs):
    """Every whole-residue selector in a section's inputs."""
    found = []
    for key in RESIDUE_KEYS:
        value = inputs.get(key)
        if isinstance(value, dict):
            for chain, residues in value.items():
                items = (residues.items() if isinstance(residues, dict)
                         else [(r, "") for r in residues])
                found += ["%s:%s:%s" % (chain, r, n) for r, n in items]
        elif isinstance(value, (list, tuple)):
            found += [v if isinstance(v, str) else ":".join(str(x) for x in v)
                      for v in value]
    return found


def residue_index(pdb_path):
    return {"%s:%s:%s" % (line[21], line[22:26].strip(), line[17:20].strip())
            for line in open(pdb_path)
            if line.startswith(("ATOM", "HETATM"))}


def atom_index(pdb_path):
    index = {}
    for i, line in enumerate(l for l in open(pdb_path)
                             if l.startswith(("ATOM", "HETATM"))):
        index["%s:%s:%s" % (line[21], line[22:26].strip(), line[12:16].strip())] = i
    return index


# Keys that are properties of the submission rather than of the calculation, so
# they never reach `inputs` and never take part in a `same_as` comparison.
SUBMIT_KEYS = ("cores", "mem", "time", "partition", "extra")

NL = chr(10)


def _flat(value):
    """A value as it compares, with `false` and `0` kept apart.

    Python says `False == 0` and `True == 1`, so without this a gate reading
    `equals: {rigid_water: false}` would be satisfied by `rigid_water: 0`, and
    `actradius: 0` by `actradius: false`. Those mean the same thing today and a
    gate that cannot tell them apart is a gate that will one day pass something
    it was written to stop. Comparing (is-a-bool, value) costs nothing.
    """
    return (isinstance(value, bool), value)


def check_producer(name, require, written):
    """(problems, notes) for `require.producer`: a check on what a run MEASURED.

    Every other key in a `require:` block checks configuration - what a stage was
    asked to do. This one checks what the stage it depends on actually produced,
    by reading that section's own `results` in config.yaml. The gap it closes is
    the one that let three stages in a row pass every check while the structure
    they were passing along became unusable: `equals` and `unset` could not have
    seen it, because nothing about the configuration was wrong.

        require:
          producer:
            section: md_dmeq2
            rmsd_spread_last4: {max: 0.10}

    A bound on a key the producer never recorded is a refusal, not a pass: the
    whole point is to stop a frame whose convergence is unknown, and "unknown"
    is the commonest way for it to be unknown.
    """
    spec = dict((require or {}).get("producer") or {})
    if not spec:
        return [], []
    section = spec.pop("section", None)
    problems, notes = [], []
    if not section:
        return (["%s: require.producer needs a `section:` naming the run whose "
                 "results are being checked" % name], [])
    results = ((written.get(section) or {}).get("results") or {})
    if not results:
        return (["%s: require.producer names `%s`, which has no `results` in "
                 "config.yaml - it has not run, so there is nothing to check"
                 % (name, section)], [])
    for key, bound in spec.items():
        got = results.get(key)
        if got is None:
            problems.append("%s: `%s` has no `%s` in its results, so this "
                            "cannot be checked - run it with a version that "
                            "records it" % (name, section, key))
            continue
        bound = bound if isinstance(bound, dict) else {"max": bound}
        for how, limit in bound.items():
            if how == "max" and got > limit:
                problems.append("%s: `%s.%s` is %r, over require.producer's "
                                "max of %r" % (name, section, key, got, limit))
            elif how == "min" and got < limit:
                problems.append("%s: `%s.%s` is %r, under require.producer's "
                                "min of %r" % (name, section, key, got, limit))
            elif how not in ("max", "min"):
                problems.append("%s: require.producer understands `max` and "
                                "`min`, not `%s`" % (name, how))
            else:
                notes.append(("producer", "%s.%s = %r - within %s %r"
                              % (section, key, got, how, limit)))
    return problems, notes


def check_require(name, inputs, require, reference_inputs, reference_from,
                  resolved=None):
    """(problems, notes) for a section's own `require:` block.

    `problems` refuse the write. `notes` are (label, text) rows saying what was
    checked and what it came out as, so a passing gate is as legible as a
    failing one - see the module docstring on why a count is not a report.

    Every check is declarative and lives in site.yaml, so a new arm needs no
    script. `same_as` is the one that earns its keep: it is what makes a pair of
    runs a controlled comparison rather than two runs.

    `resolved` is `resolved_inputs(...)`: every key the stage will actually
    read, base-merged, with provenance. `equals` is checked against THAT and
    not against the section's own `inputs`, because `equals` asserts the value
    the run uses and mcube merges a section over the base `<stage>.inputs`
    block (`md.md_inputs`, `cli.env_exports`). Checking the bare section
    refused `dmmin` for `implicit`/`temp` being None when `md.inputs` sets both
    to exactly what the gate asked for - a gate failing on a value that is
    right is the same defect as one passing on a value that is wrong, because
    both teach the next reader to route around it.

    `unset` stays deliberately section-scoped, and its message says "here": it
    exists so a hand-written list cannot silently win over something the stage
    detects (`dmmin`'s `restraints: null` against `coordination_redetect`), and
    that is a statement about what the SECTION says, not about what resolves.
    The asymmetry is the point, so both are named in the notes.
    """
    problems, notes = [], []
    if not isinstance(require, dict):
        return ([u"%s: `require` must be a mapping, not %s"
                 % (name, type(require).__name__)], notes)
    unknown = sorted(set(require) - {"unset", "equals", "same_as", "producer"})
    if unknown:
        problems.append("%s: require has no %s - only unset, equals, same_as"
                        % (name, ", ".join(unknown)))

    unset = list(require.get("unset") or [])
    for key in unset:
        if inputs.get(key):
            problems.append("%s: `%s` must not be set here, and is: %r"
                            % (name, key, inputs[key]))
    if unset:
        notes.append(("unset", "%s - not stated in this section"
                      % ", ".join(unset)))

    # A caller that passes nothing gets the section's own inputs, which is what
    # this read before the base block was merged in: no silent change of answer
    # for anything outside `main`, and the provenance still says which it was.
    if resolved is None:
        resolved = [(key, inputs[key], "STATED") for key in sorted(inputs)]
    where = {key: (value, prov) for key, value, prov in resolved}
    for key, want in (require.get("equals") or {}).items():
        got, prov = where.get(key, (None, "set nowhere"))
        if _flat(got) != _flat(want):
            problems.append("%s: `%s` is %r (%s), and require.equals says %r"
                            % (name, key, got, prov, want))
        else:
            notes.append(("equals", "%s = %r - holds (%s)" % (key, got, prov)))

    same = require.get("same_as")
    if same:
        if isinstance(same, str):
            same = {"section": same}
        ref = same.get("section")
        allowed = set(same.get("except") or [])
        if not ref:
            problems.append("%s: require.same_as needs a `section`" % name)
        elif reference_inputs is None:
            problems.append(
                "%s: require.same_as names `%s`, which is neither in "
                "config.yaml nor defined in this site file, so there is "
                "nothing to compare against" % (name, ref))
        else:
            compared = sorted(set(reference_inputs) | set(inputs))
            differ = [k for k in compared
                      if _flat(reference_inputs.get(k)) != _flat(inputs.get(k))]
            diff = ["%s: %s=%r %s=%r"
                    % (key, ref, reference_inputs.get(key),
                       name, inputs.get(key))
                    for key in differ if key not in allowed]
            if diff:
                problems.append(
                    ("%s: require.same_as says this is `%s` apart from %s, but "
                     "these also differ (reference read from %s):" + NL + "      %s")
                    % (name, ref, ", ".join(sorted(allowed)) or "nothing",
                       reference_from, (NL + "      ").join(diff)))
            notes.append(("same_as", "%s, read from %s" % (ref, reference_from)))
            notes.append(("", "%d keys compared, %d differ: %s"
                          % (len(compared), len(differ),
                             ", ".join(differ) or "none")))
            notes.append(("", "declared in `except`: %s"
                          % (", ".join(sorted(allowed)) or "nothing")))
            # An `except` entry naming a key that does NOT differ is dead
            # wording: it says a difference is intended where there is none, so
            # the next reader trusts a guard that is guarding nothing. Not a
            # problem - the comparison is still controlled - but worth saying.
            idle = sorted(allowed - set(differ))
            if idle:
                notes.append(("", "in `except` but identical, so not needed: %s"
                              % ", ".join(idle)))
    return problems, notes


def reference_for(ref, available, written):
    """(inputs, where) for a `same_as` reference: config.yaml wins over site.yaml.

    config.yaml is what the job reads, so it is the honest thing to compare
    against; site.yaml is the fallback for a reference not written yet, and
    which one was used is reported rather than left to be guessed.
    """
    body = available.get(ref) or {}
    section = "%s_%s" % (body.get("stage", "qmmm"), ref)
    from_config = (written.get(section) or {}).get("inputs")
    if from_config is not None:
        return dict(from_config), "config.yaml (%s)" % section
    if body.get("inputs") is not None:
        return dict(body["inputs"]), "this site file (not yet in config.yaml)"
    return None, "nowhere"


def resolved_inputs(stage, inputs, written):
    """Every key the stage will read: (key, value, where it came from).

    mcube merges a section's `inputs` over the base `<stage>.inputs` block, so a
    key the section never states is still read, at whatever the base says. No
    output used to tell the two apart, and that is the whole of D317/D320: a
    value that resolves correctly by inheritance is indistinguishable from one
    the section stated, right up to the day the base block changes underneath
    it. The base is read from config.yaml, which is what the job reads.
    """
    base = (written.get(stage) or {}).get("inputs") or {}
    rows = []
    for key in sorted(set(base) | set(inputs)):
        if key in inputs:
            rows.append((key, inputs[key], "STATED"))
        else:
            rows.append((key, base[key], "INHERITED from %s.inputs" % stage))
    return rows


def print_report(section, report):
    """What was checked for one section, named rather than counted.

    Values are wrapped, never truncated: this output IS the documentation of
    what a run was given, and a `qm_residues` block or a `monitor` list cut off
    at the margin is the part a reader most needs.
    """
    print(section)
    pad = "    %-10s"
    for key, value, _ in report["given"]:
        print((pad + " %-14s %s  (%d atoms)")
              % ("structure", key, value, report["atoms"]))
    sels = sorted(set(report["sels"]))
    if sels and report["index"]:
        print((pad + " %d checked, every one resolved in that structure")
              % ("selectors", len(sels)))
        for sel in sels:
            print((pad + "   %-18s -> atom %d")
                  % ("", sel, report["index"][sel]))
    elif sels:
        # No structure is named here, so mcube takes the previous stage's
        # output and there is nothing to resolve against YET. Saying so is the
        # point: this is the one case where a pass covers no selector check.
        print((pad + " %d present but NOT CHECKED - this section names no "
               "structure, so the atom order is whatever the previous stage "
               "writes: %s") % ("selectors", len(sels), ", ".join(sels)))
    else:
        print((pad + " none in this section") % "selectors")
    resids = sorted(set(report["resids"]))
    if resids:
        print((pad + " %d checked, all present: %s")
              % ("residues", len(resids), ", ".join(resids)))
    if report["require"]:
        for label, text in report["require"]:
            print((pad + " %s") % (label, text))
    else:
        print((pad + " no require block on this section") % "require")
    rows = report["resolved"]
    print((pad + " %d keys the %s stage will read") % ("resolved", len(rows),
                                                       report["stage"]))
    for key, value, origin in rows:
        lines = textwrap.wrap(repr(value), 56) or ["{}"]
        print((pad + "   %-20s %-56s %s") % ("", key, lines[0], origin))
        for extra in lines[1:]:
            print((pad + "   %-20s %s") % ("", "", extra))


def sbatch_command(name, section, stage, submit, runner):
    """The sbatch line for a section's `submit:` block, as a list of words."""
    submit = submit or {}
    cmd = ["sbatch", "-J", name, "-p", str(submit.get("partition", "general")),
           "--cpus-per-task=%s" % submit.get("cores", 4),
           "--mem=%s" % submit.get("mem", "16G"),
           "-t", str(submit.get("time", "24:00:00"))]
    cmd += [str(x) for x in (submit.get("extra") or [])]
    return cmd + [runner, stage, section]


def main(site_file, names, submit=False, dry_run=False):
    # Imported here, not at module scope, so that `--help` and a usage error do
    # not need ASH/OpenMM importable - but every real invocation still does,
    # before anything is written, which is where that failure belongs.
    from .preprocess import _locked

    spec = yaml.safe_load(open(site_file))
    available = spec.get("sections") or {}
    if not names or names == ["--list"]:
        print("sections defined in %s:" % site_file)
        for name, body in available.items():
            inputs = body.get("inputs") or {}
            print("  %-14s %-6s %s" % (name, body.get("stage", "?"),
                                       inputs.get("pdb_file")
                                       or inputs.get("reactant_pdb")
                                       or "(from the previous stage)"))
        return

    unknown = [n for n in names if n not in available]
    if unknown:
        raise SystemExit("not in %s: %s" % (site_file, ", ".join(unknown)))

    # The config's directory, which is what mcube resolves these against - not
    # site.yaml's, which is in the repo and holds none of the run's structures.
    config = Path("config.yaml")
    if not config.is_file():
        raise SystemExit("no config.yaml here; run this from the run directory")
    home = config.resolve().parent
    # What the jobs actually read, so a `same_as` reference compares against the
    # written section rather than against the site file's intention.
    written = yaml.safe_load(open(config)) or {}
    # Check everything before writing anything.
    planned, reports, problems = {}, {}, []
    for name in names:
        body = available[name]
        stage, inputs = body.get("stage", "qmmm"), dict(body.get("inputs") or {})
        section = "%s_%s" % (stage, name)
        # A name that already starts with its own stage doubles the prefix, and
        # the doubled key is not what anyone then types: `sp_qmmm_ref` under
        # `stage: sp` is written as `sp_sp_qmmm_ref`, while `run.slurm sp
        # sp_qmmm_ref` looks up `sp_qmmm_ref` and finds nothing. That cost jobs
        # 31176144/31176145 (¶152), which died in 8 s with no `pdb_file`.
        if name == stage or name.startswith(stage + "_"):
            problems.append("%s: drop the `%s_` - sections.py writes this as "
                            "`%s`, while a job submitted as `%s` reads a "
                            "section of that name and finds nothing. "
                            "Name it `%s`."
                            % (name, stage, section, name,
                               name[len(stage) + 1:] or "<something>"))
            continue
        if "start" in body:
            problems.append("%s: `start` is gone; put the structure in "
                            "`inputs.pdb_file` (neb: `reactant_pdb` and "
                            "`product_pdb`), where mcube reads it" % name)
            continue
        if stage == "neb" and not all(inputs.get(k) for k in ("reactant_pdb", "product_pdb")):
            problems.append("%s: a neb section needs both `reactant_pdb` and "
                            "`product_pdb` in `inputs`" % name)
            continue
        # Paths are read against the config's directory, as mcube reads them.
        given = [(key, inputs[key], home / inputs[key])
                 for key in STRUCTURE_KEYS if inputs.get(key)]
        for key, value, path in given:
            if not path.exists():
                problems.append("%s: %s missing: %s" % (name, key, value))
        start = given[0][2] if given and given[0][2].exists() else None
        # Resolved once and kept, so the report can name the atom each selector
        # found without reading the structure a second time.
        index = atom_index(start) if start else {}
        sels = selectors_in(inputs)
        if start and sels:
            missing = [s for s in sels if s not in index]
            if missing:
                problems.append("%s: selectors not in %s: %s"
                                % (name, given[0][1], ", ".join(missing)))
        resids = residues_in(inputs)
        if start and resids:
            present = residue_index(start)
            missing = [r for r in resids if r.upper() not in
                       {x.upper() for x in present}]
            if missing:
                problems.append(
                    "%s: residues not in %s: %s. These are deleted by name, so "
                    "the name has to match what is there."
                    % (name, given[0][1], ", ".join(missing)))
        req_notes = []
        # Resolved once and handed to both: the gate has to judge the values the
        # run will read, and the report has to print the same ones.
        resolved = resolved_inputs(stage, inputs, written)
        if body.get("require"):
            same = (body["require"].get("same_as") or {})
            ref = same if isinstance(same, str) else same.get("section")
            ref_inputs, ref_from = (reference_for(ref, available, written)
                                    if ref else (None, "nowhere"))
            found, req_notes = check_require(name, inputs, body["require"],
                                             ref_inputs, ref_from, resolved)
            prod_found, prod_notes = check_producer(name, body["require"], written)
            found = list(found) + prod_found
            req_notes = list(req_notes) + prod_notes
            problems += found
        planned[section] = (inputs, given[0][1] if given else None,
                            sels + resids, body.get("submit"),
                            stage, name)
        reports[section] = {"given": given, "sels": sels, "resids": resids,
                            "index": index, "atoms": len(index),
                            "require": req_notes, "stage": stage,
                            "resolved": resolved}

    if problems:
        print("NOT WRITING. Problems:")
        for p in problems:
            print("  -", p)
        raise SystemExit(1)

    # The runner lives beside the site file, so nothing here needs a path from
    # the caller and the same command works from any run directory.
    runner = str((Path(site_file).resolve().parent / "run.slurm"))

    for section in planned:
        print_report(section, reports[section])

    if dry_run:
        print("DRY RUN - config.yaml not touched. Every check above passed for: %s"
              % ", ".join(planned))
        for section, (_, _, _, sub, stage, name) in planned.items():
            print("  " + " ".join(sbatch_command(name, section, stage, sub, runner)))
        return

    with _locked(config):
        data = yaml.safe_load(open(config))
        for section, (inputs, _, _, _, _, _) in planned.items():
            data[section] = {"inputs": inputs}
        yaml.safe_dump(data, open("config.yaml.edit.tmp", "w"),
                       sort_keys=False, default_flow_style=False)
        os.replace("config.yaml.edit.tmp", config)

    for section, (inputs, start, sels, _, _, _) in planned.items():
        print("%-26s WRITTEN  pdb=%s  (every check above passed)"
              % (section, start or "(from the previous stage)"))

    for section, (_, _, _, sub, stage, name) in planned.items():
        if not sub:
            continue
        cmd = sbatch_command(name, section, stage, sub, runner)
        print("submit: " + " ".join(cmd))
        if submit:
            import subprocess
            print(subprocess.run(cmd, capture_output=True, text=True).stdout.strip()
                  or "sbatch produced no stdout - check the error output")


def cli(argv=None):
    """`mcube sections` and the old `python sections.py ...` are this function.

    Deliberately the same hand-rolled parsing the script always had, so the
    command lines typed on a login node keep their exact behaviour: flags in any
    position, `--list` either as a flag or in place of a name, and the module
    docstring as the usage message when there is nothing to do.
    """
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        raise SystemExit(__doc__)
    do_submit = "--submit" in argv
    dry = "--dry-run" in argv
    rest = [a for a in argv if a in ("--list",) or not a.startswith("--")]
    if not rest:
        raise SystemExit(__doc__)
    main(rest[0], rest[1:], submit=do_submit, dry_run=dry)
    return 0


if __name__ == "__main__":
    sys.exit(cli())
