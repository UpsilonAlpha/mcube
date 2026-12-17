#!/usr/bin/env python3

from __future__ import annotations
import argparse
import os
import re
import json
from pathlib import Path
from typing import Any, Dict, Optional

import openmm
from openmm import XmlSerializer, unit
from openmm.app import PDBFile, ForceField, CutoffNonPeriodic, HBonds

from ash import *

from .preprocess import (
    COORDINATION_FORCE,
    LIGAND_MAX,
    beyond_bond_length,
    compare_coordination,
    coordination_shell,
    pair_distances,
    report_coordination,
    report_restrained_pairs,
    restrained_pair_report,
    resolve_cores,
    resolve_forcefields,
    to_selectors,
    warn_beyond_bond_length,
    save_result,
    load_section,
    resolve_atoms,
    config_relative,
    check_coordination_atoms,
    find_coordinators,
)
from . import ions
from . import membrane as membrane_mod

# ==============================
# Unified run() function
# ==============================

def md_forcefields(inputs: Dict[str, Any], preprocess: Dict[str, Any],
                   config=None) -> list:
    """Force-field XML files: md.inputs overrides, else preprocess defaults + ligand XML.

    `config` is what the entries are read against; see
    `resolve_forcefields`."""
    ligand_forcefields = inputs.get("ligand_xml")
    if ligand_forcefields is None:
        ligand_forcefields = (preprocess.get("results") or {}).get("ligand_xml")

    default_forcefields = inputs.get("default_forcefields")
    if default_forcefields is None:
        default_forcefields = preprocess["inputs"]["default_forcefields"]
    default_forcefields = resolve_forcefields(list(default_forcefields), config) \
        if config is not None else list(default_forcefields)

    if ligand_forcefields:
        default_forcefields.append(ligand_forcefields)
    # Not read against the config's directory, unlike `pdb_file`: see mm_settings.
    return default_forcefields


def md_membrane(inputs: Dict[str, Any], preprocess: Dict[str, Any]) -> bool:
    """
    Whether this is a membrane system: `md.inputs.membrane`, else what preprocess built.

    It defaults to the preprocess setting because the two have to agree: a bilayer built
    by preprocess but run without the membrane barostat would be squeezed isotropically.
    """
    value = inputs.get("membrane")
    if value is None:
        value = (preprocess.get("inputs") or {}).get("membrane")
    return bool(value)



def apply_metal_parameters(mm, pdb_file: str, metals, which: str, forcefields=None,
                           qm_atoms=(), polarizabilities=None, c4_pairs=None) -> list:
    """Override the metals' Lennard-Jones terms with a published ion set.

    Amber's stock parameters put the metal-oxygen pair minimum too close - about
    1.69 A for Zn(II) against a real bond of 2.0-2.1 A - so the metal pulls
    donors in harder than it should. `1264` also adds the ion-induced-dipole
    C4 term. See ions.py for the sets and their sources; the work is done there
    so that md and the QM/MM stages share one implementation.
    """
    return ions.apply_metal_parameters(mm.system, PDBFile(pdb_file).topology, metals, which,
                                       forcefields=forcefields, qm_atoms=qm_atoms,
                                       polarizabilities=polarizabilities, c4_pairs=c4_pairs)


def build_md_theory(inputs: Dict[str, Any], preprocess: Dict[str, Any], pdb_file: str,
                    restraints, cores=None, config=None):
    """
    The classical system used by the md stage: force fields, HBond constraints,
    rigid water, 1.5 amu hydrogens and the harmonic distance restraints that
    hold the metal site. Returns (OpenMMTheory, force-field list).
    """
    default_forcefields = md_forcefields(inputs, preprocess, config)

    if inputs.get("implicit"):
        default_forcefields.append("implicit/gbn2.xml")
        pdb = PDBFile(pdb_file)
        topology = pdb.topology
        forcefield = ForceField(*default_forcefields)
        # ASH cannot change constraints or the nonbonded method of a system read from
        # xmlsystemfile, so they have to be set here.
        system = forcefield.createSystem(
            topology,
            nonbondedMethod=CutoffNonPeriodic,
            nonbondedCutoff=2.0 * unit.nanometer,
            constraints=HBonds,
            hydrogenMass=1.5 * unit.amu,
            soluteDielectric=1.0,
            solventDielectric=inputs.get("implicit_eps"),
        )

        # Assuming 'system' is your OpenMM System object
        with open('system.xml', 'w') as output:
            output.write(XmlSerializer.serialize(system))

        mm = OpenMMTheory(
            xmlsystemfile="system.xml",
            pdbfile=pdb_file,
            periodic=False,
            numcores=cores,
            platform=inputs.get("platform", "CPU"),  # e.g. CUDA on a GPU node
            properties=inputs.get("properties"),
            autoconstraints='HBonds',
            restraints=restraints,
            nonbondedMethod_noPBC='CutoffNonPeriodic',
            nonbonded_cutoff_noPBC=20,
        )

    elif md_membrane(inputs, preprocess):
        default_forcefields = membrane_mod.lipid_forcefields(
            default_forcefields, inputs.get("membrane_lipid_xml") or membrane_mod.LIPID_XML)
        topology = PDBFile(pdb_file).topology
        # Same reason as the implicit branch above: ASH cannot set constraints or the
        # nonbonded method on a system read from xmlsystemfile, so they are set here. On
        # top of that, ASH can only add an isotropic MonteCarloBarostat, which would tie
        # the bilayer area to its thickness, so the membrane barostat goes in here too.
        system = membrane_mod.membrane_system(
            topology,
            default_forcefields,
            temperature=inputs.get("temp"),
            nonbonded_cutoff=inputs.get("nonbonded_cutoff", membrane_mod.NONBONDED_CUTOFF),
            pressure=inputs.get("pressure", membrane_mod.PRESSURE),
            surface_tension=inputs.get("surface_tension", membrane_mod.SURFACE_TENSION),
            barostat_frequency=inputs.get("barostat_frequency", membrane_mod.BAROSTAT_FREQUENCY),
        )

        with open('system.xml', 'w') as output:
            output.write(XmlSerializer.serialize(system))

        mm = OpenMMTheory(
            xmlsystemfile="system.xml",
            pdbfile=pdb_file,
            periodic=True,
            numcores=cores,
            platform=inputs.get("platform", "CPU"),  # e.g. CUDA on a GPU node
            properties=inputs.get("properties"),
            autoconstraints='HBonds',
            restraints=restraints,
            rigidwater=True,
        )

    else:
        mm = OpenMMTheory(
            xmlfiles=default_forcefields,
            pdbfile=pdb_file,
            periodic=True,
            numcores=cores,
            platform=inputs.get("platform", "CPU"),  # e.g. CUDA on a GPU node
            properties=inputs.get("properties"),
            autoconstraints='HBonds',
            restraints=restraints,
            rigidwater=True,
        )
    return mm, default_forcefields


def md_inputs(config: str, section: Optional[str] = None) -> Dict[str, Any]:
    """`md.inputs`, overridden by `section`'s inputs.

    Layered so a second MD run - releasing a restraint, extending the time,
    starting from the first's last frame - inherits the first's whole setup and
    states only what differs. Both runs then read one
    `preprocess.results.coordination`, instead of a duplicated config directory
    whose copy can drift from the original - which is how a distance one run
    imposed came to be read as detected coordination by the next.
    """
    inputs: Dict[str, Any] = dict(load_section(config, "md").get("inputs") or {})
    if section and section != "md":
        inputs.update(load_section(config, section).get("inputs") or {})
    return inputs


def fill_restraints(rows, pdb_file: str, force: float = COORDINATION_FORCE) -> list:
    """`[i, j]` -> `[i, j, current_distance, COORDINATION_FORCE]`, filling what is absent.

    One rule for every pair, whatever it belongs to: a row with no distance is
    held where the structure already has it, and a row with no force constant
    gets `force` - `preprocess.inputs.coordination_force`, else the default.
    Give either explicitly in the row to override it.
    """
    rows = [list(r) for r in rows]
    bare = [r for r in rows if len(r) < 3]
    measured = dict(zip((frozenset(r[:2]) for r in bare), pair_distances(pdb_file, bare)))
    return [[r[0], r[1],
             r[2] if len(r) > 2 else measured[frozenset(r[:2])],
             r[3] if len(r) > 3 else force] for r in rows]


def check_coordination_present(preprocess_inputs: Dict[str, Any], results: Dict[str, Any]) -> None:
    """Refuse to run a metal system with no detected coordination to restrain.

    Without this the metal site is simply unrestrained and nothing says so: the
    run proceeds, `md.results.coordination_restraints` comes back empty, and the
    first sign of trouble is a donor sitting on the metal at a distance no real
    bond reaches - which is the failure this whole mechanism exists to prevent.

    The likely cause is a config written before `preprocess.results.constraints`
    was renamed to `coordination`, which is named explicitly because the fix is
    to re-run preprocess rather than to rename the key by hand: the rows now
    carry a measured distance and a force constant that the old ones did not.
    """
    if not (preprocess_inputs.get("metals") or []):
        return                                  # e.g. protein-protein: nothing to hold
    if results.get("coordination"):
        return
    stale = " `preprocess.results.constraints` is present, so this config predates the rename."         if results.get("constraints") else ""
    raise KeyError(
        "preprocess.inputs.metals is set but preprocess.results.coordination is "
        "empty, so the metal site would run unrestrained." + stale +
        " Re-run `mcube preprocess` on this config: its rows carry the distance "
        "each contact is held at and the force constant, which the old key did not. "
        "If the site is genuinely meant to be free, set metals to [] and say so.")


def md_restraints(inputs: Dict[str, Any], preprocess: Dict[str, Any], pdb_file: str):
    """Harmonic distance restraints: the detected metal coordination, plus any asked for.

    The coordination a force field has no bonded parameters for is held by
    restraint rather than rigid constraint. ASH, whose workflow this pipeline
    follows, sanctions the substitution directly - "we could also have added
    harmonic bond restraints instead of rigid constraints" - and it avoids both
    ways a constrained metal site fails: many constraints sharing one centre
    over-determine the constraint network, and OpenMM refuses a constraint that
    touches a massless atom. A restraint also carries no element-specific
    parameters, so it works for any metal without parameterisation.

    Both lists go through `fill_restraints`, so a pair named in
    `md.inputs.restraints` is treated exactly as a detected one: same default
    force constant, same "hold it where it is" if no distance is given. Nothing
    here distinguishes a residue from a ligand.

    `coordination_redetect: true` measures the coordination on `pdb_file` instead
    of taking what preprocess recorded, with the same `metals`, `cutoff`,
    `donor_elements` and `constraint_exclude_residues` from the preprocess
    inputs - the same rule, applied to the structure in front of the stage. That
    is how an edited frame runs at all: a proton has to leave one residue and
    join another, and a PDB residue's atoms must be contiguous, so any correct
    edit renumbers (D115). The distances come out different too, because they are
    the ones this structure actually has, which is the point - but it means such a
    run is not comparable with one that used the recorded numbers, so
    `coordination_source` records which happened.

    Returns (restraints, detected, source) with `detected` the auto-generated
    subset, so the results can record which restraints were a measurement and
    which were a choice.

    A note on "holding a contact where it already was asserts nothing new",
    which this docstring used to end on. It is true of the distance and false of
    the decision: holding it asserts that the contact is a BOND, and nothing
    here can tell a bond from a second-shell contact. D120 is the whole cost of
    that gap - a 2.80 A carboxylate contact, held because detection reached 3.0
    A, rotated its other oxygen onto the metal and put two QM/MM arms on a
    five-coordinate zinc. So every pair that will be restrained is now checked
    against `LIGAND_MAX` and reported if it is too long to be a bond, detected
    and configured alike.
    """
    preprocess_inputs = preprocess.get("inputs") or {}
    force = float(preprocess_inputs.get("coordination_force", COORDINATION_FORCE))
    asked = fill_restraints(resolve_atoms(inputs.get("restraints") or None, pdb_file) or [],
                            pdb_file, force)
    results = preprocess.get("results") or {}
    if inputs.get("coordination_redetect"):
        if not (preprocess_inputs.get("metals") or []):
            raise KeyError(
                "coordination_redetect needs `preprocess.inputs.metals` to say "
                "which elements are metals; there is nothing to detect without it.")
        print(f"[STEP] Re-detecting metal coordination on {pdb_file} "
              "(coordination_redetect)")
        _, saved = find_coordinators(pdb_file, preprocess_inputs)
        source = f"redetected on {Path(pdb_file).resolve().as_posix()}"
    else:
        check_coordination_present(preprocess_inputs, results)
        saved = results.get("coordination")
        # Rows that are still indices cannot say which structure they were
        # measured on; check the identity they do assert before restraining them.
        check_coordination_atoms(saved, pdb_file, preprocess_inputs)
        source = "preprocess.results.coordination"
    # Warned on BEFORE resolution, so the message can name the atoms. Both lists
    # are checked, because an explicitly configured pair pins a second-shell
    # contact exactly as effectively as a detected one - D130, where
    # `[B:1:ZN, A:92:OD2, 2.80]` was written by hand to correct D120 and
    # reinstated its condition. A long contact is reported, never refused: the
    # distance may be the chemistry, and only the config can say.
    warn_above = float(preprocess_inputs.get("coordination_warn_above", LIGAND_MAX))
    warn_beyond_bond_length(saved, warn_above, "detected coordination restraint")
    warn_beyond_bond_length(inputs.get("restraints"), warn_above, "configured restraint")

    rows = resolve_atoms(saved, pdb_file) or []
    # An explicit restraint on a pair wins: the user named a distance for it.
    named = {frozenset(r[:2]) for r in asked}
    detected = fill_restraints([r for r in rows if frozenset(r[:2]) not in named], pdb_file, force)
    return (asked + detected) or None, detected, source


# ASH writes these during OpenMM_MD and both can restart it. We read the state
# file rather than the checkpoint because the checkpoint is an opaque binary blob
# tied to the platform it was written on, while this one is portable XML whose
# root element carries the elapsed time - which is the number resume needs.
RESTART_STATEFILES = ("OpenMM_MD_final_state.xml", "OpenMM_MD_state.xml")

STATE_TAG_RE = re.compile(rb"<State[ \t][^>]*>")


def read_state_time(path) -> tuple:
    """Elapsed simulation time (ps) and step count from an OpenMM XML state file.

    Reads the header only. These files carry every position and velocity in the
    system, so they run to tens of megabytes and parsing one as XML to reach two
    root attributes would be wasteful. Requiring the closing `>` of the opening
    tag also means a half-written file - an over-quota write, or a job killed
    mid-save - fails here rather than yielding a plausible wrong time.
    """
    path = Path(path)
    with open(path, "rb") as handle:
        head = handle.read(4096)
    tag = STATE_TAG_RE.search(head)
    if tag is None:
        raise ValueError(
            f"{path} does not begin with a complete OpenMM <State> element. "
            "Either it is not a state file, or it was truncated while being "
            "written (check the disk quota).")
    time_attr = re.search(rb'[ \t]time="([^"]+)"', tag.group(0))
    if time_attr is None:
        raise ValueError(f"{path} has a <State> element with no time attribute, "
                         "so there is no way to tell how far the run got.")
    step_attr = re.search(rb'[ \t]stepCount="([^"]+)"', tag.group(0))
    steps = int(step_attr.group(1)) if step_attr else None
    return float(time_attr.group(1)), steps


def preserve_trajectory(trajfile: str = "QM_MM.dcd"):
    """Move an existing trajectory aside, returning the new name.

    ASH only ever constructs its DCDReporter inside `if restart is False`, with
    `append=False`, so restarting from a state file in a fresh process truncates
    the very trajectory it resumed from. Keeping the segments as
    `QM_MM_part1.dcd`, `QM_MM_part2.dcd`, ... loses nothing; they concatenate in
    that order followed by `QM_MM.dcd`.
    """
    src = Path(trajfile)
    if not src.is_file():
        return None
    index = 1
    while Path(f"{src.stem}_part{index}{src.suffix}").exists():
        index += 1
    dest = Path(f"{src.stem}_part{index}{src.suffix}")
    src.rename(dest)
    print(f"[INFO] Previous trajectory kept as {dest.name} "
          "(ASH would otherwise overwrite it on restart)")
    return dest


# The trajectories `run` writes, each paired with the PDB written beside it by
# the same writer, best stage first. Only this module knows these names, so the
# salvage below belongs here rather than in whatever stage wants the frames.
MD_TRAJECTORIES = (
    ("NVTtrajectory_imaged.dcd", "NVTtrajectory_firstframe.pdb"),
    ("NVTtrajectory.dcd", "NVTtrajectory_firstframe.pdb"),
    ("relaxbox_NPT_imaged.dcd", "relaxbox_NPT_firstframe.pdb"),
    ("relaxbox_NPT.dcd", "relaxbox_NPT_firstframe.pdb"),
)


def salvage_results(results: Optional[Dict[str, Any]] = None,
                    directory=None) -> Dict[str, Any]:
    """Trajectory and matching topology for a run that recorded neither.

    Every `result[...]` assignment in `run` happens after OpenMM returns, so a
    NaN or a walltime kill leaves a config with no `trajfile` and no
    `lastframe` while the frames up to the step it died on sit on disk, intact
    and worth analysing. Returns `{"trajfile": ..., "pdbfile": ...}` for the
    furthest stage that has both files, or `{}`.

    The topology is the trajectory's OWN first frame, not the minimised or
    equilibrated structure. They are the same system, but only the first frame
    is guaranteed to carry the atom order of the writer that wrote the
    trajectory, and a topology whose order differs reads as plausible nonsense
    rather than as an error.
    """
    if directory is None:
        for key in ("trajfile", "lastframe", "gentle", "minimized", "csv"):
            value = (results or {}).get(key)
            if value:
                directory = Path(value).parent
                break
    base = Path(directory or ".")
    for traj, topology in MD_TRAJECTORIES:
        if (base / traj).is_file() and (base / topology).is_file():
            return {"trajfile": (base / traj).resolve().as_posix(),
                    "pdbfile": (base / topology).resolve().as_posix()}
    return {}


def resolve_resume(inputs: Dict[str, Any], pdb_file: Optional[str] = None,
                   time_key: str = "time", timestep_key: str = "timestep",
                   lastframe: str = "QM_MM_lastframe.pdb"):
    """Decide where the QM/MM MD starts. Returns (statefile, time_to_run_ps).

    `time` is the *total* simulation time wanted, so resuming a 50 ps run that
    reached 21 ps runs the remaining 29 ps - which makes `resume: true` a
    one-line addition to a config that already ran, with nothing else to adjust.
    A statefile of `None` means a fresh run and `inputs["time"]` unchanged; a
    time of 0.0 means the target is already met and the caller should skip the MD.

    `resume` defaults to false, unlike the scan stage, because there skipping
    finished points cannot change a result, whereas here it decides whether a
    rerun continues a trajectory or replaces it.
    """
    requested = inputs.get(time_key)
    if not inputs.get("resume"):
        # Say so rather than silently starting over. The whole cost of the
        # missing wiring was that a walltime-limited run restarted from zero,
        # and leaving `resume` unset reproduces that by hand - so if the files
        # to continue from are sitting right here, the run says what it is
        # about to discard and how to not (D183).
        present = [Path(name) for name in RESTART_STATEFILES if Path(name).is_file()]
        if present:
            newest = max(present, key=lambda path: path.stat().st_mtime)
            try:
                elapsed, _ = read_state_time(newest)
                where = f"{elapsed:.3f} ps"
            except ValueError:
                where = "an unreadable amount"
            print(f"[WARNING] {newest.name} in {Path.cwd()} holds {where} of a "
                  f"previous run, and `resume` is not set, so this run starts "
                  f"from the beginning and overwrites it. Set `resume: true` in "
                  f"this section to continue instead ({time_key} stays the total "
                  "wanted).")
        return None, requested

    found = [Path(name) for name in RESTART_STATEFILES if Path(name).is_file()]
    if not found:
        print(f"[INFO] resume: true, but no {' or '.join(RESTART_STATEFILES)} in "
              f"{Path.cwd()} - nothing to resume from, starting a fresh run")
        return None, requested
    state = max(found, key=lambda path: path.stat().st_mtime)

    if requested is None:
        raise ValueError(
            f"resume: true found {state.name}, but `{time_key}` is not set, so "
            "there is no target to run up to. Set it (in ps) to the total "
            "simulation time wanted, not the remainder.")

    elapsed, steps = read_state_time(state)
    step_note = f", {steps} steps" if steps is not None else ""
    remaining = requested - elapsed
    # A finished run does not land on its target exactly: OpenMM accumulates the
    # timestep, so 50000 steps of 1 fs land within ~3e-11 ps of 50 either side.
    # Job 30598032 finished 2.6e-11 short, which is the direction that matters:
    # `remaining <= 0` misses, and a 24 h job gets queued to integrate 26 fs.
    # Anything shorter than one timestep cannot be run at all, so call it done.
    timestep = inputs.get(timestep_key) or 0.001
    if remaining < timestep:
        print(f"[INFO] Resume: {state.name} is already at {elapsed:.3f} ps"
              f"{step_note}, within one timestep of the {requested} ps asked "
              "for. Skipping the MD.")
        return state, 0.0

    if pdb_file and Path(lastframe).is_file() and \
            Path(pdb_file).resolve() == Path(lastframe).resolve():
        print("[WARN] The starting structure is this run's own "
              "QM_MM_lastframe.pdb, which the MD will overwrite. Coordinates come "
              "from the state file, so the run is unaffected, but the recorded "
              "pdb_file will no longer hold the coordinates it started from.")

    print(f"[INFO] Resuming from {state.name}: {elapsed:.3f} ps already run"
          f"{step_note}, running the remaining {remaining:.3f} of {requested} ps. "
          "Velocities are restored; the thermostat's random stream is not, which "
          "is immaterial for equilibration.")
    return state, remaining


def run(args) -> Dict[str, Any]:
    result: Dict[str, Any] = {}

    preprocess = load_section(args.config, "preprocess")
    section = getattr(args, "section", None) or "md"
    inputs = md_inputs(args.config, section)
    if not inputs:
        raise KeyError(f"No md.inputs section in {args.config}")
    if section != "md":
        print(f"[INFO] md.inputs overridden by {section}.inputs; results -> {section}")

    membrane = md_membrane(inputs, preprocess)
    if membrane and inputs.get("implicit"):
        raise ValueError("`membrane` and `implicit` cannot both be set in the md inputs: a bilayer "
                         "needs an explicit, periodic box.")

    # Relative to the config, not to the directory the job script runs the stage
    # in: the same `pdb_file` then means the same file for every stage.
    pdb_file = config_relative(args.config, inputs.get("pdb_file"))
    if pdb_file is None:
        pdb_file = preprocess["results"]["processed_pdb"]
    elif not Path(pdb_file).is_file():
        raise FileNotFoundError(
            f"{section}.inputs.pdb_file does not exist: {pdb_file}. Paths in "
            f"`inputs` are read against the config's directory "
            f"({Path(args.config).resolve().parent}), not the directory the "
            "stage runs in.")

    restraints, detected, coordination_source = md_restraints(inputs, preprocess, pdb_file)
    result["coordination_source"] = coordination_source
    print(f"[INFO] Coordination restraints from: {coordination_source}")
    if restraints:
        print(f"[INFO] {len(restraints)} harmonic distance restraints "
              f"({len(detected)} detected metal coordination): {restraints}")
    # Recorded, not just printed: stdout scrolls past and a .out file is not
    # where a later stage looks. D120 sat unread in one for three weeks. Named by
    # selector, because an index means nothing to whoever reads the config next.
    preprocess_inputs = preprocess.get("inputs") or {}
    too_long = beyond_bond_length(
        to_selectors(restraints, pdb_file),
        float(preprocess_inputs.get("coordination_warn_above", LIGAND_MAX)))
    if too_long:
        result["coordination_beyond_bond_length"] = [[d, r] for d, r in too_long]

    # The coordination sphere this run starts from. Reported again at the end,
    # because a contact that was not there at setup was never restrained, and a
    # non-bonded metal will happily pull one in.
    shell_before = coordination_shell(pdb_file, preprocess_inputs)
    report_coordination(shell_before, "before MD")
    result["coordination_start"] = shell_before

    mm, default_forcefields = build_md_theory(inputs, preprocess, pdb_file, restraints,
                                              config=args.config,
                                              cores=resolve_cores(inputs.get("cores")))

    # IOD by default: Amber's stock metal radii put the metal-oxygen minimum too
    # close (~1.69 A for Zn(II) against 2.0-2.1 A measured). `none` keeps whatever
    # the force field supplies. Recorded in the results, so a run says which it used.
    metal_set = inputs.get("metal_parameters", "iod")
    if metal_set and str(metal_set).lower() != "none":
        apply_metal_parameters(mm, pdb_file, preprocess_inputs.get("metals"), metal_set,
                               forcefields=default_forcefields,
                               polarizabilities=inputs.get("polarizabilities"),
                               c4_pairs=ions.c4_overrides(inputs))
        result["metal_parameters"] = str(metal_set).lower()

    fragment = Fragment(pdbfile=pdb_file)
    result["forcefields"] = default_forcefields
    # Recorded as selectors, not the indices OpenMM was given: indices only mean
    # something against the structure they were resolved on. The two lists are
    # kept apart because only a distance this run chose can turn into apparent
    # structure in a later one - a detected pair restrained at the distance it
    # already had asserts nothing new. `check_inherited_restraints` enforces it.
    chosen = [r for r in (restraints or []) if r not in detected]
    result["restraints"] = to_selectors(chosen, pdb_file)
    result["coordination_restraints"] = to_selectors(detected, pdb_file)

    # Decided before the minimisation, because a resumed run must not redo the
    # phases that precede the production MD: the state file carries positions
    # and velocities, so minimising and re-equilibrating the box would spend
    # the walltime that resuming exists to save, and would do it on
    # coordinates the MD then discards (D182).
    resume_state, nvt_time = resolve_resume(
        inputs, pdb_file, time_key="nvt_time", timestep_key="nvt_timestep",
        lastframe="NVTtrajectory_lastframe.pdb")
    if resume_state is not None:
        print(f"[INFO] Resuming production MD from {resume_state.name}: "
              "skipping minimisation and NPT")

    if resume_state is None:
        print("[STEP] Minimization...")
        OpenMM_Opt(fragment=fragment, theory=mm, maxiter=500, tolerance=1)
        # Recorded inside the branch that earns it, so the key means "this run
        # minimised" rather than "frag-minimized.pdb is the conventional name".
        # It was set unconditionally until 2026-12-15, which made it useless as
        # evidence twice over: a resumed run pointed at a file an earlier run
        # wrote (the stale-pointer hazard this project keeps meeting), and
        # `confirm_produced` could not accept it as a product without also
        # passing a stage that did nothing at all.
        result["minimized"] = Path("frag-minimized.pdb").resolve().as_posix()
    save_result(result, filename=args.config, section=section)

    if inputs.get("gentle"):
        Gentle_warm_up_MD(theory=mm, fragment=fragment, time_steps=[0.0005,0.001,0.004],
                    steps=[10,50,10000], temperatures=[1,10,300])
        result["gentle"] = Path("warmup_MD_cycle2_lastframe.pdb").resolve().as_posix()
        fragment = Fragment(pdbfile=result["gentle"])
        save_result(result, filename=args.config, section=section)

    if inputs.get("implicit") and not inputs.get("skip_npt") and resume_state is None:
        print("[INFO] Implicit solvent has no periodic box: skipping NPT equilibration")

    if membrane and not inputs.get("skip_npt") and resume_state is None:
        print("[STEP] NPT Equilibration (membrane barostat)...")
        # Not OpenMM_box_equilibration: it always asks ASH for a MonteCarloBarostat, which
        # is isotropic, and ASH's "already present" check looks for that exact class name,
        # so it would not see the MonteCarloMembraneBarostat and the system would end up
        # with two barostats. OpenMM_MD without `barostat=` leaves the membrane barostat
        # that is already in the serialised system as the only one; ASH's own removal pass
        # in that case drops only MonteCarloBarostat/AndersenThermostat, not the membrane
        # barostat. Checked either side of the run.
        membrane_mod.check_single_barostat(mm.system)
        OpenMM_MD(
            fragment=fragment,
            theory=mm,
            timestep=inputs.get("npt_timestep"),
            simulation_time=inputs.get("npt_time", 1000),
            traj_frequency=inputs.get("traj_frequency", 1000),
            temperature=inputs.get("temp"),
            integrator='LangevinMiddleIntegrator',
            coupling_frequency=1,
            trajfilename='relaxbox_NPT',
            trajectory_file_option='DCD',
            datafilename="nptsim.csv",
        )
        membrane_mod.check_single_barostat(mm.system)
        result["npt_csv"] = Path("nptsim.csv").resolve().as_posix()
        # Box size and area per lipid over the run. Diagnostic only, so a failure here
        # must not throw away an equilibrated box.
        try:
            result["membrane"] = membrane_mod.membrane_report(
                Path("relaxbox_NPT_lastframe.pdb").resolve().as_posix(), "relaxbox_NPT.dcd")
        except Exception as exc:
            print(f"[WARNING] Could not report the membrane box size: {exc}")
        save_result(result, filename=args.config, section=section)

    if not inputs.get("skip_npt") and not inputs.get("implicit") and not membrane \
            and resume_state is None:
        print("[STEP] NPT Equilibration...")
        OpenMM_box_equilibration(
            fragment=fragment,
            theory=mm,
            datafilename="nptsim.csv",
            numsteps_per_NPT=10000,
            volume_threshold=1.0,
            density_threshold=0.001,
            temperature=inputs.get("temp"),
            timestep=inputs.get("npt_timestep"),
            traj_frequency=100,
            trajfilename='relaxbox_NPT',
            trajectory_file_option='DCD',
            coupling_frequency=1,
        )
    
    if not inputs.get("skip_nvt") and resume_state is not None and nvt_time == 0.0:
        print("[STEP] Production MD already at the requested time; not rerunning")
    elif not inputs.get("skip_nvt"):
        if resume_state is not None:
            preserve_trajectory("NVTtrajectory.dcd")
            preserve_trajectory("NVTtrajectory_imaged.dcd")
        print("[STEP] Production MD...")
        if membrane:
            # The membrane barostat stays in the system, so production runs at constant
            # pressure and zero surface tension rather than at constant volume. That is
            # the right ensemble for a bilayer: it keeps the area per lipid free.
            print("[INFO] Membrane system: production MD keeps the membrane barostat (NPT, "
                  "tensionless), so the box area and thickness stay free")
            membrane_mod.check_single_barostat(mm.system)
        OpenMM_MD(
            fragment=fragment,
            theory=mm,
            timestep=inputs.get("nvt_timestep"),
            simulation_time=nvt_time,
            traj_frequency=inputs.get("traj_frequency", 1000),
            temperature=inputs.get("temp"),
            integrator='LangevinMiddleIntegrator',
            coupling_frequency=1,
            trajfilename='NVTtrajectory',
            trajectory_file_option='DCD',
            datafilename="nvtsim.csv",
            statefile=str(resume_state) if resume_state is not None else None,
        )
    
        result["csv"] = Path("nvtsim.csv").resolve().as_posix()
        # Each resume starts a new DCD, so record the earlier segments too:
        # together with trajfile they are the whole trajectory, in this order.
        parts = sorted(Path(".").glob("NVTtrajectory_part*.dcd"),
                       key=lambda path: int(path.stem.split("_part")[-1]))
        if parts:
            result["trajfile_parts"] = [path.resolve().as_posix() for path in parts]

        if inputs.get("implicit"):
            # No unit cell to reimage into
            result["trajfile"] = Path("NVTtrajectory.dcd").resolve().as_posix()
            result["lastframe"] = Path("NVTtrajectory_lastframe.pdb").resolve().as_posix()
        else:
            print("[STEP] Reimaging trajectory...")
            MDtraj_imagetraj(
                "NVTtrajectory.dcd",
                "NVTtrajectory_lastframe.pdb",
                format='DCD',
            )
            result["trajfile"] = Path("NVTtrajectory_imaged.dcd").resolve().as_posix()
            result["lastframe"] = Path("NVTtrajectory_lastframe_imaged.pdb").resolve().as_posix()

        if membrane:
            membrane_mod.check_single_barostat(mm.system)
            try:
                result["membrane_production"] = membrane_mod.membrane_report(
                    Path("NVTtrajectory_lastframe.pdb").resolve().as_posix(), "NVTtrajectory.dcd",
                    csvfile="membrane_box_production.csv")
            except Exception as exc:
                print(f"[WARNING] Could not report the membrane box size: {exc}")

    final = result.get("lastframe") or result.get("gentle") or result.get("minimized")
    if final and Path(final).exists():
        shell_after = coordination_shell(final, preprocess_inputs)
        report_coordination(shell_after, "after MD")
        result["coordination_end"] = shell_after
        # The restraint list, in selector form, so each changed pair can say
        # whether anything was holding it. Without this the advice below was
        # wrong about most of what it printed: under the standing rule that
        # everything inside the coordination radius is restrained at its
        # crystal distance, a pair that MOVED was usually moved BY a restraint,
        # not by an unopposed point charge, and the two have opposite fixes.
        held = to_selectors(restraints, pdb_file)
        # Measured pair by pair, so a restrained contact always reports what it
        # did even when the per-residue census above has hidden it.
        pair_rows = restrained_pair_report(held, pdb_file, final)
        report_restrained_pairs(pair_rows)
        if pair_rows:
            result["restrained_pairs"] = pair_rows
        changes = compare_coordination(shell_before, shell_after, held)
        if changes:
            free = [l for l in changes if "[restrained]" not in l]
            print()
            print("The coordination sphere changed during MD:")
            for line in changes:
                print(line)
            print("Check these are physical before building on this structure.")
            if free:
                print("%d of them are on pairs NOTHING held: a non-bonded metal "
                      "has no Pauli repulsion to stop a donor collapsing onto "
                      "it, and a contact that appeared was not there to be "
                      "restrained at setup." % len(free))
            if len(free) < len(changes):
                print("The pairs marked [restrained] were held at a target "
                      "distance, so a change there is the restraint's doing or "
                      "the force field fighting it - read it as a restraint to "
                      "revisit, not as the metal pulling a donor in.")
        else:
            print()
            print("The coordination sphere is unchanged.")

        # Recorded, not just printable: `mcube convergence` has always been able
        # to say whether a run settled, but only if someone ran it by hand before
        # building on the frame. With the numbers in the results a later section
        # can `require` them (see `sections.py`, `require.producer`), so a frame
        # that was still drifting stops the chain instead of being discovered
        # three stages on. Never fatal: a run that produced a good structure is
        # not failed because the summary could not be taken.
        try:
            from .convergence import decile_summary
            summary = decile_summary(Path(final).resolve().parent)
            if summary:
                result["rmsd_deciles"] = summary["deciles"]
                result["rmsd_spread_last4"] = summary["spread_last4"]
                print("\nCA RMSD by decile: %s"
                      % "  ".join("%.2f" % b for b in summary["deciles"]))
                print("  spread over the last four: %.2f A   (0.03 is settled "
                      "here; 0.20 was a run still climbing)"
                      % summary["spread_last4"])
        except Exception as exc:
            print("[WARNING] could not summarise RMSD convergence: %s" % exc)

    print("[DONE] Workflow complete")
    save_result(result,  filename=args.config, section=section)
    return result
