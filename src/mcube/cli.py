#!/usr/bin/env python3
"""
Unified pipeline for protein/ligand preprocessing, MD, and QM/MM.
"""

from __future__ import annotations
import argparse
import importlib
import os
import sys


# Thread placement has to be in the environment before ASH, OpenMM or xTB start,
# so a job script must set it. But which policy is right depends on the stage and
# on the config, which the job script would have to parse. `mcube env` works it
# out and prints the exports for the job script to apply, so nobody has to
# remember the rule and no stage can be launched under the wrong one.
#
# Two things decide it. xTB is a separate process, so binding its threads one per
# physical core is safe and was worth 2-9x on SMT nodes. PySCF and OpenMM run
# in-process, and binding there pins the main thread so later BLAS pools inherit
# a single-core mask (measured: ~18% CPU per thread). Stages that run several xTB
# processes at once must not bind either, or every worker lands on the same cores.
def thread_policy(stage: str, inputs: dict, cpus: int) -> dict:
    """{"OMP_NUM_THREADS": n, "bind": bool, "why": str} for a stage."""
    dft_engine = str(inputs.get("qm_engine", "xtb")).lower() == "dft"
    half = max(1, cpus // 2)

    if stage == "preprocess":
        return {"OMP_NUM_THREADS": 1, "bind": False,
                "why": "file handling; nothing to parallelise"}
    if stage == "sp" or dft_engine:
        return {"OMP_NUM_THREADS": 1, "bind": False,
                "why": "PySCF runs in-process and sets its own thread count from "
                       "sp_cores/dft_cores; binding would pin its BLAS threads"}
    if stage in ("md", "metadynamics") or (stage == "umbrella"
                                           and str(inputs.get("engine", "mm")).lower() != "qmmm"):
        return {"OMP_NUM_THREADS": half, "bind": False,
                "why": "OpenMM runs in-process; binding would pin it"}
    if stage == "neb":
        return {"OMP_NUM_THREADS": half, "bind": False,
                "why": "NEB images run as parallel xTB processes; binding would "
                       "put every image on the same cores"}
    if stage == "ts" and int(inputs.get("freq_workers", 1) or 1) > 1:
        return {"OMP_NUM_THREADS": half, "bind": False,
                "why": f"freq_workers={inputs.get('freq_workers')} runs parallel xTB "
                       "processes; binding would put every worker on the same cores"}
    return {"OMP_NUM_THREADS": half, "bind": True,
            "why": "one xTB process at a time, so bind one thread per physical core"}


# What each stage can actually use, from seff on real jobs (docs/running-on-bunya.md).
# Asking for more is silently wasted, so `mcube env` says so at submit time.
USEFUL_CPUS = {"preprocess": 2, "md": 16, "qmmm": 8, "scan": 8, "ts": 8, "sp": 32, "umbrella": 8,
               "metadynamics": 8}


def env_exports(config: str, stage: str, section: str | None = None) -> str:
    import yaml

    with open(config) as fh:
        data = yaml.safe_load(fh) or {}
    base = stage if stage not in ("sp",) else "qmmm"
    inputs = dict((data.get(base) or {}).get("inputs") or {})
    for name in (stage, section):
        if name and name != base:
            inputs.update((data.get(name) or {}).get("inputs") or {})

    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK") or os.cpu_count() or 1)
    policy = thread_policy(stage, inputs, cpus)

    lines = [f"export OMP_NUM_THREADS={policy['OMP_NUM_THREADS']}"]
    if policy["bind"]:
        lines += ["export OMP_PROC_BIND=close", "export OMP_PLACES=cores"]
    else:
        lines.append("unset OMP_PROC_BIND OMP_PLACES")

    useful = USEFUL_CPUS.get(stage)
    notes = [f"[INFO] {stage}: OMP_NUM_THREADS={policy['OMP_NUM_THREADS']}, "
             f"binding {'on' if policy['bind'] else 'off'} - {policy['why']}"]
    if useful and cpus > useful * 1.5:
        notes.append(f"[WARNING] {cpus} CPUs allocated but {stage} uses about "
                     f"{useful}; the rest is wasted. See the resources table in "
                     "docs/running-on-bunya.md.")
    lines += [f"echo {note!r} >&2" for note in notes]
    return "\n".join(lines) + "\n"


# Nothing that changes a result is an option here: the structures, the active
# region and every other input live in the named config section, so `config.yaml`
# alone says what was computed and a rerun of the same command reproduces it.
# Options only address the config (`--section`, `--qm-section`, `--window`) or
# name a resource (`--cores`). The one that bit us: `md` had always read its
# structure from `md.inputs.pdb_file` and silently ignored `--pdb`, so a
# structure passed on the command line equilibrated the wrong file and the
# result looked entirely normal.
#
# Still outstanding, for the same reason: umbrella's `--level`, `--stride`,
# `--reweight` and `--bootstrap`, and postprocess's `--cutoff`, `--metals`,
# `--spring_constant`, `--iterations` and `--occupancy`. Each of those changes
# the number that comes out, so each belongs in the stage's own inputs too.
def build_parser():
    parser = argparse.ArgumentParser(prog="mcube")

    subparsers = parser.add_subparsers(dest="command", required=True)

    p1 = subparsers.add_parser("preprocess", help="Prepare system")
    p1.add_argument("config", help="Input yaml file")

    p2 = subparsers.add_parser("md", help="Run molecular dynamics")
    p2.add_argument("config", help="Input yaml file")
    p2.add_argument("--section", help="Config section for results; its inputs override md.inputs")

    p3 = subparsers.add_parser("qmmm", help="Run QM/MM")
    p3.add_argument("config", help="Input yaml file")
    p3.add_argument("--section", default="qmmm", help="Config section to write results to")

    # The single point is a separate stage from qmmm because a DFT SCF scales
    # across cores while the xTB MD in front of it does not: see sp.py.
    p9 = subparsers.add_parser("sp", help="QM/MM single point (PySCF) on a finished geometry")
    p9.add_argument("config", help="Input yaml file")
    p9.add_argument("--section", default="sp", help="Config section to write results to")

    # Not a stage: prints the thread settings a job script should apply for a
    # stage, so the job script does not have to know the rule. See thread_policy.
    p10 = subparsers.add_parser("env", help="Shell exports for a stage's thread placement")
    p10.add_argument("config", help="Input yaml file")
    p10.add_argument("stage", help="Stage the job is about to run")
    p10.add_argument("--section", help="Config section, if the stage takes one")

    # =========================================================
    # NEB
    # =========================================================
    p4 = subparsers.add_parser("neb", help="Nudged elastic band simulation")

    p4.add_argument("config", help="Input yaml file")
    p4.add_argument("--section", default="neb",
                    help="Config section for results; its inputs override neb.inputs")
    p4.add_argument("--cores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 1)))

    # =========================================================
    # RELAXED SCAN / TS REFINEMENT + IRC
    # =========================================================
    p6 = subparsers.add_parser("scan", help="Relaxed QM/MM distance scan")
    p6.add_argument("config", help="Input yaml file")
    p6.add_argument("--section", default="scan",
                    help="Config section defining the scan (its inputs override scan.inputs) and receiving results")

    p7 = subparsers.add_parser("ts", help="TS optimisation, frequency check and IRC")
    p7.add_argument("config", help="Input yaml file")
    p7.add_argument("--section", default="ts",
                    help="Config section for results; its inputs override ts.inputs")

    # =========================================================
    # UMBRELLA SAMPLING
    # =========================================================
    p8 = subparsers.add_parser("umbrella", help="Umbrella sampling of an ion along z, and its PMF")
    p8.add_argument("config", help="Input yaml file")
    p8.add_argument("action", choices=["pull", "window", "energies", "wham", "stitch"])
    p8.add_argument("--window", type=int, help="Window index (window, energies)")
    p8.add_argument("--section", default="umbrella",
                    help="Config section; its inputs override umbrella.inputs (e.g. umbrella_qmmm)")
    p8.add_argument("--level", default="mm", choices=["mm", "xtb", "dft"],
                    help="energies: the model to score saved frames with")
    p8.add_argument("--stride", type=int, default=1, help="energies: every Nth saved frame")
    p8.add_argument("--qm-section", default="umbrella_qmmm",
                    help="Section whose QM-region rule energies (xtb/dft) and stitch use")
    p8.add_argument("--reweight", choices=["dft"],
                    help="wham: reweight each frame from xTB/MM to this level")
    p8.add_argument("--bootstrap", type=int, default=50, help="wham: block-bootstrap resamples")

    # =========================================================
    # METADYNAMICS
    # =========================================================
    p11 = subparsers.add_parser("metadynamics",
                                help="Well-tempered metadynamics of an ion on n_COO (and z), and its FES")
    p11.add_argument("config", help="Input yaml file")
    p11.add_argument("action", choices=["run", "fes"])
    p11.add_argument("--section", default="metadynamics",
                     help="Config section; its inputs override metadynamics.inputs")

    # =========================================================
    # ION EXCHANGE (QM/MM vertical swaps), analysis side
    # =========================================================
    p12 = subparsers.add_parser("exchange",
                                help="Ion-exchange energies from QM/MM vertical swaps, from exchange.inputs")
    p12.add_argument("config", help="Input yaml file")
    p12.add_argument("action", choices=["analyse", "potential", "structure"])
    p12.add_argument("--section", default="exchange",
                     help="Config section; its inputs override exchange.inputs")

    # =========================================================
    # POSTPROCESS
    # =========================================================
    p5 = subparsers.add_parser("postprocess", help="Analyse trajectory")

    p5.add_argument("config", help="Input yaml file")
    # Named like every other stage, so one config can hold an analysis per
    # trajectory and `sections.py` can write it. Without this the stage could
    # only read a section literally called `postprocess`, which is why the
    # analysis of a named md run had to be driven from the command line.
    p5.add_argument("--section", default="postprocess",
                    help="Config section to read inputs from and write results to")
    p5.add_argument("--cutoff", type=float, default=2.6)
    p5.add_argument("--cores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 1)))
    p5.add_argument("--metals", nargs="+", default=["ZN"])
    p5.add_argument("--spring_constant", type=int, default=5)
    p5.add_argument("--iterations", type=int, default=200)
    p5.add_argument("--occupancy", type=float, default=0.1)
    p5.add_argument("--redraw", action="store_true")
    p5.add_argument("--qmmm", action="store_true")

    # =========================================================
    # GATES
    # =========================================================
    # Not stages: they compute nothing and write nothing to a results record.
    # Each one checks a condition that has no symptom in a stage's output - a
    # selector that does not resolve, a region that changed between the run that
    # produced a structure and the run that consumes it, a NEB endpoint pair
    # that differs outside the active region, a trajectory that has not settled.
    #
    # They take their own options rather than mcube's, because each is also run
    # by hand with a long tail of flags and splitting that parsing in two is how
    # two parsers come to disagree. So `main` hands everything after the gate's
    # name to the gate's own parser WITHOUT parsing it here, and
    # `mcube <gate> --help` is the gate's own help. They are registered here
    # anyway so that `mcube --help` lists them and an unknown subcommand is
    # still an error; GATES maps the name to the module and entry point.
    for name, helptext in (
            ("sections",
             "Add calculations from a site file to config.yaml, checking every "
             "selector first"),
            ("region-check",
             "Does each section run the QM/active region of the section that "
             "produced its structure?"),
            ("frozen-check",
             "Do two NEB endpoints differ ONLY inside the active region?"),
            ("convergence",
             "Has an md run settled? RMSD/RMSF windows and thermodynamic drift"),
    ):
        gate = subparsers.add_parser(name, help=helptext, add_help=False)
        gate.add_argument("args", nargs="*",
                          help="passed to the gate's own parser; "
                               "`mcube %s --help` prints it" % name)

    return parser


# subcommand -> (module in this package, entry point taking an argv list and
# returning an exit code). Hyphenated names cannot be module names, which is the
# other reason these are not dispatched by `import_module(args.command)`.
GATES = {
    "sections": ("sections", "cli"),
    "region-check": ("region_check", "main"),
    "frozen-check": ("frozen_check", "main"),
    "convergence": ("convergence", "main"),
}



# Each stage's result keys that mean it actually computed something, as opposed
# to having built a system and stopped. A stage that finishes without one of
# these has not done its job, and `confirm_produced` turns that into a non-zero
# exit so Slurm records FAILED - because the alternative is what job 31186038
# did: build the system, print [DONE] in 14 s, write a results record with no
# energy, no trajectory and no structure, and be recorded COMPLETED (D153).
#
# `umbrella` is deliberately absent. Its three entry points return three
# different shapes (window setup, WHAM, MM->QM stitching) with no key in common,
# so a single list would either miss a real failure or refuse a good run. An
# unlisted stage is not checked, which is the safe direction for this guard.
#
# `md` carries `minimized` and `gentle` as well as the production outputs, since
# 2026-12-15. A section with `skip_npt` and `skip_nvt` both true is a legitimate
# configuration - it is how a clash is relaxed before anything is equilibrated,
# and the mutant arm's `dmmin` is one - and it can produce neither `lastframe`
# nor `trajfile`, so job 34722111 did its whole job in 10.9 minutes and was
# recorded FAILED (D411). A guard that refuses a good run is how a guard gets
# deleted, which is the same damage as one that passes a bad run.
#
# Both keys are only set when the work behind them ran: `md.py` records
# `minimized` inside the `resume_state is None` branch and `gentle` inside the
# `inputs.get("gentle")` branch. That is what makes them admissible here. Listing
# `minimized` while it was set unconditionally would have passed the D153 case
# below, which is why that placement was fixed in the same change rather than
# this list being widened on its own.
STAGE_PRODUCTS = {
    "preprocess": ("processed_pdb",),
    "md": ("lastframe", "trajfile", "gentle", "minimized"),
    "qmmm": ("optimized_pdb", "lastframe", "trajfile", "opt_energy"),
    "scan": ("surface_results", "energies_csv"),
    "neb": ("saddlepoint_pdb", "images", "mep_energies"),
    "ts": ("ts_pdb", "ts_energy"),
    "sp": ("sp_energy",),
    "metadynamics": ("fes_2d", "convergence"),
}


def confirm_produced(stage: str, result) -> None:
    """Raise unless `result` carries something the stage computed.

    The point is the exit code, not the message: a job that computed nothing
    must not be recorded as COMPLETED, because every later reader - this log, a
    results table, the next stage reaching for `lastframe` - treats a completed
    job as a result. Listing a stage here is a promise that its run always
    produces one of these keys on success; see STAGE_PRODUCTS for why
    `umbrella` is not listed.
    """
    wanted = STAGE_PRODUCTS.get(stage)
    if not wanted or not isinstance(result, dict):
        return
    if any(result.get(key) is not None for key in wanted):
        return
    raise SystemExit(
        f"[ERROR] {stage} finished without producing any of "
        f"{', '.join(wanted)}, so it computed nothing. What it did write: "
        f"{', '.join(sorted(result)) or '(an empty record)'}. This is a "
        "configuration that gave the stage nothing to do, not a result - "
        "exiting non-zero so the job is not recorded as a success.")


def run_gate(name: str, argv) -> int:
    """Run a gate with its own parser. Its exit code IS its answer."""
    module_name, entry = GATES[name]
    gate = importlib.import_module("." + module_name, package=__package__)
    return getattr(gate, entry)(list(argv)) or 0


def main():
    # A gate is dispatched before argparse touches the command line, because
    # argparse would eat `--help` and any flag it happens to share a name with
    # before the gate's own parser ever saw it. The gate is still in the
    # subparser table, so `mcube --help` lists it.
    argv = sys.argv[1:]
    if argv and argv[0] in GATES:
        # Not a stage: no results record, so `confirm_produced` does not apply.
        # Exiting with the gate's code is the whole point - a gate whose failure
        # does not fail the job is not a gate.
        raise SystemExit(run_gate(argv[0], argv[1:]))

    parser = build_parser()
    args = parser.parse_args()

    # =========================================================
    # DISPATCH
    # =========================================================
    # `env` only reads the config: it must not import a stage, because the job
    # script calls it before deciding how to run one.
    if args.command == "env":
        print(env_exports(args.config, args.stage, getattr(args, "section", None)))
        return

    # Stage modules are imported lazily so that e.g. `preprocess` does not
    # require pyscf or MDAnalysis to be importable.
    stage = importlib.import_module(f".{args.command}", package=__package__)
    result = stage.run(args)
    confirm_produced(args.command, result)

    # =========================================================
    # OUTPUT
    # =========================================================
    if isinstance(result, dict):
        print("\n[RESULT]")
        for k, v in result.items():
            print(f"{k}: {v}")


if __name__ == "__main__":
    main()