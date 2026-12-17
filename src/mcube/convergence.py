#!/usr/bin/env python
"""Has an md run converged? Answer it from the trajectory already on disk.

Before spending a fresh production run, check whether the structure is still
changing: if an early window already gives the same RMSF profile and the same
thermodynamic state as the whole trajectory, the equilibration in hand is enough
and the longer run buys nothing. Windows are frame FRACTIONS of the trajectory
given, so this does not need to know how long it is.

What it measures, per run:

  RMSD(t)        protein CA, superposed on frame 0. Reported as block means, so
                 a plateau is visible rather than inferred from a single number.
  RMSF           per-residue fluctuation about the window mean, computed on
                 several windows of the SAME trajectory: the first 10%, the
                 first and last halves, and the last 90%. Two numbers decide
                 convergence - the Pearson r between a window's profile and the
                 full one (does the short window rank the mobile residues the
                 same way?) and the ratio of their mean RMSF (does it
                 UNDERSTATE the motion, which is the usual failure?).
  site RMSF      the same, restricted to the residues named by
                 `--site-residues`, because a global profile can converge while
                 the site of interest has not. Omit it and the section is
                 skipped: no residue is special to this tool.
  T, P, E        from `nvtsim.csv` / `nptsim.csv`: mean, SD and drift (last
                 decile minus first decile) over the same windows. An NVT run
                 has no meaningful pressure; it is read from the NPT phase.

Usage:  mcube convergence RUN_DIR [RUN_DIR ...] [--site-residues 42,57,61]

Each RUN_DIR is an `md_*_results` directory. Everything is printed; nothing is
written, so this cannot damage a result or consume quota.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

# The md stage writes its topology as .cif for some runs and .pdb for others,
# and mcube's own MD_TRAJECTORIES constant lists only the .pdb spellings - which
# is why `salvage_results` cannot find a trajectory pair for some runs at all.
# Try every combination rather than assume one.
TRAJ_PAIRS = tuple(
    (traj, top)
    for traj in ("NVTtrajectory_imaged.dcd", "NVTtrajectory.dcd")
    for top in ("NVTtrajectory_firstframe.pdb", "NVTtrajectory_firstframe.cif",
                "NVTtrajectory_lastframe.pdb", "NVTtrajectory_lastframe.cif")
)

# No residue is special to this tool: the site residues come from
# `--site-residues`, in the numbering of the structure given, and the site
# section is skipped when none are named. A project that always wants the same
# ones pins them in its own wrapper (see `docs/csr/convergence.py`).


def find_traj(d: Path):
    for traj, top in TRAJ_PAIRS:
        if (d / traj).is_file() and (d / top).is_file():
            return d / traj, d / top
    return None, None


def pearson(a, b):
    n = len(a)
    if n < 2:
        return float("nan")
    ma, mb = sum(a) / n, sum(b) / n
    va = sum((x - ma) ** 2 for x in a)
    vb = sum((x - mb) ** 2 for x in b)
    if va <= 0 or vb <= 0:
        return float("nan")
    cov = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    return cov / math.sqrt(va * vb)


def rmsf(traj, atom_idx):
    """Per-atom RMSF about the mean structure of the frames given, in A."""
    import numpy as np
    xyz = traj.xyz[:, atom_idx, :]              # nm
    mean = xyz.mean(axis=0)
    dev = ((xyz - mean) ** 2).sum(axis=2)       # nm^2 per frame per atom
    return np.sqrt(dev.mean(axis=0)) * 10.0     # A


def csv_stats(path: Path, keys=("Temperature (K)", "Box Volume (nm^3)",
                                "Total Energy (kJ/mole)", "Density (g/mL)")):
    if not path.is_file():
        return None
    rows = list(csv.DictReader(open(path)))
    if not rows:
        return None
    out = {"n": len(rows)}
    header = rows[0].keys()
    for want in keys:
        col = next((h for h in header if h and want.lower() in h.lower()), None)
        if not col:
            continue
        vals = []
        for r in rows:
            try:
                vals.append(float(r[col]))
            except (TypeError, ValueError):
                pass
        if len(vals) < 10:
            continue
        n = len(vals)
        mean = sum(vals) / n
        sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / n)
        dec = max(1, n // 10)
        drift = (sum(vals[-dec:]) / dec) - (sum(vals[:dec]) / dec)
        out[want] = (mean, sd, drift)
    return out


def parse_residues(text):
    """`--site-residues` as a tuple of ints, or () when nothing was named."""
    if not text:
        return ()
    return tuple(int(tok) for tok in str(text).replace(",", " ").split())


def rmsd_blocks(rms, n_frames: int, nb: int = 10) -> list:
    """`rms` averaged over `nb` equal blocks, so a plateau shows as a plateau.

    Pulled out of `report` so the numbers have exactly one definition: `md`
    records them and `report` prints them, and a gate that reads the recorded
    value is then reading what the printed table said.
    """
    size = max(1, n_frames // min(nb, max(n_frames, 1)))
    blocks = []
    for i in range(0, n_frames - size + 1, size):
        seg = rms[i:i + size]
        blocks.append(float(sum(seg)) / len(seg))
    return blocks


def spread_last(blocks, n: int = 4):
    """max - min over the last `n` blocks: how settled the end of a run is.

    This is the figure the equilibration gate reads. For scale, a run this
    project calls converged settled to **0.03 A** across its last four deciles,
    and one that was still climbing gave 0.20 - a multiple, not a margin.
    """
    tail = list(blocks)[-n:]
    return (max(tail) - min(tail)) if tail else None


def decile_summary(d, nb: int = 10) -> dict:
    """`{deciles, first, last, change, spread_last4}` for a results directory.

    `{}` when there is no NVT trajectory to measure - a minimisation-only run
    has none, and that is not a failure.
    """
    import mdtraj as mdt

    d = Path(d)
    traj_f, top_f = find_traj(d)
    if not traj_f:
        return {}
    t = mdt.load(traj_f.as_posix(), top=top_f.as_posix())
    ca = t.topology.select("name CA and protein")
    if len(ca) == 0:
        return {}
    t.superpose(t, frame=0, atom_indices=ca)
    rms = mdt.rmsd(t, t, frame=0, atom_indices=ca) * 10.0
    blocks = rmsd_blocks(rms, t.n_frames, nb)
    if not blocks:
        return {}
    return {"deciles": [round(b, 3) for b in blocks],
            "first": round(blocks[0], 3),
            "last": round(blocks[-1], 3),
            "change": round(blocks[-1] - blocks[0], 3),
            "spread_last4": round(spread_last(blocks) or 0.0, 3)}


def report(d: Path, site_residues=()):
    import mdtraj as mdt

    print("=" * 78)
    print(d.as_posix())
    traj_f, top_f = find_traj(d)
    if not traj_f:
        print("  no NVT trajectory/topology pair here")
        return

    t = mdt.load(traj_f.as_posix(), top=top_f.as_posix())
    ca = t.topology.select("name CA and protein")
    if len(ca) == 0:
        print("  no protein CA atoms")
        return
    print(f"  {t.n_frames} frames, {t.n_atoms} atoms, {len(ca)} CA")

    # --- RMSD vs frame 0, as block means so a plateau shows -----------------
    t.superpose(t, frame=0, atom_indices=ca)
    rms = mdt.rmsd(t, t, frame=0, atom_indices=ca) * 10.0
    print("  CA RMSD vs frame 0, by decile of the run (A):")
    blocks = rmsd_blocks(rms, t.n_frames)
    print("    " + "  ".join(f"{b:5.2f}" for b in blocks))
    print(f"    first {blocks[0]:.2f} -> last {blocks[-1]:.2f}"
          f"   (change {blocks[-1] - blocks[0]:+.2f})")
    tail = spread_last(blocks)
    if tail is not None:
        print(f"    spread over the last four blocks: {tail:.2f} A"
              f"   (this project calls 0.03 settled)")

    # --- RMSF over windows of the same trajectory ---------------------------
    # Windows are expressed as frame fractions so this works whatever the
    # trajectory length or sampling interval is.
    full = rmsf(t, ca)
    site_sel = (t.topology.select(
        "name CA and resid " + " ".join(str(r - 1) for r in site_residues))
        if site_residues else [])
    windows = {
        "first 10%": (0.0, 0.10),
        "first 50%": (0.0, 0.50),
        "last  50%": (0.50, 1.0),
        "last  90%": (0.10, 1.0),
    }
    print("  RMSF convergence (CA, A):   mean   vs-full r   mean ratio")
    mean_full = sum(full) / len(full)
    print(f"    full trajectory          {mean_full:6.2f}      -           -")
    for label, (lo, hi) in windows.items():
        i0, i1 = int(lo * t.n_frames), max(int(hi * t.n_frames), 2)
        if i1 - i0 < 2:
            continue
        sub = t[i0:i1]
        w = rmsf(sub, ca)
        mw = sum(w) / len(w)
        print(f"    {label}                {mw:6.2f}   {pearson(list(w), list(full)):8.3f}"
              f"    {mw / mean_full:8.3f}")
    if len(site_sel):
        fs = rmsf(t, site_sel)
        i1 = max(int(0.10 * t.n_frames), 2)
        ws = rmsf(t[0:i1], site_sel)
        # Labelled with the residue NAME the topology actually holds, not with
        # the number that was asked for. A residue list is written in one
        # numbering and a structure may be in another - this project has an arm
        # whose files run 15 lower than its own numbering - and a table of bare
        # numbers looks equally plausible either way. `HIS73` against `TRP88`
        # does not. Taken from the selection itself, so the label and the value
        # cannot fall out of step.
        labels = ["%s%d" % (t.topology.atom(int(i)).residue.name,
                            t.topology.atom(int(i)).residue.resSeq)
                  for i in site_sel]
        print("  site residues (CA RMSF, A): " +
              "  ".join(f"{lab}:{v:.2f}" for lab, v in zip(labels, fs)))
        print("    same, first 10% only:     " +
              "  ".join(f"{lab}:{v:.2f}" for lab, v in zip(labels, ws)))
    elif site_residues:
        print(f"  site residues {site_residues}: no CA matched them in this "
              f"topology, so the site section is empty")

    # --- thermodynamic state ------------------------------------------------
    for name in ("nvtsim.csv", "nptsim.csv"):
        st = csv_stats(d / name)
        if not st:
            continue
        print(f"  {name}: {st['n']} rows")
        for k, v in st.items():
            if k == "n":
                continue
            mean, sd, drift = v
            print(f"    {k:28s} mean {mean:12.3f}  sd {sd:9.3f}  drift {drift:+.3f}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("run_dirs", nargs="*", help="`md_*_results` directories")
    parser.add_argument("--site-residues", default=None,
                        help="residue numbers whose CA RMSF to report separately, "
                             "in the numbering of the structure (comma- or "
                             "space-separated). Omitted: no site section")
    args = parser.parse_args(argv)
    if not args.run_dirs:
        print(__doc__)
        return 2

    site = parse_residues(args.site_residues)
    print("[INFO] site residues: %s (%s)"
          % (", ".join(str(r) for r in site) or "none",
             "--site-residues" if args.site_residues else
             "not given, so the site section is skipped"))

    for a in args.run_dirs:
        d = Path(a)
        if not d.is_dir():
            print(f"{a}: not a directory")
            continue
        try:
            report(d, site)
        except Exception as exc:                     # keep going across runs
            print(f"  FAILED: {type(exc).__name__}: {exc}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
