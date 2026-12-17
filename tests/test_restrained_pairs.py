"""A restrained pair always reports what it did:
pytest tests/test_restrained_pairs.py

`coordination_shell` keeps the NEAREST DONOR PER RESIDUE, and
`compare_coordination` reads that census, so a pair that did not move leaves the
report the moment another atom of the same residue arrives nearer. That is not a
hypothetical: a zinc-carbonyl contact that held to 0.008 A over 10 ns was
reported as `LEFT` because the other end of the same ligand came in 0.7 A closer,
and an entry in the project log was written on that reading before anyone
measured the pair itself (D418, retracted).

`restrained_pair_report` measures the named pairs directly in both structures, so
the census and the pairs can disagree and the pairs win. These tests pin that
disagreement: the same two frames must produce a misleading `LEFT` line from the
census AND a correct "held" row from the pair report.
"""

import importlib
import sys
import types

import pytest

pytest.importorskip("openmm", reason="preprocess imports OpenMM at module scope")

from tests.test_qmmm_structure import ASH_NAMES


@pytest.fixture
def preprocess(monkeypatch):
    stub = types.ModuleType("ash")
    for name in ASH_NAMES:
        setattr(stub, name, lambda *a, **k: None)
    monkeypatch.setitem(sys.modules, "ash", stub)
    for name in [m for m in sys.modules if m == "mcube" or m.startswith("mcube.")]:
        monkeypatch.delitem(sys.modules, name, raising=False)
    return importlib.import_module("mcube.preprocess")


def atom(serial, name, resname, chain, resid, xyz, element):
    return ("ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n"
            % (serial, (" " + name)[:4] if len(name) < 4 else name,
               resname, chain, resid, xyz[0], xyz[1], xyz[2], element))


def write_frame(path, o2x_x, o3x_x):
    """A zinc, and one ligand residue with two oxygens placed along x.

    Both oxygens belong to `C:1:MER`, which is the whole point: the per-residue
    census can only keep one of them.
    """
    path.write_text(
        atom(1, "ZN", "ZN", "B", 1, (0.0, 0.0, 0.0), "ZN")
        + atom(2, "O2x", "MER", "C", 1, (o2x_x, 0.0, 0.0), "O")
        + atom(3, "O3x", "MER", "C", 1, (o3x_x, 0.0, 0.0), "O")
        + "END\n")
    return path.as_posix()


# `cutoff`, not `coordination_radius`: that is the key
# `coordination_from_rows` reads, and it defaults to 2.8 A, which is
# inside the 2.85 this test turns on. A wrong key here fails silently -
# the census simply comes back empty - which is its own small argument
# for the gate reporting what it resolved.
INPUTS = {"metals": ["ZN"], "cutoff": 3.0}


class TestTheCensusBlindSpot:
    """Both halves of the same frame pair, so the disagreement is the test."""

    def test_the_census_says_the_held_oxygen_left(self, preprocess, tmp_path):
        before = write_frame(tmp_path / "before.pdb", 2.85, 4.72)
        after = write_frame(tmp_path / "after.pdb", 2.86, 2.17)
        shell_before = preprocess.coordination_shell(before, INPUTS)
        shell_after = preprocess.coordination_shell(after, INPUTS)
        lines = preprocess.compare_coordination(shell_before, shell_after)
        # The census is not wrong about what it measures - O2x really is no
        # longer this residue's nearest donor - but "LEFT" is how it says so,
        # and that is what was read as the oxygen leaving the metal.
        assert any(l.startswith("  LEFT") and "O2x" in l for l in lines)

    def test_the_pair_report_says_it_held(self, preprocess, tmp_path):
        before = write_frame(tmp_path / "before.pdb", 2.85, 4.72)
        after = write_frame(tmp_path / "after.pdb", 2.86, 2.17)
        rows = preprocess.restrained_pair_report(
            [["B:1:ZN", "C:1:O2x", 2.86, 500.0]], before, after)
        assert len(rows) == 1
        assert rows[0]["pair"] == ["B:1:ZN", "C:1:O2x"]
        assert rows[0]["before"] == pytest.approx(2.85, abs=1e-3)
        assert rows[0]["after"] == pytest.approx(2.86, abs=1e-3)
        assert rows[0]["target"] == 2.86

    def test_the_arriving_oxygen_is_reported_too(self, preprocess, tmp_path):
        before = write_frame(tmp_path / "before.pdb", 2.85, 4.72)
        after = write_frame(tmp_path / "after.pdb", 2.86, 2.17)
        rows = preprocess.restrained_pair_report(
            [["B:1:ZN", "C:1:O3x", 4.01, 500.0]], before, after)
        assert rows[0]["before"] == pytest.approx(4.72, abs=1e-3)
        assert rows[0]["after"] == pytest.approx(2.17, abs=1e-3)


class TestTheRowsThemselves:

    def test_a_pair_that_stops_resolving_is_reported_not_dropped(
            self, preprocess, tmp_path):
        # A selector that no longer names an atom is the finding, so it must not
        # vanish from the table the way a skipped row would.
        before = write_frame(tmp_path / "before.pdb", 2.85, 4.72)
        after = write_frame(tmp_path / "after.pdb", 2.86, 2.17)
        rows = preprocess.restrained_pair_report(
            [["B:1:ZN", "C:1:O9x", 2.0]], before, after)
        assert len(rows) == 1
        assert rows[0]["before"] is None and rows[0]["after"] is None

    def test_a_restraint_with_no_target_distance_is_still_measured(
            self, preprocess, tmp_path):
        before = write_frame(tmp_path / "before.pdb", 2.85, 4.72)
        after = write_frame(tmp_path / "after.pdb", 2.86, 2.17)
        rows = preprocess.restrained_pair_report(
            [["B:1:ZN", "C:1:O2x"]], before, after)
        assert rows[0]["target"] is None
        assert rows[0]["before"] == pytest.approx(2.85, abs=1e-3)

    def test_an_empty_restraint_list_gives_no_rows(self, preprocess, tmp_path):
        before = write_frame(tmp_path / "before.pdb", 2.85, 4.72)
        assert preprocess.restrained_pair_report(None, before, before) == []
        assert preprocess.restrained_pair_report([], before, before) == []

    def test_a_missing_structure_does_not_raise(self, preprocess, tmp_path):
        before = write_frame(tmp_path / "before.pdb", 2.85, 4.72)
        rows = preprocess.restrained_pair_report(
            [["B:1:ZN", "C:1:O2x", 2.86]], before, "nowhere/absent.pdb")
        assert rows[0]["before"] == pytest.approx(2.85, abs=1e-3)
        assert rows[0]["after"] is None


class TestWhatTheReportPrints:

    def test_the_printed_table_names_the_per_residue_limit(
            self, preprocess, tmp_path, capsys):
        # The warning only works if it is beside the numbers, which is why it is
        # in the printer and not in a docstring.
        before = write_frame(tmp_path / "before.pdb", 2.85, 4.72)
        after = write_frame(tmp_path / "after.pdb", 2.86, 2.17)
        rows = preprocess.restrained_pair_report(
            [["B:1:ZN", "C:1:O2x", 2.86, 500.0]], before, after)
        preprocess.report_restrained_pairs(rows)
        out = capsys.readouterr().out
        assert "nearest donor per residue" in out
        assert "2.85 ->  2.86" in out or "2.85 -> 2.86" in out
        assert "target 2.86" in out

    def test_the_census_header_says_what_it_is_listing(self, preprocess, capsys):
        preprocess.report_coordination(
            [{"metal": "B:1:ZN", "donor": "C:1:O2x", "resname": "MER",
              "distance": 2.85}], "after MD")
        assert "nearest donor per residue" in capsys.readouterr().out
