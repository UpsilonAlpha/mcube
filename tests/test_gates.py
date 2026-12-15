"""The four generic gates: pytest tests/test_gates.py

`sections`, `region-check`, `frozen-check` and `convergence` were scripts under
`docs/csr/`, and not one of them knew which protein it was: the sections, the
selectors, the structures and the residues all arrive on the command line or in
the site file. So they are `mcube` subcommands, and `docs/csr/*.py` is a
forwarding wrapper that keeps the command typed by hand on a login node working.

What these tests hold onto:

  * a gate's answer is its EXIT CODE, not its wording. A gate whose failure does
    not fail the job is not a gate, so every check here asserts the code.
  * `require.same_as` catches a SECOND difference the author did not declare.
    The expensive case is `qm_residues`: two QM/MM energies computed over
    different QM regions are not comparable at all - one extra water moves the
    total by tens of thousands of kcal/mol - and nothing in either run's output
    says so.
  * nothing project-specific creeps back into the package. `convergence` must
    carry no residue list of its own, and `region-check` must not have the run
    layout's directory name baked past a flag.

Needs only PyYAML. The structures are two- and three-atom PDB records written
into tmp_path: no coordinate file belongs in this repository.
"""

import importlib

import pytest

yaml = pytest.importorskip("yaml")

sections = importlib.import_module("mcube.sections")
region_check = importlib.import_module("mcube.region_check")
frozen_check = importlib.import_module("mcube.frozen_check")
convergence = importlib.import_module("mcube.convergence")


# A QM region as a site file writes one: chain -> {resid: resname}. The names
# are ordinary amino acids because nothing here is about a particular protein.
REGION_A = {"A": {10: "HIS", 12: "ASP"}}
REGION_B = {"A": {10: "HIS", 12: "ASP", 14: "GLU"}}


def require(name, inputs, block, reference=None, reference_from="config.yaml",
            resolved=None):
    return sections.check_require(name, inputs, block, reference,
                                  reference_from, resolved)


# =========================================================
# require: unset / equals
# =========================================================
class TestUnset:
    def test_a_key_that_is_set_is_refused_and_named(self):
        problems, _ = require("arm", {"restraints": [["A:10:NE2", "A:12:OD1", 2.2]]},
                              {"unset": ["restraints"]})
        assert len(problems) == 1
        assert "restraints" in problems[0]

    def test_absent_or_falsy_passes_and_says_what_it_checked(self):
        problems, notes = require("arm", {"restraints": []}, {"unset": ["restraints"]})
        assert problems == []
        assert ("unset", "restraints - not stated in this section") in notes

    def test_a_base_block_value_does_not_trip_unset(self):
        """`unset` is NOT base-merged, and the note says so. It exists to stop a
        hand-written list beating something the stage detects for itself, which
        is a statement about the section; a value the base supplies is not it."""
        problems, _ = require(
            "arm", {}, {"unset": ["restraints"]},
            resolved=[("restraints", [["A:10:NE2", "A:12:OD1", 2.2]],
                       "INHERITED from md.inputs")])
        assert problems == []


class TestEquals:
    def test_a_wrong_value_is_refused_with_both_values(self):
        problems, _ = require("arm", {"charge": 1}, {"equals": {"charge": 2}})
        assert len(problems) == 1
        assert "is 1" in problems[0] and "says 2" in problems[0]

    def test_a_right_value_passes_and_is_reported(self):
        problems, notes = require("arm", {"charge": 2}, {"equals": {"charge": 2}})
        assert problems == []
        assert ("equals", "charge = 2 - holds (STATED)") in notes

    def test_a_value_the_base_block_supplies_satisfies_equals(self):
        """`equals` asserts the value the RUN uses, and mcube merges a section
        over `<stage>.inputs`, so a key the section never states still counts.
        This is what refused `dmmin` for a `temp` and an `implicit` that the
        base block set to exactly what the gate asked for."""
        problems, notes = require(
            "arm", {}, {"equals": {"temp": 300}},
            resolved=[("temp", 300, "INHERITED from md.inputs")])
        assert problems == []
        assert ("equals", "temp = 300 - holds (INHERITED from md.inputs)") in notes

    def test_a_key_in_neither_the_section_nor_the_base_is_still_refused(self):
        problems, _ = require("arm", {}, {"equals": {"temp": 300}}, resolved=[])
        assert len(problems) == 1
        assert "set nowhere" in problems[0]

    def test_a_missing_key_is_refused_rather_than_ignored(self):
        problems, _ = require("arm", {}, {"equals": {"rigid_water": False}})
        assert len(problems) == 1

    def test_zero_does_not_satisfy_false(self):
        """`False == 0` in Python, and a gate that cannot tell them apart will
        one day pass something it was written to stop."""
        assert require("arm", {"rigid_water": 0}, {"equals": {"rigid_water": False}})[0]
        assert require("arm", {"actradius": False}, {"equals": {"actradius": 0}})[0]


class TestAnUnknownRequireKey:
    def test_it_is_refused_rather_than_ignored(self):
        problems, _ = require("arm", {}, {"same_region_as": "ref"})
        assert len(problems) == 1
        assert "same_region_as" in problems[0]


# =========================================================
# require: same_as - the controlled comparison
# =========================================================
class TestSameAs:
    def test_identical_apart_from_the_declared_keys_passes(self):
        inputs = {"charge": 2, "qm_residues": REGION_A, "dft_basis": "def2-TZVP"}
        ref = {"charge": 2, "qm_residues": REGION_A, "dft_basis": "def2-SVP"}
        problems, notes = require("arm", inputs, {"same_as": {"section": "ref",
                                                              "except": ["dft_basis"]}}, ref)
        assert problems == []
        assert any(label == "same_as" for label, _ in notes)

    def test_a_differing_qm_region_is_caught(self):
        """The expensive one. Two QM/MM totals over different QM regions are not
        comparable, and a run with the wrong one completes and looks normal."""
        inputs = {"charge": 2, "qm_residues": REGION_B}
        ref = {"charge": 2, "qm_residues": REGION_A}
        problems, _ = require("arm", inputs, {"same_as": {"section": "ref"}}, ref)
        assert len(problems) == 1
        assert "qm_residues" in problems[0]

    def test_a_qm_region_difference_can_be_declared_on_purpose(self):
        inputs = {"charge": 2, "qm_residues": REGION_B}
        ref = {"charge": 2, "qm_residues": REGION_A}
        problems, _ = require("arm", inputs,
                              {"same_as": {"section": "ref", "except": ["qm_residues"]}}, ref)
        assert problems == []

    def test_a_second_undeclared_difference_stops_everything_and_is_named(self):
        inputs = {"charge": 2, "actradius": 9, "qm_residues": REGION_B}
        ref = {"charge": 2, "actradius": 8, "qm_residues": REGION_A}
        problems, _ = require("arm", inputs,
                              {"same_as": {"section": "ref", "except": ["actradius"]}}, ref)
        assert len(problems) == 1
        assert "qm_residues" in problems[0]
        assert "actradius" not in problems[0].split(":")[-1]

    def test_a_key_only_the_reference_has_still_counts_as_a_difference(self):
        problems, _ = require("arm", {"charge": 2},
                              {"same_as": {"section": "ref"}}, {"charge": 2, "actradius": 8})
        assert len(problems) == 1
        assert "actradius" in problems[0]

    def test_a_bare_string_names_the_reference(self):
        problems, notes = require("arm", {"charge": 2}, {"same_as": "ref"}, {"charge": 2})
        assert problems == []
        assert any("ref" in text for label, text in notes if label == "same_as")

    def test_a_missing_reference_is_an_error_not_a_pass(self):
        problems, _ = require("arm", {"charge": 2}, {"same_as": {"section": "ghost"}}, None)
        assert len(problems) == 1
        assert "ghost" in problems[0]

    def test_where_the_reference_was_read_from_is_reported(self):
        _, notes = require("arm", {"charge": 2}, {"same_as": "ref"}, {"charge": 2},
                           reference_from="this site file (not yet in config.yaml)")
        assert any("this site file" in text for _, text in notes)

    def test_an_except_entry_that_guards_nothing_is_said_so(self):
        _, notes = require("arm", {"charge": 2}, {"same_as": {"section": "ref",
                                                              "except": ["dft_basis"]}},
                           {"charge": 2})
        assert any("in `except` but identical" in text for _, text in notes)


# =========================================================
# region-check: the region a structure was PRODUCED with
# =========================================================
def write_run(tmp_path, consumer_stage, consumer_inputs, producer_inputs,
              base=None, require_block=None, outputs="protdft"):
    """A run directory: one producing qmmm section, one consuming section."""
    config = {"qmmm": {"inputs": base or {"actradius": 8, "qm_residues": REGION_A}},
              "qmmm_ref": {"inputs": producer_inputs}}
    (tmp_path / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    body = {"stage": consumer_stage, "inputs": consumer_inputs}
    if require_block:
        body["require"] = require_block
    site = {"sections": {"ref": {"stage": "qmmm", "inputs": producer_inputs},
                         "arm": body}}
    (tmp_path / "site.yaml").write_text(yaml.safe_dump(site, sort_keys=False))
    return [str(tmp_path / "site.yaml"), "--config", str(tmp_path / "config.yaml")]


def consumed(outputs="protdft"):
    return "%s/qmmm_ref/QM_MM_optimized.pdb" % outputs


class TestRegionCheck:
    def test_the_same_region_as_its_producer_passes_in_strict_mode(self, tmp_path, capsys):
        argv = write_run(tmp_path, "neb",
                         {"reactant_pdb": consumed(), "product_pdb": consumed(),
                          "actradius": 8, "qm_residues": REGION_A},
                         {"pdb_file": "crystal.pdb", "actradius": 8,
                          "qm_residues": REGION_A})
        assert region_check.main(argv + ["--strict"]) == 0
        assert "[OK]" in capsys.readouterr().out

    def test_a_frozen_stage_with_a_different_region_fails_strict(self, tmp_path, capsys):
        """A NEB freezes its endpoints, so an endpoint optimised with a narrower
        region is not a stationary point of the path's own surface."""
        argv = write_run(tmp_path, "neb",
                         {"reactant_pdb": consumed(), "product_pdb": consumed(),
                          "actradius": 9, "qm_residues": REGION_A},
                         {"pdb_file": "crystal.pdb", "actradius": 8,
                          "qm_residues": REGION_A})
        assert region_check.main(argv + ["--strict"]) == 1
        out = capsys.readouterr().out
        assert "FAIL" in out and "actradius" in out

    def test_the_same_difference_is_reported_without_strict_but_exits_zero(self, tmp_path, capsys):
        argv = write_run(tmp_path, "neb",
                         {"reactant_pdb": consumed(), "product_pdb": consumed(),
                          "actradius": 9, "qm_residues": REGION_A},
                         {"pdb_file": "crystal.pdb", "actradius": 8,
                          "qm_residues": REGION_A})
        assert region_check.main(argv) == 0
        assert "FAIL" in capsys.readouterr().out

    def test_a_reminimising_stage_is_information_not_a_failure(self, tmp_path, capsys):
        """A `qmmm` section relaxes whatever the new region frees, so widening it
        is how a region gets fixed rather than a defect."""
        argv = write_run(tmp_path, "qmmm",
                         {"pdb_file": consumed(), "actradius": 9,
                          "qm_residues": REGION_A},
                         {"pdb_file": "crystal.pdb", "actradius": 8,
                          "qm_residues": REGION_A})
        assert region_check.main(argv + ["--strict"]) == 0
        assert "differs" in capsys.readouterr().out

    def test_a_declared_difference_passes_strict(self, tmp_path):
        argv = write_run(tmp_path, "neb",
                         {"reactant_pdb": consumed(), "product_pdb": consumed(),
                          "actradius": 9, "qm_residues": REGION_A},
                         {"pdb_file": "crystal.pdb", "actradius": 8,
                          "qm_residues": REGION_A},
                         require_block={"same_as": {"section": "ref",
                                                    "except": ["actradius"]}})
        assert region_check.main(argv + ["--strict"]) == 0

    def test_an_inherited_key_is_compared_as_the_run_resolves_it(self, tmp_path):
        """The consumer states no `actradius` at all and inherits 8 from the base
        `qmmm.inputs`, so it really does differ from a producer that set 9.
        Reading only the section's own inputs would call this consistent."""
        argv = write_run(tmp_path, "neb",
                         {"reactant_pdb": consumed(), "product_pdb": consumed()},
                         {"pdb_file": "crystal.pdb", "actradius": 9},
                         base={"actradius": 8})
        assert region_check.main(argv + ["--strict"]) == 1

    def test_a_structure_no_section_produced_is_not_checked(self, tmp_path, capsys):
        argv = write_run(tmp_path, "neb",
                         {"reactant_pdb": "crystal.pdb", "product_pdb": "crystal.pdb"},
                         {"pdb_file": "crystal.pdb", "actradius": 8})
        assert region_check.main(argv + ["--strict"]) == 0
        assert "Not checked" in capsys.readouterr().out

    def test_the_run_layout_directory_is_a_flag_not_a_constant(self, tmp_path, capsys):
        """The directory a job script writes `<stage>_<name>/` under is the
        project's, not the tool's. A project that calls it something else passes
        `--outputs` and the gate still finds the producing section."""
        argv = write_run(tmp_path, "neb",
                         {"reactant_pdb": consumed("runs"), "product_pdb": consumed("runs"),
                          "actradius": 9},
                         {"pdb_file": "crystal.pdb", "actradius": 8},
                         base={"actradius": 8})
        assert region_check.main(argv + ["--strict"]) == 0        # not found at all
        assert "Not checked" in capsys.readouterr().out
        assert region_check.main(argv + ["--strict", "--outputs", "runs"]) == 1

    def test_what_it_resolved_and_from_where_is_printed(self, tmp_path, capsys):
        argv = write_run(tmp_path, "qmmm", {"pdb_file": consumed()},
                         {"pdb_file": "crystal.pdb"})
        region_check.main(argv)
        assert "producing-run directory: protdft (default)" in capsys.readouterr().out
        region_check.main(argv + ["--outputs", "runs"])
        assert "producing-run directory: runs (--outputs)" in capsys.readouterr().out

    def test_a_stage_with_no_qm_region_is_skipped(self, tmp_path, capsys):
        """`md` resolves no QM region, so comparing one says nothing."""
        argv = write_run(tmp_path, "md", {"pdb_file": consumed(), "actradius": 99},
                         {"pdb_file": "crystal.pdb", "actradius": 8})
        assert region_check.main(argv + ["--strict"]) == 0
        assert "<- qmmm_ref" not in capsys.readouterr().out


# =========================================================
# frozen-check: do two endpoints differ only inside the region?
# =========================================================
def pdb(*rows):
    """ATOM records from (serial, name, resname, chain, resseq, x, y, z)."""
    return "".join(
        "ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f\n" % row for row in rows)


THREE = ((1, " CA ", "GLY", "A", 1, 0.0, 0.0, 0.0),
         (2, " CA ", "ALA", "A", 2, 1.0, 0.0, 0.0),
         (3, " CA ", "SER", "A", 3, 9.0, 0.0, 0.0))


def pair(tmp_path, moved_index, shift=0.5):
    left = tmp_path / "reactant.pdb"
    left.write_text(pdb(*THREE))
    rows = [list(r) for r in THREE]
    rows[moved_index][5] += shift
    right = tmp_path / "product.pdb"
    right.write_text(pdb(*[tuple(r) for r in rows]))
    return str(left), str(right)


class TestFrozenCheck:
    def test_motion_only_inside_the_active_region_passes(self, tmp_path):
        left, right = pair(tmp_path, 1)
        act = tmp_path / "active_atoms"
        act.write_text("0 1\n")                      # 0-based, as ASH writes them
        assert frozen_check.main([left, right, "--actatoms", str(act)]) == 0

    def test_motion_outside_the_active_region_fails(self, tmp_path, capsys):
        left, right = pair(tmp_path, 2)
        act = tmp_path / "active_atoms"
        act.write_text("0 1\n")
        assert frozen_check.main([left, right, "--actatoms", str(act)]) == 3
        assert "OUTSIDE the active region" in capsys.readouterr().out

    def test_without_an_actatoms_file_the_verdict_is_not_computable(self, tmp_path):
        left, right = pair(tmp_path, 2)
        assert frozen_check.main([left, right]) == 1

    def test_different_atom_counts_cannot_be_a_path_at_all(self, tmp_path):
        left, right = pair(tmp_path, 1)
        (tmp_path / "short.pdb").write_text(pdb(*THREE[:2]))
        assert frozen_check.main([left, str(tmp_path / "short.pdb")]) == 2

    def test_the_same_count_in_a_different_order_is_refused(self, tmp_path):
        left, _ = pair(tmp_path, 1)
        (tmp_path / "shuffled.pdb").write_text(pdb(*reversed(THREE)))
        assert frozen_check.main([left, str(tmp_path / "shuffled.pdb")]) == 2

    def test_candidate_radii_are_sized_from_the_structure(self, tmp_path, capsys):
        left, right = pair(tmp_path, 2)
        assert frozen_check.main([left, right, "--origin", "A:1:CA",
                                  "--radii", "2,12"]) == 1
        out = capsys.readouterr().out
        assert "radius" in out and "PASS" in out and "FAIL" in out


# =========================================================
# convergence: the site residues are the caller's, not the tool's
# =========================================================
class TestConvergence:
    def test_the_package_carries_no_residue_list_of_its_own(self):
        """This is the regression: the module used to hold one project's
        active-site residues as a constant, so it answered the wrong question
        for every other protein."""
        assert not hasattr(convergence, "SITE_RESIDUES")

    def test_residues_are_read_from_the_command_line(self):
        assert convergence.parse_residues("88,90,92") == (88, 90, 92)
        assert convergence.parse_residues("88 90 92") == (88, 90, 92)
        assert convergence.parse_residues("") == ()
        assert convergence.parse_residues(None) == ()

    def test_no_run_directory_prints_the_usage_and_exits_two(self, capsys):
        assert convergence.main([]) == 2
        assert "RUN_DIR" in capsys.readouterr().out

    def test_what_it_resolved_and_from_where_is_printed(self, tmp_path, capsys):
        convergence.main([str(tmp_path), "--site-residues", "7,9"])
        out = capsys.readouterr().out
        assert "site residues: 7, 9 (--site-residues)" in out

    def test_without_site_residues_it_says_the_section_is_skipped(self, tmp_path, capsys):
        convergence.main([str(tmp_path)])
        assert "site section is skipped" in capsys.readouterr().out

    def test_a_directory_that_is_not_one_is_named_and_the_rest_continue(self, tmp_path, capsys):
        assert convergence.main([str(tmp_path / "nope"), str(tmp_path)]) == 0
        assert "not a directory" in capsys.readouterr().out


# =========================================================
# the gates are reachable, and the old paths still work
# =========================================================
class TestTheCliWiring:
    def test_every_gate_resolves_to_a_callable(self):
        from mcube import cli
        for name, (module_name, entry) in cli.GATES.items():
            module = importlib.import_module("mcube." + module_name)
            assert callable(getattr(module, entry)), name

    def test_mcube_help_lists_them(self):
        from mcube import cli
        text = cli.build_parser().format_help()
        for name in cli.GATES:
            assert name in text

    def test_a_gate_exits_with_the_gates_own_code(self, tmp_path, monkeypatch):
        """`mcube frozen-check` on a pair that is not one system in two
        geometries must exit 2, not 0: a gate whose failure does not fail the
        job is not a gate."""
        from mcube import cli
        left, _ = pair(tmp_path, 1)
        (tmp_path / "short.pdb").write_text(pdb(*THREE[:2]))
        monkeypatch.setattr("sys.argv", ["mcube", "frozen-check", left,
                                         str(tmp_path / "short.pdb")])
        with pytest.raises(SystemExit) as exit_info:
            cli.main()
        assert exit_info.value.code == 2

    def test_a_gate_gets_its_own_flags_rather_than_mcubes_parser(self, tmp_path, monkeypatch):
        """`--strict` and `--outputs` belong to the gate. If mcube's parser saw
        them first, the gate would never be told."""
        from mcube import cli
        argv = write_run(tmp_path, "neb",
                         {"reactant_pdb": consumed(), "product_pdb": consumed(),
                          "actradius": 9},
                         {"pdb_file": "crystal.pdb", "actradius": 8},
                         base={"actradius": 8})
        monkeypatch.setattr("sys.argv", ["mcube", "region-check"] + argv + ["--strict"])
        with pytest.raises(SystemExit) as exit_info:
            cli.main()
        assert exit_info.value.code == 1

    def test_the_project_wrapper_forwards_to_the_package(self):
        """`python docs/csr/sections.py ...` is typed by hand many times a week.
        The wrapper must call the package, not hold a second copy of the gate."""
        from pathlib import Path
        root = Path(__file__).resolve().parents[1]
        for name, symbol in (("sections", "cli"), ("region_check", "main"),
                             ("frozen_check", "main"), ("convergence", "main")):
            text = (root / "docs" / "csr" / (name + ".py")).read_text(encoding="utf-8")
            assert "from mcube.%s import %s" % (name, symbol) in text
            assert len(text.splitlines()) < 60, "a wrapper, not a copy"

    def test_the_project_wrapper_pins_the_projects_residues(self):
        """The one project-specific thing `convergence` carried now lives in the
        project's wrapper, so `convergence.sh` keeps reporting the same site."""
        from pathlib import Path
        root = Path(__file__).resolve().parents[1]
        text = (root / "docs" / "csr" / "convergence.py").read_text(encoding="utf-8")
        assert "--site-residues" in text


class TestThePackageStaysGeneral:
    """A grep is a blunt instrument, but this is the one thing a reader cannot
    check by running the code: that the next protein needs no edit here."""

    PROJECT_WORDS = ("meropenem", "michaelis", "attackmin", "ringopen",
                     "aspdft", "aspxtb", "lanmodulin")

    @pytest.mark.parametrize("module", ["sections", "region_check",
                                        "frozen_check", "convergence"])
    def test_no_project_names_in_the_gate(self, module):
        from pathlib import Path
        text = (Path(__file__).resolve().parents[1] / "src" / "mcube"
                / (module + ".py")).read_text(encoding="utf-8").lower()
        found = [word for word in self.PROJECT_WORDS if word in text]
        assert not found, found

    @pytest.mark.parametrize("module", ["sections", "region_check",
                                        "frozen_check", "convergence"])
    def test_no_absolute_path_in_the_gate(self, module):
        from pathlib import Path
        text = (Path(__file__).resolve().parents[1] / "src" / "mcube"
                / (module + ".py")).read_text(encoding="utf-8")
        for fragment in ("/scratch/", "/home/", "/QRISdata", "C:\\"):
            assert fragment not in text, fragment
