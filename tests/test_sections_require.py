"""sections.py's declarative gates: pytest tests/test_sections_require.py

Every `docs/csr/*.sh` launcher was the same shell script with a different
hand-written preflight block in the middle, and they diverged: `aspqm2.sh`
*warned* when something was restrained where `aspdft.sh` *refused*. A gate
written per run is a gate that is wrong somewhere. These are the same checks as
config, so a new arm is a section in site.yaml and nothing else.

The one that earns its keep is `same_as`: a two-arm comparison with a second
variable changed by accident decides nothing, and nothing in the output of
either run would say so.

Needs only PyYAML.
"""

import importlib.util
import sys
import types
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")
pytest.importorskip("openmm", reason="sections.main imports mcube.preprocess")

ASH_NAMES = ("Fragment", "OpenMM_Modeller", "small_molecule_parameterizer",
             "merge_pdb_files")

# The gate lives in the package now (`mcube sections`); `docs/csr/sections.py`
# is a forwarding wrapper. Importing the package module is what both paths run.

PDB = ("HETATM    1 ZN   ZN  B   1       0.000   0.000   0.000\n"
       "ATOM      2  NE2 HIS A  88       0.000   0.000   2.100\n")


@pytest.fixture
def mod(monkeypatch):
    stub = types.ModuleType("ash")
    for name in ASH_NAMES:
        setattr(stub, name, lambda *a, **k: None)
    monkeypatch.setitem(sys.modules, "ash", stub)
    for name in [m for m in sys.modules if m == "mcube" or m.startswith("mcube.")]:
        monkeypatch.delitem(sys.modules, name, raising=False)
    return importlib.import_module("mcube.sections")


@pytest.fixture
def home(tmp_path, monkeypatch):
    (tmp_path / "md_results").mkdir()
    (tmp_path / "md_results" / "last.pdb").write_text(PDB)
    (tmp_path / "config.yaml").write_text("preprocess:\n  inputs: {}\n")
    monkeypatch.chdir(tmp_path)
    return tmp_path


def site(home, body):
    path = home / "site.yaml"
    path.write_text(yaml.safe_dump({"sections": body}, sort_keys=False))
    return str(path)


def written(home, section):
    data = yaml.safe_load(open(home / "config.yaml"))
    return (data.get(section) or {}).get("inputs")


BASE = {"pdb_file": "md_results/last.pdb", "charge": 2, "rigid_water": False}


class TestUnsetAndEquals:
    def test_a_section_passes_when_its_requirements_hold(self, mod, home):
        file = site(home, {"arm": {
            "stage": "qmmm",
            "require": {"unset": ["opt_constraints"], "equals": {"charge": 2}},
            "inputs": dict(BASE)}})
        mod.main(file, ["arm"])
        assert written(home, "qmmm_arm")["charge"] == 2

    def test_a_key_that_must_be_unset_stops_everything(self, mod, home):
        """D134: opt_constraints on a qmmm run makes convergence unreachable."""
        file = site(home, {"arm": {
            "stage": "qmmm",
            "require": {"unset": ["opt_constraints"]},
            "inputs": dict(BASE, opt_constraints=[["B:1:ZN", "A:88:NE2", 2.8]])}})
        with pytest.raises(SystemExit):
            mod.main(file, ["arm"])
        assert written(home, "qmmm_arm") is None

    def test_a_wrong_value_stops_everything(self, mod, home):
        file = site(home, {"arm": {
            "stage": "qmmm",
            "require": {"equals": {"charge": 2}},
            "inputs": dict(BASE, charge=0)}})
        with pytest.raises(SystemExit):
            mod.main(file, ["arm"])
        assert written(home, "qmmm_arm") is None

    def test_false_is_a_value_and_not_an_absence(self, mod, home):
        """`rigid_water: false` must satisfy equals, not read as unset."""
        file = site(home, {"arm": {
            "stage": "qmmm",
            "require": {"equals": {"rigid_water": False}},
            "inputs": dict(BASE)}})
        mod.main(file, ["arm"])
        assert written(home, "qmmm_arm")["rigid_water"] is False

    def test_zero_does_not_satisfy_a_false_requirement(self, mod, home):
        """Python says False == 0; a gate that cannot tell them apart is a gate
        that will one day pass something it was written to stop."""
        file = site(home, {"arm": {
            "stage": "qmmm",
            "require": {"equals": {"rigid_water": False}},
            "inputs": dict(BASE, rigid_water=0)}})
        with pytest.raises(SystemExit):
            mod.main(file, ["arm"])

    def test_false_does_not_satisfy_a_zero_requirement(self, mod, home):
        file = site(home, {"arm": {
            "stage": "qmmm",
            "require": {"equals": {"actradius": 0}},
            "inputs": dict(BASE, actradius=False)}})
        with pytest.raises(SystemExit):
            mod.main(file, ["arm"])

    def test_an_unknown_require_key_is_refused_rather_than_ignored(self, mod, home):
        """A typo in a gate is a gate that does not run, which is the worst case."""
        file = site(home, {"arm": {
            "stage": "qmmm",
            "require": {"equal": {"charge": 2}},
            "inputs": dict(BASE)}})
        with pytest.raises(SystemExit):
            mod.main(file, ["arm"])


class TestSameAs:
    def ref_written(self, home):
        data = yaml.safe_load(open(home / "config.yaml"))
        data["qmmm_ref"] = {"inputs": dict(BASE, qm_engine="dft", opt_maxiter=60)}
        (home / "config.yaml").write_text(yaml.safe_dump(data, sort_keys=False))

    def test_identical_except_the_named_keys_passes(self, mod, home):
        self.ref_written(home)
        file = site(home, {"arm": {
            "stage": "qmmm",
            "require": {"same_as": {"section": "ref",
                                    "except": ["qm_engine", "opt_maxiter"]}},
            "inputs": dict(BASE, opt_maxiter=300)}})
        mod.main(file, ["arm"])
        assert written(home, "qmmm_arm")["opt_maxiter"] == 300

    def test_a_second_difference_stops_everything_and_is_named(self, mod, home):
        """The whole point: a comparison with two variables changed is not one."""
        self.ref_written(home)
        file = site(home, {"arm": {
            "stage": "qmmm",
            "require": {"same_as": {"section": "ref", "except": ["qm_engine"]}},
            "inputs": dict(BASE, charge=1, opt_maxiter=60)}})
        with pytest.raises(SystemExit):
            mod.main(file, ["arm"])
        assert written(home, "qmmm_arm") is None

    def test_the_reference_is_read_from_config_not_the_site_file(self, mod, home):
        """config.yaml is what the job reads, so it is what must match."""
        self.ref_written(home)
        file = site(home, {
            "ref": {"stage": "qmmm", "inputs": dict(BASE, qm_engine="dft",
                                                    opt_maxiter=60, charge=7)},
            "arm": {"stage": "qmmm",
                    "require": {"same_as": {"section": "ref",
                                            "except": ["qm_engine", "opt_maxiter"]}},
                    "inputs": dict(BASE, opt_maxiter=300)}})
        # site.yaml's `ref` has charge 7 and config.yaml's has 2; the arm has 2,
        # so this passes only if the written section is the reference.
        mod.main(file, ["arm"])
        assert written(home, "qmmm_arm")["charge"] == 2

    def test_a_missing_reference_is_an_error_not_a_pass(self, mod, home):
        file = site(home, {"arm": {
            "stage": "qmmm",
            "require": {"same_as": {"section": "nosuch"}},
            "inputs": dict(BASE)}})
        with pytest.raises(SystemExit):
            mod.main(file, ["arm"])

    def test_a_bare_string_names_the_reference(self, mod, home):
        self.ref_written(home)
        file = site(home, {"arm": {
            "stage": "qmmm", "require": {"same_as": "ref"},
            "inputs": dict(BASE, qm_engine="dft", opt_maxiter=60)}})
        mod.main(file, ["arm"])
        assert written(home, "qmmm_arm")["qm_engine"] == "dft"


class TestSubmit:
    def test_the_sbatch_line_comes_from_config(self, mod):
        cmd = mod.sbatch_command("arm", "qmmm_arm", "qmmm",
                                 {"cores": 8, "mem": "16G", "time": "24:00:00",
                                  "partition": "general"}, "/r/run.slurm")
        assert cmd == ["sbatch", "-J", "arm", "-p", "general",
                       "--cpus-per-task=8", "--mem=16G", "-t", "24:00:00",
                       "/r/run.slurm", "qmmm", "qmmm_arm"]

    def test_extra_flags_pass_through(self, mod):
        """A GPU submission needs `-q gpu`, which run.slurm hardcodes wrongly."""
        cmd = mod.sbatch_command("arm", "qmmm_arm", "qmmm",
                                 {"extra": ["-q", "gpu"]}, "/r/run.slurm")
        assert cmd[-5:-3] == ["-q", "gpu"]

    def test_a_dry_run_checks_without_writing(self, mod, home, capsys):
        file = site(home, {"arm": {
            "stage": "qmmm", "submit": {"cores": 8},
            "require": {"equals": {"charge": 2}},
            "inputs": dict(BASE)}})
        mod.main(file, ["arm"], dry_run=True)
        assert written(home, "qmmm_arm") is None
        assert "sbatch" in capsys.readouterr().out

    def test_a_dry_run_still_refuses_a_failing_gate(self, mod, home):
        file = site(home, {"arm": {
            "stage": "qmmm", "submit": {"cores": 8},
            "require": {"equals": {"charge": 2}},
            "inputs": dict(BASE, charge=0)}})
        with pytest.raises(SystemExit):
            mod.main(file, ["arm"], dry_run=True)


class TestEqualsReadsWhatTheRunReads:
    """`equals` asserts the value the RUN uses, so it is checked base-merged.

    mcube merges a section's `inputs` over the base `<stage>.inputs` block
    (`md.md_inputs`, `cli.env_exports`), so a key the section never states is
    still read, at whatever the base says. Checking the bare section refused
    the mutant arm's `dmmin` for `implicit` and `temp` being None while
    `md.inputs` set both to exactly what the gate asked for. A gate that fails
    on a value that is right is the same defect as one that passes on a value
    that is wrong: both teach the next reader to route around it.

    `unset` is the deliberate exception and the last test here pins it.
    """

    def base(self, home, inputs):
        data = yaml.safe_load(open(home / "config.yaml"))
        data["md"] = {"inputs": dict(inputs)}
        (home / "config.yaml").write_text(yaml.safe_dump(data, sort_keys=False))

    def test_a_value_only_the_base_block_states_satisfies_equals(self, mod, home):
        self.base(home, {"temp": 300})
        file = site(home, {"arm": {
            "stage": "md",
            "require": {"equals": {"temp": 300}},
            "inputs": dict(BASE)}})
        mod.main(file, ["arm"])
        assert written(home, "md_arm")["charge"] == 2

    def test_an_inherited_false_satisfies_a_false_requirement(self, mod, home):
        """`implicit: false` in the base block is a value, not an absence - the
        exact pair `dmmin` was refused on."""
        self.base(home, {"implicit": False, "temp": 300})
        file = site(home, {"arm": {
            "stage": "md",
            "require": {"equals": {"implicit": False, "temp": 300}},
            "inputs": dict(BASE)}})
        mod.main(file, ["arm"])
        assert written(home, "md_arm") is not None

    def test_a_key_set_nowhere_is_still_refused(self, mod, home):
        """The direction that must not loosen: absent is not false and not 300."""
        self.base(home, {"cores": 16})
        file = site(home, {"arm": {
            "stage": "md",
            "require": {"equals": {"temp": 300}},
            "inputs": dict(BASE)}})
        with pytest.raises(SystemExit):
            mod.main(file, ["arm"])
        assert written(home, "md_arm") is None

    def test_a_wrong_value_in_the_base_block_refuses(self, mod, home):
        self.base(home, {"temp": 310})
        file = site(home, {"arm": {
            "stage": "md",
            "require": {"equals": {"temp": 300}},
            "inputs": dict(BASE)}})
        with pytest.raises(SystemExit):
            mod.main(file, ["arm"])

    def test_the_section_overrides_the_base_block(self, mod, home):
        """The section is what the merge puts on top, so it is what counts."""
        self.base(home, {"temp": 310})
        file = site(home, {"arm": {
            "stage": "md",
            "require": {"equals": {"temp": 300}},
            "inputs": dict(BASE, temp=300)}})
        mod.main(file, ["arm"])
        assert written(home, "md_arm")["temp"] == 300

    def test_the_report_names_where_a_passing_value_came_from(self, mod, home, capsys):
        """D317/D320: inherited and stated resolve alike and are not alike."""
        self.base(home, {"temp": 300})
        file = site(home, {"arm": {
            "stage": "md",
            "require": {"equals": {"temp": 300, "charge": 2}},
            "inputs": dict(BASE)}})
        mod.main(file, ["arm"], dry_run=True)
        out = capsys.readouterr().out
        assert "INHERITED from md.inputs" in out
        assert "STATED" in out

    def test_unset_is_not_merged_so_a_base_value_does_not_trip_it(self, mod, home):
        """The asymmetry, and it is deliberate. `unset` exists so a hand list
        cannot silently beat something the stage detects for itself - `dmmin`'s
        `restraints: null` against `coordination_redetect`. That is a statement
        about what the SECTION says; a value the base supplies is not it."""
        self.base(home, {"opt_constraints": [["B:1:ZN", "A:88:NE2", 2.8]]})
        file = site(home, {"arm": {
            "stage": "md",
            "require": {"unset": ["opt_constraints"]},
            "inputs": dict(BASE)}})
        mod.main(file, ["arm"])
        assert written(home, "md_arm") is not None
