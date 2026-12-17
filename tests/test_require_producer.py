"""A gate on what a run MEASURED, not on how it was configured:
pytest tests/test_require_producer.py

Every other `require:` key checks configuration. That is what let three runs in a
row pass every gate while the structure they handed along became unusable: the
configuration was not wrong, the output was. `require.producer` reads the named
section's own `results` from config.yaml and bounds a recorded number, so the
next stage refuses to start from a run that did not settle.

The numbers here are the ones that prompted it: a run this project calls
converged settled to 0.03 A across its last four RMSD deciles, and one still
climbing gave 0.20.
"""

import pytest

from mcube.sections import check_producer

SETTLED = {"md_relax": {"results": {"rmsd_spread_last4": 0.03,
                                    "rmsd_deciles": [1.41, 1.38, 1.38, 1.40]}}}
DRIFTING = {"md_dmeq": {"results": {"rmsd_spread_last4": 0.20,
                                    "rmsd_deciles": [0.85, 1.42, 1.56, 1.50]}}}


class TestTheBound:

    def test_a_settled_producer_passes_and_says_so(self):
        problems, notes = check_producer(
            "qmmm", {"producer": {"section": "md_relax",
                                  "rmsd_spread_last4": {"max": 0.10}}}, SETTLED)
        assert problems == []
        assert any(label == "producer" and "0.03" in text for label, text in notes)

    def test_a_drifting_producer_is_refused(self):
        problems, _ = check_producer(
            "qmmm", {"producer": {"section": "md_dmeq",
                                  "rmsd_spread_last4": {"max": 0.10}}}, DRIFTING)
        assert len(problems) == 1
        assert "0.2" in problems[0] and "max" in problems[0]

    def test_a_bare_number_means_max(self):
        # `{max: 0.10}` is the explicit form; the shorthand has to mean the same
        # thing or a config written either way would gate differently.
        problems, _ = check_producer(
            "qmmm", {"producer": {"section": "md_dmeq",
                                  "rmsd_spread_last4": 0.10}}, DRIFTING)
        assert len(problems) == 1

    def test_min_bounds_the_other_way(self):
        problems, _ = check_producer(
            "qmmm", {"producer": {"section": "md_relax",
                                  "rmsd_spread_last4": {"min": 0.10}}}, SETTLED)
        assert len(problems) == 1 and "min" in problems[0]

    def test_an_unknown_comparison_is_refused_rather_than_ignored(self):
        problems, _ = check_producer(
            "qmmm", {"producer": {"section": "md_relax",
                                  "rmsd_spread_last4": {"about": 0.10}}}, SETTLED)
        assert len(problems) == 1 and "about" in problems[0]


class TestWhatCountsAsUnknown:
    """"Not measured" must refuse, because that is the commonest failure."""

    def test_a_key_the_producer_never_recorded_refuses(self):
        problems, _ = check_producer(
            "qmmm", {"producer": {"section": "md_relax",
                                  "box_drift": {"max": 0.01}}}, SETTLED)
        assert len(problems) == 1 and "box_drift" in problems[0]

    def test_a_producer_that_has_not_run_refuses(self):
        problems, _ = check_producer(
            "qmmm", {"producer": {"section": "md_never",
                                  "rmsd_spread_last4": {"max": 0.10}}}, SETTLED)
        assert len(problems) == 1 and "has not run" in problems[0]

    def test_producer_without_a_section_refuses(self):
        problems, _ = check_producer(
            "qmmm", {"producer": {"rmsd_spread_last4": {"max": 0.10}}}, SETTLED)
        assert len(problems) == 1 and "section" in problems[0]


class TestItStaysOutOfTheWay:

    def test_no_producer_block_is_silent(self):
        assert check_producer("qmmm", {"equals": {"charge": 2}}, SETTLED) == ([], [])
        assert check_producer("qmmm", None, SETTLED) == ([], [])

    def test_producer_is_an_accepted_require_key(self):
        # Without this the whitelist in `check_require` would refuse the block
        # as an unknown key before `check_producer` ever saw it.
        from mcube.sections import check_require
        problems, _ = check_require(
            "qmmm", {}, {"producer": {"section": "md_relax"}}, {}, "site.yaml")
        assert not any("unknown" in p or "producer" in p for p in problems)
