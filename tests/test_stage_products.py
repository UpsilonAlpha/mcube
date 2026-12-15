"""A stage that computed nothing must not exit zero: pytest tests/test_stage_products.py

Job 31186038 asked for 3 ps of QM/MM MD, built the system, printed [DONE] in
14 s and was recorded COMPLETED, with a results record holding only the QM
level and the metal parameters - no energy, no trajectory, no structure (D153).
Slurm's own record said success, so nothing downstream had any reason to doubt
it, and the rate it was submitted to measure stayed unmeasured for a day.

`confirm_produced` is the one place that can catch the whole class, because
every stage's result passes through it. It lives in cli.py, which imports only
argparse/importlib/os, so these run without ASH or OpenMM.
"""

import pytest

from mcube.cli import STAGE_PRODUCTS, confirm_produced


class TestItRaisesOnAResultThatComputedNothing:
    def test_the_qmrate_record_verbatim(self):
        """What 31186038 actually wrote into config.yaml."""
        with pytest.raises(SystemExit) as exc:
            confirm_produced("qmmm", {"qm_level": "GFN2-xTB", "metal_parameters": "iod"})
        assert "computed nothing" in str(exc.value)

    def test_the_message_names_what_was_missing_and_what_was_there(self):
        with pytest.raises(SystemExit) as exc:
            confirm_produced("qmmm", {"qm_level": "GFN2-xTB"})
        message = str(exc.value)
        assert "optimized_pdb" in message and "qm_level" in message

    def test_an_empty_record_says_so(self):
        with pytest.raises(SystemExit) as exc:
            confirm_produced("sp", {})
        assert "an empty record" in str(exc.value)

    def test_a_product_key_present_but_none_does_not_count(self):
        """A key written as a placeholder is not a result."""
        with pytest.raises(SystemExit):
            confirm_produced("sp", {"sp_energy": None})


class TestItPassesRealResults:
    def test_an_energy_is_enough(self):
        confirm_produced("sp", {"sp_energy": -5076.869006116424})

    def test_any_one_of_the_keys_is_enough(self):
        """An MD-only qmmm run has no optimised structure, and is still a run."""
        confirm_produced("qmmm", {"trajfile": "/scratch/QM_MM.dcd"})

    def test_a_zero_energy_is_not_treated_as_missing(self):
        """0.0 is falsy and is a perfectly good relative energy."""
        confirm_produced("ts", {"ts_energy": 0.0})

    def test_the_asph_record_passes(self):
        confirm_produced("qmmm", {"qm_level": "GFN2-xTB", "converged": True,
                                  "opt_energy": -447.44914996398757,
                                  "optimized_pdb": "/scratch/QM_MM_optimized.pdb"})


class TestWhatIsAndIsNotChecked:
    def test_an_unlisted_stage_is_not_checked(self):
        """umbrella's three entry points share no result key; see STAGE_PRODUCTS."""
        confirm_produced("umbrella", {"anything": 1})
        confirm_produced("umbrella", {})

    def test_umbrella_stays_unlisted(self):
        """If someone lists it, they have to decide which of its three shapes to
        demand - this test is here to make that a deliberate change."""
        assert "umbrella" not in STAGE_PRODUCTS

    def test_a_non_dict_result_is_not_checked(self):
        confirm_produced("sp", None)
        confirm_produced("sp", "done")

    def test_every_listed_stage_is_a_real_stage_module(self):
        import importlib.util
        for stage in STAGE_PRODUCTS:
            assert importlib.util.find_spec(f"mcube.{stage}") is not None, stage


class TestAMinimisationOnlyMdRunIsNotAFailure:
    """D411. Job 34722111 ran `dmmin` - `skip_npt` and `skip_nvt` both true, which
    is how a clash is relaxed before anything is equilibrated - did its whole job
    in 10.9 minutes, wrote a complete results record, printed `[DONE] Workflow
    complete`, and was recorded FAILED, because neither `lastframe` nor
    `trajfile` can exist when both production phases are skipped.

    A guard that refuses a good run is how a guard gets deleted, which is the
    same damage as one that passes a bad run. `minimized` and `gentle` are
    admissible as products only because `md.py` sets each inside the branch that
    earns it; the D153 case above is what would break if either were set
    unconditionally, and the first test here is what pins that.
    """

    def test_the_dmmin_record_verbatim(self):
        """Every key job 34722111's own [ERROR] line listed."""
        confirm_produced("md", {
            "coordination_beyond_bond_length": [["C:1:O2x", 2.86], ["C:2:O01", 2.65]],
            "coordination_end": [{"metal": "B:1:ZN", "donor": "A:149:NE2"}],
            "coordination_restraints": [["B:1:ZN", "A:149:NE2", 2.1, 500.0]],
            "coordination_source": "redetected on .../finalsystem.pdb",
            "coordination_start": [{"metal": "B:1:ZN", "donor": "A:149:NE2"}],
            "forcefields": ["amber14/protein.ff14SB.xml"],
            "gentle": "/s/md_dmmin_results/warmup_MD_cycle2_lastframe.pdb",
            "metal_parameters": "iod",
            "minimized": "/s/md_dmmin_results/frag-minimized.pdb",
            "restraints": [],
        })

    def test_a_minimisation_alone_is_a_product(self):
        """What the same section produces once `gentle: false` is stated."""
        confirm_produced("md", {"minimized": "/s/frag-minimized.pdb"})

    def test_a_warm_up_alone_is_a_product(self):
        confirm_produced("md", {"gentle": "/s/warmup_MD_cycle2_lastframe.pdb"})

    def test_an_md_that_built_a_system_and_stopped_still_fails(self):
        """The direction that must not loosen: these keys are all written before
        the minimisation, so a run that reached neither phase has none of the
        four products and is still a non-zero exit."""
        with pytest.raises(SystemExit) as exc:
            confirm_produced("md", {
                "coordination_source": "redetected on .../finalsystem.pdb",
                "coordination_start": [{"metal": "B:1:ZN", "donor": "A:149:NE2"}],
                "coordination_restraints": [["B:1:ZN", "A:149:NE2", 2.1, 500.0]],
                "forcefields": ["amber14/protein.ff14SB.xml"],
                "metal_parameters": "iod",
                "restraints": [],
            })
        assert "computed nothing" in str(exc.value)

    def test_a_none_product_does_not_count(self):
        with pytest.raises(SystemExit):
            confirm_produced("md", {"minimized": None, "gentle": None})
