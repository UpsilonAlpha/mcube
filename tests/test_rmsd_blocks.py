"""The convergence numbers have one definition:
pytest tests/test_rmsd_blocks.py

`mcube convergence` has always been able to say whether a run settled, but only
if someone ran it by hand before building on the frame - which is how a frame
with a 0.20 A spread over its last four deciles came within one submission of
feeding a QM/MM optimisation. `md` now records the same numbers, so a later
section can `require` them. These are the shared helpers, so the recorded value
and the printed table cannot drift apart.

`decile_summary` itself needs mdtraj and a trajectory; the block arithmetic does
not, and the arithmetic is what both callers share.
"""

import pytest

from mcube.convergence import rmsd_blocks, spread_last


class TestBlocks:

    def test_ten_blocks_from_a_round_trajectory(self):
        blocks = rmsd_blocks(list(range(100)), 100)
        assert len(blocks) == 10
        assert blocks[0] == pytest.approx(4.5)
        assert blocks[-1] == pytest.approx(94.5)

    def test_a_trajectory_shorter_than_the_block_count(self):
        # Three frames cannot give ten deciles, and asking for them must not
        # divide by zero or silently return nothing.
        blocks = rmsd_blocks([1.0, 2.0, 3.0], 3)
        assert blocks == [1.0, 2.0, 3.0]

    def test_a_single_frame(self):
        assert rmsd_blocks([2.5], 1) == [2.5]

    def test_no_frames_gives_no_blocks(self):
        assert rmsd_blocks([], 0) == []


class TestSpread:
    """The scale is the point: 0.03 settled, 0.20 still climbing."""

    def test_a_settled_run(self):
        assert spread_last([1.41, 1.38, 1.38, 1.40]) == pytest.approx(0.03)

    def test_a_run_still_climbing(self):
        assert spread_last([0.85, 1.26, 1.31, 1.40, 1.33, 1.44,
                            1.36, 1.42, 1.56, 1.50]) == pytest.approx(0.20)

    def test_it_reads_the_END_of_the_run_not_the_whole_of_it(self):
        # A run that moved a long way and then stopped moving is converged; a
        # spread over all ten blocks would call it the opposite.
        climbed_then_settled = [0.1, 0.5, 0.9, 1.2, 1.3, 1.38, 1.40, 1.39, 1.40, 1.41]
        assert spread_last(climbed_then_settled) == pytest.approx(0.02, abs=0.005)

    def test_fewer_blocks_than_the_window_uses_what_there_is(self):
        assert spread_last([1.0, 1.5]) == pytest.approx(0.5)

    def test_no_blocks_gives_none(self):
        assert spread_last([]) is None
