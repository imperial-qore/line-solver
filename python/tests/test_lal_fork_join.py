"""Finite LAL fork/join compared with LINE's tag-augmented CTMC."""
import numpy as np
import pytest

from examples.advanced.lal.fork_join import fork_join
from examples.basic.forkJoin.fj_tiny_closed import fj_tiny_closed
from line_solver import SolverAG, SolverCTMC


def test_one_job_fork_join_matches_line_generator_and_throughput():
    line = SolverCTMC(fj_tiny_closed())
    q, _ = line.getGenerator()
    _, blocks = line.getStateSpace()
    # The two branch state blocks contain one job precisely while busy;
    # the join holds a completed sibling until its other branch finishes.
    state_map = {
        (0, 0): ('delay', 'idle', 'idle'),
        (1, 1): ('both', 'busy', 'busy'),
        (1, 0): ('wait1', 'busy', 'idle'),
        (0, 1): ('wait2', 'idle', 'busy'),
    }
    model = fork_join()
    compiled = model.get_struct()
    ordered = [state_map[(int(sum(b1)), int(sum(b2)))] for b1, b2 in zip(blocks[1], blocks[2])]
    indices = [compiled.states.index(state) for state in ordered]
    np.testing.assert_allclose(compiled.generator[np.ix_(indices, indices)], q)

    result = SolverAG(model).getAGResult()
    probability = [result.probabilities[result.states.index(state)] for state in ordered]
    np.testing.assert_allclose(probability, np.asarray(line.getSteadyState()).ravel())
    actions = result.action_table.set_index('Action')['Throughput']
    expected = 1 / (1 + 1 / 2 + 1 / 3 - 1 / 5)
    for label in ('Coordinator.fork', 'Branch1.finish', 'Branch2.finish'):
        assert actions[label] == pytest.approx(expected)


def test_fork_requires_both_branch_reactions():
    model = fork_join()
    compiled = model.get_struct()
    # An occupied branch blocks the atomic fork: no partial branch start.
    inconsistent = compiled.states.index(('delay', 'busy', 'idle'))
    assert compiled.events['Coordinator.fork'][inconsistent].sum() == 0
