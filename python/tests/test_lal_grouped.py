"""Grouped AG retains local correlations and reports its approximations."""
import numpy as np
import pytest

from examples.advanced.lal.ag_solver_comparison import blocking, minimum
from line_solver import SolverAG, SolverCTMC
from line_solver.api.io.errors import LineUnsupportedError
from line_solver.lal import Agent, Composition


def test_grouped_handshake_matches_exact_and_preserves_initial_class():
    model = blocking()
    solver = SolverAG(model, method='grouped', groups=[['Producer', 'Server']], tol=1e-10)
    exact = SolverCTMC(model)
    np.testing.assert_allclose(solver.getAvgTable()['Probability'], exact.getAvgTable()['Probability'])
    np.testing.assert_allclose(solver.getActTable()['Throughput'], exact.getActTable()['Throughput'])
    assert solver.getAGResult().exact
    assert solver.getAGDiagnostics()['group_states'] == [2]
    assert solver.getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']['max_probability_error'] < 1e-12


def test_singleton_groups_reproduce_meanfield_blocking_approximation():
    model = blocking()
    grouped = SolverAG(model, method='grouped', groups=[['Producer'], ['Server']], tol=1e-10)
    meanfield = SolverAG(model, method='meanfield', tol=1e-10)
    np.testing.assert_allclose(grouped.getAvgTable()['Probability'], meanfield.getAvgTable()['Probability'])
    np.testing.assert_allclose(grouped.getActTable()['Throughput'], meanfield.getActTable()['Throughput'])
    assert not grouped.getAGResult().exact


def test_correlated_group_with_independent_agent():
    base = blocking()
    tick = Agent('Tick', states=['a', 'b'], initial='a')
    tick.active('a', 'flip', rate=1, target='b').active('b', 'flip', rate=1, target='a')
    original = base._agents
    model = Composition(*original, tick)
    model.synchronize(original[0].action('send'), original[1].action('receive'))
    model.synchronize(original[1].action('complete'), original[0].action('done'))
    grouped = SolverAG(model, method='grouped', groups=[['Producer', 'Server']], tol=1e-10)
    exact = SolverCTMC(model)
    np.testing.assert_allclose(grouped.getAvgTable()['Probability'], exact.getAvgTable()['Probability'], atol=1e-9)
    np.testing.assert_allclose(grouped.getActTable()['Throughput'], exact.getActTable()['Throughput'], atol=1e-9)
    assert grouped.getAGDiagnostics()['group_states'] == [2, 2]
    assert not grouped.getAGResult().exact  # no certificate of independence
    assert grouped.getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']['max_probability_error'] < 1e-9


def test_minimum_event_with_all_suppliers_in_group():
    base = minimum()
    tick = Agent('Tick', states=['a', 'b'], initial='a')
    tick.active('a', 'flip', rate=1, target='b').active('b', 'flip', rate=1, target='a')
    a, b = base._agents
    model = Composition(a, b, tick).synchronize_min(a.action('mark'), b.action('mark'))
    solver = SolverAG(model, method='grouped', groups=[['A', 'B']], tol=1e-10)
    np.testing.assert_allclose(solver.getAvgTable()['Probability'], SolverCTMC(model).getAvgTable()['Probability'], atol=1e-9)
    np.testing.assert_allclose(solver.getActTable()['Throughput'], SolverCTMC(model).getActTable()['Throughput'], atol=1e-9)


def test_grouped_minimum_across_group_boundary():
    base = minimum()
    a, b = base._agents
    c = Agent('C', states=['x', 'y'], initial='x')
    c.active('x', 'local', rate=1, target='y').active('y', 'local', rate=1, target='x')
    c.passive('x', 'receive', target='y').passive('y', 'receive', target='x')
    model = Composition(a, b, c).synchronize_min(a.action('mark'), b.action('mark'),
                                                   passives=[c.action('receive')])
    solver = SolverAG(model, method='grouped', groups=[['A', 'B']], tol=1e-10)
    actual = solver.getActTable().set_index('Action')
    expected = SolverCTMC(model).getActTable().set_index('Action')
    assert actual.loc['A.mark', 'Throughput'] == pytest.approx(expected.loc['A.mark', 'Throughput'], abs=1e-9)


def test_grouped_singletons_match_meanfield_minimum():
    model = minimum()
    grouped = SolverAG(model, method='grouped', groups=[['A'], ['B']], tol=1e-10)
    meanfield = SolverAG(model, method='meanfield', tol=1e-10)
    np.testing.assert_allclose(grouped.getAvgTable()['Probability'], meanfield.getAvgTable()['Probability'], atol=1e-10)
    np.testing.assert_allclose(grouped.getActTable()['Throughput'], meanfield.getActTable()['Throughput'], atol=1e-10)


def test_invalid_groups_and_state_limit_are_refused():
    model = blocking()
    with pytest.raises(LineUnsupportedError, match='only one group'):
        SolverAG(model, method='grouped', groups=[['Producer'], ['Producer']]).getAvgTable()
    with pytest.raises(LineUnsupportedError, match='unknown agent'):
        SolverAG(model, method='grouped', groups=[['missing']]).getAvgTable()
    with pytest.raises(LineUnsupportedError, match='state space'):
        SolverAG(model, method='grouped', groups=[['Producer', 'Server']], group_max_states=1).getAvgTable()
