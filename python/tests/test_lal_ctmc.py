"""Composition support through the public SolverCTMC API."""
import numpy as np
import pytest
from scipy.linalg import expm

from line_solver import SolverAG, SolverCTMC
from line_solver.api.io.errors import LineUnsupportedError
from line_solver.lal import Agent, Composition

import lal_test_agents as lta


def model():
    a = Agent('A', states=['off', 'on'], initial='off')
    a.active('off', 'start', rate=2, target='on')
    a.active('on', 'stop', rate=3, target='off')
    a.active('on', 'tick', rate=4, target='on')
    return Composition(a), a


def test_composition_exact_ctmc_matches_ag_and_preserves_events():
    composition, _ = model()
    solver = SolverCTMC(composition)
    assert SolverCTMC.supports(composition)
    q, events = solver.getGenerator()
    assert solver.getEventLabels() == ('A.start', 'A.stop', 'A.tick')
    np.testing.assert_allclose(q, [[-2, 2], [3, -3]])
    np.testing.assert_allclose(events[2], [[0, 0], [0, 4]])
    np.testing.assert_allclose(solver.getProbSys(), [.6, .4])
    np.testing.assert_allclose(solver.getProbSys(), SolverAG(composition).getAGResult().probabilities)
    assert solver.getActTable().set_index('Action').loc['A.tick', 'Throughput'] == pytest.approx(1.6)
    assert solver.getAvgTable().attrs['exact']
    space, local = solver.getStateSpace()
    assert space.tolist() == [['off'], ['on']] and local[0].tolist() == space.tolist()
    np.testing.assert_allclose(solver.getTranProbSys(.7), np.array([1., 0.]) @ expm(q * .7))


def test_reducible_initial_distribution_and_mutation():
    a = lta.from_generator('A', [[-4, 1, 3], [0, 0, 0], [0, 0, 0]], initial=[.5, .5, 0])
    composition = Composition(a)
    solver = SolverCTMC(composition)
    np.testing.assert_allclose(solver.getProbSys(), [0, .625, .375])
    a.active('state_1', 'tick', rate=2, target='state_1')
    assert solver.getActTable().set_index('Action').loc['A.tick', 'Throughput'] == pytest.approx(1.25)
    assert 'A.tick' in solver.getEventLabels()
    solver.reset()
    np.testing.assert_allclose(solver.getProbSys(), [0, .625, .375])


def test_unsupported_methods_and_queue_metrics_are_refused():
    composition, _ = model()
    solver = SolverCTMC(composition, method='qrf')
    assert not solver.supports_model_method('qrf')[0]
    with pytest.raises(LineUnsupportedError, match='restricted MDD'):
        solver.getProbSys()
    solver = SolverCTMC(composition)
    with pytest.raises(LineUnsupportedError, match='use getStateSpace and getProbSys'):
        solver.getSteadyState()
    with pytest.raises(LineUnsupportedError, match='queueing-network'):
        solver.getAvg()
    with pytest.raises(LineUnsupportedError, match='queueing-network'):
        solver.getAvgQLen()
    with pytest.raises(LineUnsupportedError, match='timespan'):
        SolverCTMC(composition, timespan=[0, 1]).getProbSys()


def test_truncation_metadata_is_preserved():
    composition, _ = model()
    composition.source_truncated = True
    solver = SolverCTMC(composition)
    table = solver.getAvgTable()
    assert table.attrs['truncated'] and not table.attrs['exact']


def test_action_table_aliases_across_solvers():
    from line_solver import SolverSSA
    composition, _ = model()
    for solver in (SolverCTMC(composition), SolverAG(composition),
                   SolverSSA(composition, events=1000, seed=7)):
        expected = solver.getActTable()
        for name in ('getActT', 'actT', 'get_act_table', 'act_table', 'GetActTable', 'getActionTable'):
            assert getattr(solver, name)().equals(expected)


def test_minimum_active_synchronization_and_file_equivalence():
    a = Agent('A', states=['a', 'b', 'c'], initial='a')
    a.active('a', 'send', rate=1, target='b').active('a', 'send', rate=3, target='c')
    b = Agent('B', states=['x', 'y', 'z'], initial='x')
    b.active('x', 'send', rate=2, target='y').active('x', 'send', rate=4, target='z')
    c = Agent('C', states=['idle', 'full'], initial='idle').passive('idle', 'receive', target='full')
    composition = Composition(a, b, c).synchronize_min(a.action('send'), b.action('send'),
                                                       passives=[c.action('receive')])
    compiled = composition.get_struct()
    row = compiled.events['A.send'][compiled.initial]
    assert row.sum() == pytest.approx(4)
    for state, rate in [(('b', 'y', 'full'), 1 / 3), (('b', 'z', 'full'), 2 / 3),
                        (('c', 'y', 'full'), 1), (('c', 'z', 'full'), 2)]:
        assert row[compiled.states.index(state)] == pytest.approx(rate)
    assert compiled.events['A.send'][compiled.states.index(('a', 'x', 'full'))].sum() == 0
    assert compiled.events['A.send'][compiled.states.index(('a', 'y', 'idle'))].sum() == 0
    assert 'B.send' not in compiled.events
    parsed = Composition.from_string('''
        agent A { state a,b,c; initial a; a: (send, rate=1) -> b; a: (send, rate=3) -> c; }
        agent B { state x,y,z; initial x; x: (send, rate=2) -> y; x: (send, rate=4) -> z; }
        agent C { state idle,full; initial idle; idle: (receive, passive) -> full; }
        system { synchronize_min A.send, B.send -> C.receive; }
    ''').get_struct()
    np.testing.assert_allclose(compiled.generator, parsed.generator)
    np.testing.assert_allclose(compiled.events['A.send'], parsed.events['A.send'])
    result = SolverCTMC(composition)
    q, filters = result.getGenerator()
    assert result.getEventLabels() == ('A.send',)
    assert q.shape == (5, 5) and filters[0][0].sum() == pytest.approx(4)
    with pytest.raises(LineUnsupportedError, match='minimum'):
        SolverAG(composition, method='inaprc').getAGResult()
    with pytest.raises(LineUnsupportedError, match='minimum'):
        SolverCTMC(composition, method='mdd').getAvgTable()


def test_mdd_composition_marginals_match_exact_small_model():
    a = Agent('A', states=['off', 'on'], initial='off')
    a.active('off', 'start', rate=2, target='on').passive('on', 'reset', target='off')
    b = Agent('B', states=['idle', 'busy'], initial='idle')
    b.passive('idle', 'start', target='busy').active('busy', 'finish', rate=3, target='idle')
    composition = Composition(a, b)
    composition.synchronize(a.action('start'), b.action('start'))
    composition.synchronize(b.action('finish'), a.action('reset'))
    exact = SolverCTMC(composition).getAvgTable()
    solver = SolverCTMC(composition, method='mdd')
    assert solver.supports_model_method('mdd')[0]
    actual = solver.getAvgTable()
    np.testing.assert_allclose(actual['Probability'], exact['Probability'])
    assert actual.attrs['method'] == 'mdd'
    with pytest.raises(LineUnsupportedError, match='generator'):
        solver.getGenerator()
    with pytest.raises(LineUnsupportedError, match='throughputs'):
        solver.getActTable()
    solver.options.method = 'default'
    np.testing.assert_allclose(solver.getProbSys(), [.6, .4])


def test_mdd_refuses_reducible_compositions():
    reducible = Agent('A', states=['start', 'end'], initial='start').active('start', 'go', rate=1, target='end')
    with pytest.raises(LineUnsupportedError, match='irreducible'):
        SolverCTMC(Composition(reducible), method='mdd').getAvgTable()


def test_minimum_mmap_shared_phase_events():
    a = lta.mmap('A', [[-4, 1], [2, -6]], {'mark': [[3, 0], [0, 4]]})
    b = lta.mmap('B', [[-4, 2], [1, -4]], {'mark': [[2, 0], [0, 3]]})
    model = Composition(a, b).synchronize_min(a.action('mark'), b.action('mark'))
    compiled = model.get_struct()
    np.testing.assert_allclose(np.diag(compiled.events['A.mark']), [2, 3, 2, 3])
    np.testing.assert_allclose(compiled.generator,
                               [[-3, 2, 1, 0], [1, -2, 0, 1],
                                [2, 0, -4, 2], [0, 2, 1, -3]])


def test_minimum_mmap_event_changes_both_phases_atomically():
    a = lta.mmap('A', [[-4, 1], [2, -6]], {'mark': [[0, 3], [4, 0]]})
    b = lta.mmap('B', [[-4, 2], [1, -4]], {'mark': [[0, 2], [3, 0]]})
    compiled = Composition(a, b).synchronize_min(a.action('mark'), b.action('mark')).get_struct()
    expected = np.zeros((4, 4))
    expected[0, 3], expected[1, 2], expected[2, 1], expected[3, 0] = 2, 3, 2, 3
    np.testing.assert_allclose(compiled.events['A.mark'], expected)


def test_default_falls_back_to_mdd_after_explicit_state_limit(monkeypatch):
    import line_solver.lal.ctmc as backend
    def exceed(*args, **kwargs):
        raise LineUnsupportedError('test state limit', error_id='LINE:unsupported:StateSpace')
    monkeypatch.setattr(backend, 'solve_composition', exceed)
    composition, _ = model()
    table = SolverCTMC(composition).getAvgTable()
    assert table.attrs['method'] == 'mdd'
    assert table.attrs['fallback_reason'] == 'test state limit'
    np.testing.assert_allclose(table['Probability'], [.6, .4])
    with pytest.raises(LineUnsupportedError, match='test state limit'):
        SolverCTMC(composition, method='exact').getAvgTable()
