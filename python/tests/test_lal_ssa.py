"""LAL Gillespie and next-reaction solvers share CTMC event semantics."""
import numpy as np
import pytest

from line_solver import SolverCTMC, SolverSSA
from line_solver.api.io.errors import LineUnsupportedError
from line_solver.lal import Agent, Composition

import lal_test_agents as lta


def make_model():
    a = Agent('A', states=['off', 'on'], initial='off')
    a.active('off', 'start', rate=2, target='on')
    a.active('on', 'stop', rate=3, target='off')
    a.active('on', 'tick', rate=4, target='on')
    return Composition(a), a


@pytest.mark.parametrize('method', ['serial', 'nrm'])
def test_stationary_and_self_event_throughputs_against_ctmc(method):
    model, _ = make_model()
    exact = SolverCTMC(model)
    solver = SolverSSA(model, method=method, events=50000, seed=41, warmupfrac=.1)
    assert solver.supports_model_method(method)[0]
    assert SolverSSA.supports(model)
    states = solver.getAvgTable()
    np.testing.assert_allclose(states['Probability'], exact.getAvgTable()['Probability'], atol=.015)
    np.testing.assert_allclose(solver.getActTable()['Throughput'], exact.getActTable()['Throughput'], atol=.06)
    assert states.attrs['method'] == ('nrm' if method == 'nrm' else 'ssa')
    assert states.attrs['events'] == 45000 and states.attrs['statistical']
    clone = SolverSSA(model, method=method, events=50000, seed=41, warmupfrac=.1)
    np.testing.assert_array_equal(states['Probability'], clone.getAvgTable()['Probability'])


@pytest.mark.parametrize('method', ['serial', 'nrm'])
def test_minimum_synchronization_atomic_and_marked(method):
    a = lta.mmap('A', [[-4, 1], [2, -6]], {'mark': [[0, 3], [4, 0]]})
    b = lta.mmap('B', [[-4, 2], [1, -4]], {'mark': [[0, 2], [3, 0]]})
    model = Composition(a, b).synchronize_min(a.action('mark'), b.action('mark'))
    exact = SolverCTMC(model)
    solver = SolverSSA(model, method=method, samples=60000, seed=99)
    np.testing.assert_allclose(solver.getAvgTable()['Probability'], exact.getAvgTable()['Probability'], atol=.02)
    np.testing.assert_allclose(solver.getActTable()['Throughput'], exact.getActTable()['Throughput'], atol=.08)


@pytest.mark.parametrize('method', ['serial', 'nrm'])
def test_absorption_and_mutation(method):
    a = Agent('A', states=['start', 'end'], initial='start').active('start', 'go', rate=1, target='end')
    model = Composition(a)
    solver = SolverSSA(model, method=method, samples=100, seed=2)
    table = solver.getAvgTable()
    np.testing.assert_allclose(table['Probability'], [0, 1])
    assert table.attrs['absorbed']
    a.active('end', 'back', rate=1, target='start')
    assert not solver.getAvgTable().attrs['absorbed']


def test_unsupported_options_and_methods_are_refused():
    model, _ = make_model()
    with pytest.raises(LineUnsupportedError, match='serial SSA and NRM'):
        SolverSSA(model, method='tstep').getAvgTable()
    with pytest.raises(LineUnsupportedError, match='finite timespan'):
        SolverSSA(model, timespan=(0, 10)).getAvgTable()
    with pytest.raises(LineUnsupportedError, match='queueing-network'):
        SolverSSA(model).getAvg()


@pytest.mark.parametrize('method', ['serial', 'nrm'])
def test_atomic_fork_join_against_exact(method):
    from examples.advanced.lal.fork_join import fork_join
    model = fork_join()
    expected = SolverCTMC(model)
    actual = SolverSSA(model, method=method, samples=40000, seed=11)
    np.testing.assert_allclose(actual.getAvgTable()['Probability'], expected.getAvgTable()['Probability'], atol=.02)
    np.testing.assert_allclose(actual.getActTable()['Throughput'], expected.getActTable()['Throughput'], atol=.04)


@pytest.mark.parametrize('method', ['serial', 'nrm'])
def test_events_reading_disjoint_agents_keep_other_agents_state(method):
    # NRM refreshes an event only when an agent it reads changes; a firing of
    # an unrefreshed event must not restore stale states of the other agents.
    a = Agent('A', states=['p', 'q'], initial='p')
    a.active('p', 'x', rate=1, target='q')
    a.active('q', 'y', rate=1, target='p')
    b = Agent('B', states=['u', 'v'], initial='u')
    b.active('u', 's', rate=5, target='v')
    b.active('v', 't', rate=1, target='u')
    src = lta.mmap('S', [[-3, 1], [0.5, -2.5]], {'a': [[2, 0], [0, 1]], 'b': [[0, 0], [1, 0]]})
    q = lta.queue('Q', capacity=3, service_rate=4, arrivals=['arrive'])
    model = Composition(a, b, src, q).synchronize(src.action('a'), q.action('arrive'))
    exact = SolverCTMC(model)
    solver = SolverSSA(model, method=method, events=200000, seed=7)
    np.testing.assert_allclose(solver.getAvgTable()['Probability'], exact.getAvgTable()['Probability'], atol=.015)
    acts = solver.getActTable().set_index('Action')['Throughput']
    np.testing.assert_allclose(acts, exact.getActTable().set_index('Action')['Throughput'], rtol=.03)
    # Flow balance through the finite queue.
    assert abs(acts['S.a'] - acts['Q.departure']) / acts['S.a'] < .01


@pytest.mark.parametrize('getter,args', [('getProb', ()), ('getProb', (0,)), ('getProbAggr', (0,)),
                                         ('getProbSys', ()), ('getProbSysAggr', ())])
def test_state_probability_getters_are_refused_for_a_composition(getter, args):
    # a LAL composition has no LINE stations or setState target: getProb and
    # getProbAggr failed with an AttributeError, getProbSys/getProbSysAggr
    # answered a number for a state nobody set; refused as SolverCTMC does
    model, _ = make_model()
    with pytest.raises(LineUnsupportedError, match='network-specific state mappings') as info:
        getattr(SolverSSA(model, samples=200, seed=1), getter)(*args)
    assert info.value.identifier == 'LINE:unsupported:Metric'


@pytest.mark.parametrize('getter,args', [('sample', (0,)), ('sampleAggr', (0,)),
                                         ('sampleSys', ()), ('sampleSysAggr', ())])
def test_sample_path_getters_are_refused_for_a_composition(getter, args):
    model, _ = make_model()
    with pytest.raises(LineUnsupportedError, match='sample paths are not yet exposed') as info:
        getattr(SolverSSA(model, samples=200, seed=1, lang='cpp'), getter)(*args)
    assert info.value.identifier == 'LINE:unsupported:Analysis'


@pytest.mark.parametrize('getter', ['getTranAvg', 'getAvgChain', 'getAvgNode', 'getConfidenceIntervals',
                                    'get_tran_avg', 'get_avg_chain', 'get_avg_node', 'get_confidence_intervals',
                                    'GetTranAvg', 'GetAvgChain', 'GetAvgNode'])
def test_network_only_getters_are_refused_for_a_composition(getter):
    # these read chains, nodes or transient station metrics of a LINE Network;
    # on a composition they failed with an AttributeError
    model, _ = make_model()
    with pytest.raises(LineUnsupportedError, match='requires a LINE Network model') as info:
        getattr(SolverSSA(model, samples=200, seed=1), getter)()
    assert info.value.identifier == 'LINE:unsupported:Language'


@pytest.mark.parametrize('method', ['serial', 'nrm'])
def test_simulated_time_and_sample_count_of_a_composition(method):
    # the measurement window of the LAL run: events fired after the warmup
    # discard, and the simulated time they took. In make_model the stationary
    # law is (off, on) = (3/5, 2/5) and the total event rate 2 in off and
    # 3 + 4 = 7 in on, so an event takes 1 / (3/5*2 + 2/5*7) = 1/4 on average.
    model, _ = make_model()
    solver = SolverSSA(model, method=method, events=50000, seed=41, warmupfrac=.1)
    count, horizon = solver.getSampleCount(), solver.getTotalSimulatedTime()
    attrs = solver.getAvgTable().attrs
    assert isinstance(count, int) and count == 45000 == attrs['events']
    assert horizon == attrs['duration']
    assert horizon == pytest.approx(45000 / 4.0, rel=.03)
    assert solver.get_sample_count() == count and solver.get_total_simulated_time() == horizon
    # the throughputs are the event counts over that horizon
    acts = solver.getActTable().set_index('Action')['Throughput']
    assert acts.sum() * horizon == pytest.approx(count, rel=1e-9)


@pytest.mark.parametrize('method', ['serial', 'nrm'])
def test_simulated_time_and_sample_count_of_an_absorbed_composition(method):
    # one event reaches the absorbing state; the tables report its limiting
    # occupation, over an infinite horizon
    a = Agent('A', states=['start', 'end'], initial='start').active('start', 'go', rate=1, target='end')
    solver = SolverSSA(Composition(a), method=method, samples=100, seed=2)
    assert solver.getSampleCount() == 1
    assert np.isinf(solver.getTotalSimulatedTime())
    # a mutation is seen by both getters, as by the tables
    a.active('end', 'back', rate=1, target='start')
    assert solver.getSampleCount() == 100
    assert np.isfinite(solver.getTotalSimulatedTime())
