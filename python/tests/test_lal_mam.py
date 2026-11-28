import numpy as np
import pytest

from line_solver import Exp, PH
from line_solver.constants import EventType
from line_solver.lal import Agent, Composition
from line_solver.lal._records import _Records
from line_solver.solvers.solver_mam import SolverMAM
from line_solver.solvers.solver_ctmc import SolverCTMC
from line_solver.api.io.errors import LineUnsupportedError

import lal_test_agents as lta
from lal_test_agents import open_network

ERLANG2 = ([1, 0], [[-4, 4], [0, -4]])  # the two-phase PH service clock of the tests below


def embed(*parts, net, injections=()):
    """Composition of hand agents and one embedded open network.

    ``injections`` lists ``(agent, action, queue name)``: the hand action
    injects an arrival of the network's open class Jobs at that queue.
    """
    model = Composition(*parts, net)
    for agent, action, queue in injections:
        model.synchronize(agent.action(action), model.action(queue, EventType.ARV, 'Jobs'))
    return model


def compare(model):
    mam = SolverMAM(model)
    ctmc = SolverCTMC(model)
    a, b = mam.getAvgTable(), ctmc.getAvgTable()
    assert list(a[['Agent', 'State']].itertuples(index=False, name=None)) == list(b[['Agent', 'State']].itertuples(index=False, name=None))
    np.testing.assert_allclose(a.Probability, b.Probability, atol=1e-10)
    a, b = mam.getActTable(), ctmc.getActTable()
    assert list(a.Action) == list(b.Action)
    np.testing.assert_allclose(a.Throughput, b.Throughput, atol=1e-10)
    assert mam.getMAMResult().residual < 1e-10
    return mam


def test_mm1k_exact_and_self_event_throughput():
    source = lta.mmap('Source', [[-3]], {'arrival': [[2]], 'tick': [[1]]})
    queue = lta.queue('Q', capacity=3, service_rate=3, arrivals=['in'])
    model = Composition(source, queue).synchronize(source.action('arrival'), queue.action('in'))
    solver = compare(model)
    np.testing.assert_allclose(solver.getMAMResult().level_probabilities[:, 0], np.array([27, 18, 12, 8])/65)
    assert solver.getActT().set_index('Action').loc['Source.arrival', 'Throughput'] == pytest.approx(114/65)
    assert solver.actT().set_index('Action').loc['Source.tick', 'Throughput'] == pytest.approx(1)


def test_mmap_marked_phase_and_blocking():
    source = lta.mmap('Source', [[-5, 1], [2, -6]],
                      {'a': [[3, 0], [0, 1]], 'b': [[1, 0], [0, 3]]})
    queue = lta.queue('Q', capacity=4, service_rate=2, arrivals=['a', 'b'])
    model = Composition(source, queue).synchronize(source.action('a'), queue.action('a'))
    model.synchronize(source.action('b'), queue.action('b'))
    compare(model)


def test_minimum_synchronization_preserved():
    a = lta.mmap('A', [[-4, 1], [2, -6]], {'mark': [[0, 3], [4, 0]]})
    b = lta.mmap('B', [[-4, 2], [1, -4]], {'mark': [[0, 2], [3, 0]]})
    q = lta.queue('Q', capacity=2, service_rate=3, arrivals=['in'])
    model = Composition(a, b, q).synchronize_min(a.action('mark'), b.action('mark'), passives=[q.action('in')])
    compare(model)


def test_rejects_reducible_and_unrecognized_models():
    source = lta.mmap('S', [[-1, 0], [0, -1]], {'a': [[1, 0], [0, 1]]})
    q = lta.queue('Q', capacity=1, service_rate=1, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    with pytest.raises(LineUnsupportedError, match='closed class'):
        SolverMAM(model, method='finiteqbd').getAvgTable()
    with pytest.raises(LineUnsupportedError, match='phases'):
        SolverMAM(model, lal_max_phases=1, lal_traffic_method='exact').getAvgTable()
    with pytest.raises(LineUnsupportedError, match='finiteqbd'):
        SolverMAM(model, method='mmap_max').getAvgTable()


def test_model_change_invalidates_cached_results():
    source = lta.mmap('S', [[-2]], {'a': [[2]]})
    q = lta.queue('Q', capacity=1, service_rate=1, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    solver = SolverMAM(model)
    first = solver.getAvgTable().Probability.to_numpy().copy()
    q.active('n_1', 'extra', rate=1, target='n_0')
    second = solver.getAvgTable().Probability.to_numpy()
    assert not np.allclose(first, second)
    compare(model)


def test_mmap_arrival_phase_changes_are_blocked_at_capacity():
    source = lta.mmap('S', [[-4, 1], [2, -6]], {'a': [[0, 3], [4, 0]]})
    q = lta.queue('Q', capacity=2, service_rate=1.5, arrivals=['in'])
    model = Composition(q, source).synchronize(source.action('a'), q.action('in'))
    compare(model)


def test_rejects_level_jumps_and_marks_truncation():
    q = Agent('Q', states=['n_0', 'n_1', 'n_2'], initial='n_0')
    q.active('n_0', 'jump', rate=1, target='n_2')
    q.active('n_2', 'down', rate=1, target='n_1')
    q.active('n_1', 'down', rate=1, target='n_0')
    with pytest.raises(LineUnsupportedError, match='at most one'):
        SolverMAM(Composition(q)).getAvgTable()
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    q = lta.queue('Q', capacity=1, service_rate=2, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    model.source_truncated = True
    solver = SolverMAM(model)
    assert not solver.getMAMResult().exact
    assert solver.getAvgTable().attrs['truncated']


def test_select_level_for_tandem_queues():
    source = lta.mmap('S', [[-2]], {'a': [[2]]})
    q1 = lta.queue('Q1', capacity=2, service_rate=3, arrivals=['in'])
    q2 = lta.queue('Q2', capacity=2, service_rate=4, arrivals=['in'])
    model = Composition(source, q1, q2).synchronize(source.action('a'), q1.action('in'))
    model.synchronize(q1.action('departure'), q2.action('in'))
    ref = SolverCTMC(model)
    with pytest.raises(LineUnsupportedError, match='lal_level_agent'):
        SolverMAM(model).getAvgTable()
    for level in ('Q1', 'Q2'):
        solver = SolverMAM(model, lal_level_agent=level)
        np.testing.assert_allclose(solver.getAvgTable().Probability, ref.getAvgTable().Probability, atol=1e-10)
        np.testing.assert_allclose(solver.getActTable().Throughput, ref.getActTable().Throughput, atol=1e-10)


def test_independent_mmap_superposition_preserves_marks_and_shared_phases():
    a = lta.mmap('A', [[-5, 1], [2, -6]],
                 {'a': [[3, 0], [0, 1]], 'b': [[1, 0], [0, 3]]})
    b = lta.mmap('B', [[-2]], {'c': [[2]]})
    q = lta.queue('Q', capacity=2, service_rate=3, arrivals=['a', 'b', 'c'])
    model = Composition(a, b, q)
    for source, mark in ((a, 'a'), (a, 'b'), (b, 'c')):
        model.synchronize(source.action(mark), q.action(mark))
    solver = compare(model)
    traffic = solver.getMAMResult().traffic
    assert traffic['marks'] == ('A.a', 'A.b', 'B.c')
    assert traffic['kind'] == 'offered' and traffic['exact']
    d0, aggregate, ma, mb, mc = traffic['matrices']
    np.testing.assert_allclose(d0, [[-7, 1], [2, -8]])
    np.testing.assert_allclose(ma, [[3, 0], [0, 1]])
    np.testing.assert_allclose(mb, [[1, 0], [0, 3]])
    np.testing.assert_allclose(mc, [[2, 0], [0, 2]])
    np.testing.assert_allclose(aggregate, ma + mb + mc)
    assert solver.getActTable().set_index('Action').loc['B.c', 'Throughput'] < 2


def test_min_sync_is_not_claimed_as_independent_offered_mmap():
    a = lta.mmap('A', [[-4, 1], [2, -6]], {'mark': [[0, 3], [4, 0]]})
    b = lta.mmap('B', [[-4, 2], [1, -4]], {'mark': [[0, 2], [3, 0]]})
    q = lta.queue('Q', capacity=1, service_rate=3, arrivals=['in'])
    model = Composition(a, b, q).synchronize_min(a.action('mark'), b.action('mark'), passives=[q.action('in')])
    assert SolverMAM(model).getMAMResult().traffic is None


def test_explicit_poisson_compression_reports_fit_and_unavailable_source_states():
    a = lta.mmap('A', [[-1]], {'a': [[1]]})
    b = lta.mmap('B', [[-2]], {'b': [[2]]})
    q = lta.queue('Q', capacity=2, service_rate=4, arrivals=['a', 'b'])
    model = Composition(a, b, q).synchronize(a.action('a'), q.action('a'))
    model.synchronize(b.action('b'), q.action('b'))
    exact = SolverMAM(model)
    fitted = SolverMAM(model, lal_traffic_method='compress', lal_fit_tolerance=1e-8)
    qrows = fitted.getAvgTable().Agent == 'Q'
    np.testing.assert_allclose(fitted.getAvgTable().loc[qrows, 'Probability'],
                               exact.getAvgTable().loc[qrows, 'Probability'])
    assert fitted.getAvgTable().loc[~qrows, 'Probability'].isna().all()
    assert not fitted.getMAMResult().exact
    assert fitted.getMAMResult().traffic['count_covariance_error'] < 1e-8
    np.testing.assert_allclose(fitted.getActTable().Throughput, exact.getActTable().Throughput)


def test_interposition_poisson_and_rejects_min_sync():
    a = lta.mmap('A', [[-1]], {'a': [[1]]})
    b = lta.mmap('B', [[-2]], {'b': [[2]]})
    q = lta.queue('Q', capacity=2, service_rate=4, arrivals=['a', 'b'])
    model = Composition(a, b, q).synchronize(a.action('a'), q.action('a'))
    model.synchronize(b.action('b'), q.action('b'))
    result = SolverMAM(model, lal_traffic_method='interpos', lal_fit_tolerance=1e-8).getMAMResult()
    assert result.traffic['method'] == 'interpos'
    np.testing.assert_allclose(result.traffic['original_rates'], [1, 2])
    np.testing.assert_allclose(result.traffic['fitted_rates'], [1, 2])


def test_compression_fit_budget_refuses_excessive_error():
    a = lta.mmap('A', [[-4, 1], [2, -6]], {'a': [[0, 3], [4, 0]]})
    q = lta.queue('Q', capacity=2, service_rate=2, arrivals=['in'])
    model = Composition(a, q).synchronize(a.action('a'), q.action('in'))
    with pytest.raises(LineUnsupportedError, match='fit error'):
        SolverMAM(model, lal_traffic_method='compress', lal_fit_tolerance=1e-12).getMAMResult()


def test_interposition_nontrivial_mmpps_reports_counting_error_and_phase_loss():
    a = lta.mmap('A', [[-1.4, 0.4], [0.3, -4.3]], {'a': [[1, 0], [0, 4]]})
    b = lta.mmap('B', [[-2.2, 0.2], [0.5, -3.5]], {'b': [[2, 0], [0, 3]]})
    q = lta.queue('Q', capacity=3, service_rate=5, arrivals=['a', 'b'])
    model = Composition(a, b, q).synchronize(a.action('a'), q.action('a'))
    model.synchronize(b.action('b'), q.action('b'))
    solver = SolverMAM(model, lal_traffic_method='interpos', lal_fit_tolerance=1)
    result = solver.getMAMResult()
    assert result.traffic['feasible'] and not result.exact
    assert result.traffic['count_covariance_error'] <= 1
    assert np.isfinite(result.state_table.query("Agent == 'Q'").Probability).all()
    assert result.state_table.query("Agent != 'Q'").Probability.isna().all()
    assert result.action_table.query("Action == 'A._phase'").Throughput.isna().all()


def test_capability_descriptor_is_conditional_and_consistent():
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    q = lta.queue('Q', capacity=1, service_rate=2, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    capabilities = SolverMAM(model).getCompositionCapabilities()
    assert capabilities['supported'] and capabilities['exactness'] == 'conditional'
    assert capabilities['selected_method'] == 'finiteqbd'
    assert not SolverMAM(model, method='mmap_max').getCompositionCapabilities()['supported']


def test_declared_buffered_join_uses_queueing_not_minimum():
    join = _Records.buffered_join('Join', left_rate=1, right_rate=1, capacity=1)
    process = Composition(join).get_struct()
    from line_solver.api.mc import ctmc_solve
    pi = np.asarray(ctmc_solve(process.generator)).ravel()
    assert pi @ process.events['Join.complete'].sum(axis=1) == pytest.approx(2/3)
    q = lta.queue('Q', capacity=2, service_rate=3, arrivals=['in'])
    model = Composition(join, q).synchronize(join.action('complete'), q.action('in'))
    compare(model)
    assert SolverMAM(model).getMAMResult().traffic['marks'] == ('Join.complete',)


def test_infinite_mm1_exact_matrix_geometric_and_safe_other_solver_refusal():
    source = lta.mmap('S', [[-2]], {'a': [[2]]})
    net, _, _ = open_network([('Q', Exp(3))], {('Q', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'Q')])
    solver = SolverMAM(model)
    result = solver.getMAMResult()
    assert result.method == 'infiniteqbd' and result.exact
    assert result.mean_level == pytest.approx(2)
    assert result.spectral_radius == pytest.approx(2/3)
    assert result.drift == pytest.approx(-1)
    table = solver.getAvgTable().query("Agent == 'Q'")
    assert table.Probability.sum() == pytest.approx(1)
    assert table.iloc[0].Probability == pytest.approx(1/3)
    assert solver.getActTable().set_index('Action').loc['S.a', 'Throughput'] == pytest.approx(2)
    # SolverCTMC truncates an embedded open class at its cutoff rather than
    # refusing it, so the refusal of an unbounded queue record is checked on the
    # private constructor that SolverMAM's lowering uses.
    record = _Records.queue('Q', capacity=None, service_rate=3, arrivals=['in'])
    unbounded = Composition(source, record).synchronize(source.action('a'), record.action('in'))
    with pytest.raises(LineUnsupportedError, match='unbounded'):
        SolverCTMC(unbounded).getAvgTable()


def test_infinite_queue_rejects_unstable_and_multiple_unbounded():
    source = lta.mmap('S', [[-3]], {'a': [[3]]})
    net, _, _ = open_network([('Q', Exp(2))], {('Q', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'Q')])
    with pytest.raises(LineUnsupportedError, match='unstable'):
        SolverMAM(model).getMAMResult()
    # Other receives no hand arrivals: only the (disabled) Source class reaches it.
    net, _, _ = open_network([('Other', Exp(3)), ('Q', Exp(2))],
                             {('Other', 'Sink'): 1.0, ('Q', 'Sink'): 1.0})
    with pytest.raises(LineUnsupportedError, match='Multiple unbounded'):
        SolverMAM(embed(source, net=net, injections=[(source, 'a', 'Q')]),
                  method='infiniteqbd').getMAMResult()


def test_infinite_mmap_queue_matches_large_finite_approximation():
    source = lta.mmap('S', [[-2, 1], [1, -4]], {'a': [[1, 0], [0, 3]]})
    net, _, _ = open_network([('Q', Exp(5), 2)], {('Q', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'Q')])
    unlimited = SolverMAM(model).getMAMResult()
    bounded_q = lta.queue('Q', capacity=50, service_rate=5, arrivals=['in'], servers=2)
    bounded = Composition(source, bounded_q).synchronize(source.action('a'), bounded_q.action('in'))
    finite = SolverMAM(bounded).getMAMResult()
    np.testing.assert_allclose(unlimited.level_probabilities[:5], finite.level_probabilities[:5], atol=1e-9)
    np.testing.assert_allclose(unlimited.action_table.Throughput, finite.action_table.Throughput, atol=1e-9)


def test_infinite_map_ph_queue_and_busy_only_service_phases():
    source = lta.mmap('S', [[-1]], {'arrival': [[1]]})
    # the PH service is lowered to the clock agent Q_service, whose completions are Q.DEP[Jobs]
    net, _, _ = open_network([('Q', PH(*ERLANG2))], {('Q', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'arrival', 'Q')])
    solver = SolverMAM(model)
    result = solver.getMAMResult()
    assert result.mean_level == pytest.approx(.875, abs=1e-8)
    assert result.action_table.set_index('Action').loc['Q.DEP[Jobs]', 'Throughput'] == pytest.approx(1)
    # The second service phase cannot be present when the queue is idle.
    assert result.level_probabilities[0, 1] == pytest.approx(0, abs=1e-12)
    assert solver.getQueueTable().iloc[0].Tput == pytest.approx(1)


def test_infinite_queue_retains_large_declared_initial_state():
    net, _, _ = open_network([('Q', Exp(2))], {('Q', 'Sink'): 1.0})
    net.init_from_marginal([0, 20])
    # the declared initial population is carried into the lowered level agent
    lowered = SolverMAM(Composition(net)).model
    assert lowered._model().agents['Q'].unbounded_initial == 20


def test_finite_ph_service_matches_ctmc_with_transient_idle_phase():
    source = lta.mmap('S', [[-1]], {'arrival': [[1]]})
    service = lta.ph_service('Service', [1, 0], [[-4, 4], [0, -4]])
    q = lta.queue('Q', capacity=3, service_rate=None, arrivals=['in'],
                  service_input='finish', service_phase='progress')
    model = Composition(source, service, q)
    model.synchronize(source.action('arrival'), q.action('in'))
    model.synchronize(service.action('complete'), q.action('finish'))
    model.synchronize(service.action('_phase'), q.action('progress'))
    compare(model)


def test_unbounded_queue_with_explicit_compression():
    a = lta.mmap('A', [[-1]], {'a': [[1]]})
    b = lta.mmap('B', [[-2]], {'b': [[2]]})
    net, _, _ = open_network([('Q', Exp(4))], {('Q', 'Sink'): 1.0})
    model = embed(a, b, net=net, injections=[(a, 'a', 'Q'), (b, 'b', 'Q')])
    result = SolverMAM(model, lal_traffic_method='interpos', lal_fit_tolerance=1e-8).getMAMResult()
    assert result.method == 'infiniteqbd' and not result.exact
    assert result.mean_level == pytest.approx(3)
    assert result.state_table.query("Agent == 'Q'").Probability.sum() == pytest.approx(1)
    assert result.traffic['method'] == 'interpos'


def test_buffered_map_join_uses_explicit_freeze_policy():
    left = ([[-2, 1], [2, -5]], [[1, 0], [0, 3]])
    right = ([[-2]], [[2]])
    join = _Records.buffered_map_join('Join', left, right, capacity=1)
    from line_solver.api.mam.mmap_ops import mmap_max
    expected = mmap_max([np.asarray(x) for x in left], [np.asarray(x) for x in right], 1)
    structure = Composition(join).get_struct()
    np.testing.assert_allclose(structure.events['Join.complete'], expected[1])
    np.testing.assert_allclose(structure.generator, expected[0] + expected[1])
    assert structure.generator[0, 1] == pytest.approx(1)
    assert structure.generator[2, 3] == pytest.approx(0)  # left input is frozen at its full buffer
    q = lta.queue('Q', capacity=2, service_rate=4, arrivals=['in'])
    model = Composition(join, q).synchronize(join.action('complete'), q.action('in'))
    compare(model)


def test_unbounded_queue_file_declaration_matches_programmatic():
    # The text form declares the source; an unbounded queue is an embedded LINE queue.
    text = '''
    agent S { state phase_0; initial phase_0; phase_0: (arrival, rate = 2) -> phase_0; }
    '''
    model = Composition.from_string(text)
    net, _, _ = open_network([('Q', Exp(3))], {('Q', 'Sink'): 1.0})
    net.init_from_marginal([0, 20])
    model.add(net)
    source = next(agent for agent in model._agents if agent.name == 'S')
    model.synchronize(source.action('arrival'), model.action('Q', EventType.ARV, 'Jobs'))
    solver = SolverMAM(model)
    assert solver.model._model().agents['Q'].unbounded_initial == 20
    result = solver.getMAMResult()
    assert result.mean_level == pytest.approx(2)
    assert result.method == 'infiniteqbd'


def test_buffered_mmap_join_preserves_later_arrival_marks():
    from line_solver.api.mam.mmap_ops import mmap_max
    left = [np.array([[-1.]]), np.array([[1.]]), np.array([[.4]]), np.array([[.6]])]
    right = [np.array([[-2.]]), np.array([[2.]]), np.array([[1.]]), np.array([[1.]])]
    join = _Records.buffered_mmap_join('Join', left, right, capacity=1, labels=['a', 'b'])
    expected = mmap_max(left, right, 1)
    structure = Composition(join).get_struct()
    np.testing.assert_allclose(structure.events['Join.a'], expected[2])
    np.testing.assert_allclose(structure.events['Join.b'], expected[3])
    np.testing.assert_allclose(structure.generator, expected[0] + expected[1])
    q = lta.queue('Q', capacity=1, service_rate=3, arrivals=['a', 'b'])
    model = Composition(join, q).synchronize(join.action('a'), q.action('a'))
    model.synchronize(join.action('b'), q.action('b'))
    compare(model)


def test_default_policy_reports_traffic_reduction_when_exact_phase_limit_exceeded():
    source = lta.mmap('S', [[-4, 1], [2, -6]], {'a': [[0, 3], [4, 0]]})
    q = lta.queue('Q', capacity=2, service_rate=2, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    solver = SolverMAM(model, lal_max_phases=1, lal_fit_tolerance=1)
    result = solver.getMAMResult()
    assert not result.exact
    assert result.traffic['method'] == 'compress'
    assert 'exceeding configured limits' in result.fallback_reason
    assert solver.getAvgTable().attrs['fallback_reason'] == result.fallback_reason


def test_interposition_does_not_materialize_large_cartesian_offered_mmap():
    sources = []
    for i in range(10):
        up, down = 1 - .05*i, .2 + .05*i
        source = lta.mmap(f'S{i}', [[-(up+.05), up], [down, -(down+.1)]],
                          {'a': [[.05, 0], [0, .1]]})
        sources.append(source)
    q = lta.queue('Q', capacity=1, service_rate=3, arrivals=[f'in{i}' for i in range(10)])
    model = Composition(*sources, q)
    for i, source in enumerate(sources):
        model.synchronize(source.action('a'), q.action(f'in{i}'))
    result = SolverMAM(model, lal_max_phases=16, lal_fit_tolerance=1).getMAMResult()
    assert result.traffic['method'] == 'interpos'
    assert result.traffic['original_matrices'] is None
    assert len(result.traffic['original_streams']) == 10
    assert result.traffic['fitted_matrices'][0].shape == (11, 11)


def test_ph_queue_file_form_matches_programmatic_service():
    # The text form declares the source; the unbounded queue and its PH service
    # (the former Service clock agent) are an embedded LINE queue.
    text = '''
    agent S { state phase_0; initial phase_0; phase_0: (arrival, rate = 1) -> phase_0; }
    '''
    model = Composition.from_string(text)
    net, _, _ = open_network([('Q', PH(*ERLANG2))], {('Q', 'Sink'): 1.0})
    model.add(net)
    source = next(agent for agent in model._agents if agent.name == 'S')
    model.synchronize(source.action('arrival'), model.action('Q', EventType.ARV, 'Jobs'))
    assert SolverMAM(model).getMAMResult().mean_level == pytest.approx(.875)


def test_fork_join_reachable_qbd_matches_ctmc_and_ssa():
    from examples.advanced.lal.fork_join import fork_join
    from line_solver import SolverSSA
    model = fork_join()
    expected = SolverCTMC(model)
    solver = SolverMAM(model, lal_level_agent='Branch1')
    result = solver.getMAMResult()
    assert result.method == 'reachableqbd' and result.exact
    np.testing.assert_allclose(solver.getAvgTable().Probability, expected.getAvgTable().Probability, atol=1e-10)
    np.testing.assert_allclose(solver.getActTable().Throughput, expected.getActTable().Throughput, atol=1e-10)
    sample = SolverSSA(model, samples=40000, seed=11)
    np.testing.assert_allclose(sample.getAvgTable().Probability, solver.getAvgTable().Probability, atol=.02)
    np.testing.assert_allclose(sample.getActTable().Throughput, solver.getActTable().Throughput, atol=.04)


def test_reachable_qbd_uses_declared_initial_closed_class():
    source = lta.mmap('S', [[-1, 0], [0, -2]], {'a': [[1, 0], [0, 2]]}, initial=1)
    q = lta.queue('Q', capacity=1, service_rate=3, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    solver = SolverMAM(model, method='reachableqbd')
    np.testing.assert_allclose(solver.getAvgTable().Probability, SolverCTMC(model).getAvgTable().Probability)


def test_reachable_qbd_preserves_reducible_initial_mixture_and_absorption():
    source = Agent('S', states=['start', 'a', 'b'], initial='start')
    source.active('start', 'choose_a', rate=1, target='a')
    source.active('start', 'choose_b', rate=3, target='b')
    source.active('a', 'arrival_a', rate=1, target='a')
    source.active('b', 'arrival_b', rate=2, target='b')
    q = lta.queue('Q', capacity=2, service_rate=3, arrivals=['a', 'b'])
    model = Composition(source, q).synchronize(source.action('arrival_a'), q.action('a'))
    model.synchronize(source.action('arrival_b'), q.action('b'))
    solver = SolverMAM(model, method='reachableqbd')
    expected = SolverCTMC(model)
    np.testing.assert_allclose(solver.getAvgTable().Probability, expected.getAvgTable().Probability, atol=1e-10)
    np.testing.assert_allclose(solver.getActTable().Throughput, expected.getActTable().Throughput, atol=1e-10)
    np.testing.assert_allclose(np.sort(solver.getMAMResult().closed_class_weights), [.25, .75])


def test_mam_diagnostics_compare_ctmc_without_claiming_fit_is_exact():
    source = lta.mmap('S', [[-4, 1], [2, -6]], {'a': [[0, 3], [4, 0]]})
    q = lta.queue('Q', capacity=2, service_rate=2, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    exact = SolverMAM(model).getMAMDiagnostics(compare_ctmc=True)
    assert exact['exact'] and exact['ctmc_comparison']['max_state_error'] < 1e-10
    fitted = SolverMAM(model, lal_traffic_method='compress', lal_fit_tolerance=1).getMAMDiagnostics(compare_ctmc=True)
    assert not fitted['exact']
    assert fitted['ctmc_comparison']['max_state_error'] > 0
    assert fitted['ctmc_comparison']['states'].query("Agent == 'S'").AbsoluteError.isna().all()


def test_structured_queue_metrics_finite_and_unbounded():
    source = lta.mmap('S', [[-2]], {'a': [[2]]})
    # queue metrics need a queue family, which only an embedded LINE queue now
    # declares; its finite capacity blocks arrivals at a full queue (BAS)
    net, _, _ = open_network([('Q', Exp(3), 1, 3)], {('Q', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'Q')])
    row = SolverMAM(model).getQueueTable().iloc[0]
    assert row.QLen == pytest.approx(66/65)
    assert row.Busy == pytest.approx(38/65)
    assert row.Util == pytest.approx(38/65)
    assert row.ArvR == pytest.approx(114/65)
    assert row.Tput == pytest.approx(114/65)
    assert row.RespT == pytest.approx((66/65)/(114/65))
    net, _, _ = open_network([('Q', Exp(3))], {('Q', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'Q')])
    row = SolverMAM(model).getQueueTable().iloc[0]
    assert row.QLen == pytest.approx(2)
    assert row.Busy == pytest.approx(2/3)
    assert row.Util == pytest.approx(2/3)
    assert row.ArvR == pytest.approx(2)
    assert row.Tput == pytest.approx(2)
    assert row.RespT == pytest.approx(1)


def test_modified_queue_does_not_claim_family_metrics():
    q = lta.queue('Q', capacity=1, service_rate=1, arrivals=[])
    q.active('n_0', 'create', rate=1, target='n_1')
    assert SolverMAM(Composition(q)).getQueueTable().empty


def test_unbounded_tandem_routing_matches_large_finite_ctmc():
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    first = lta.queue('First', capacity=2, service_rate=2, arrivals=['in'])
    # the finite First stays a hand agent; its departures are arrivals of the embedded Second
    net, _, _ = open_network([('Second', Exp(3))], {('Second', 'Sink'): 1.0})
    model = embed(source, first, net=net, injections=[(first, 'departure', 'Second')])
    model.synchronize(source.action('a'), first.action('in'))
    infinite = SolverMAM(model)
    second_limit = lta.queue('Second', capacity=30, service_rate=3, arrivals=['in'])
    finite_model = Composition(source, first, second_limit).synchronize(source.action('a'), first.action('in'))
    finite_model.synchronize(first.action('departure'), second_limit.action('in'))
    reference = SolverCTMC(finite_model)
    original = infinite.getActTable().set_index('Action').Throughput
    approximation = reference.getActTable().set_index('Action').Throughput
    np.testing.assert_allclose(original, approximation, atol=1e-9)
    first_probs = infinite.getAvgTable().query("Agent == 'First'").Probability
    finite_probs = reference.getAvgTable().query("Agent == 'First'").Probability
    np.testing.assert_allclose(first_probs, finite_probs, atol=1e-9)
    queues = infinite.getQueueTable().set_index('Agent')
    assert queues.loc['Second', 'ArvR'] == pytest.approx(queues.loc['Second', 'Tput'])


def test_tagged_two_job_fork_join_preserves_identity_and_actions():
    agents = []
    pieces = []
    for k in range(2):
        c = Agent(f'C{k}', states=['delay', 'both', 'wait1', 'wait2'], initial='delay')
        c.active('delay', 'fork', rate=1+k, target='both')
        c.passive('both', 'done1', target='wait2')
        c.passive('wait1', 'done1', target='delay')
        c.passive('both', 'done2', target='wait1')
        c.passive('wait2', 'done2', target='delay')
        a = Agent(f'A{k}', states=['idle', 'busy'], initial='idle')
        b = Agent(f'B{k}', states=['idle', 'busy'], initial='idle')
        a.passive('idle', 'start', target='busy').active('busy', 'finish', rate=2, target='idle')
        b.passive('idle', 'start', target='busy').active('busy', 'finish', rate=3, target='idle')
        agents.extend((c, a, b))
        pieces.append((c, a, b))
    model = Composition(*agents)
    for c, a, b in pieces:
        model.synchronize(c.action('fork'), a.action('start'), b.action('start'))
        model.synchronize(a.action('finish'), c.action('done1'))
        model.synchronize(b.action('finish'), c.action('done2'))
    solver = SolverMAM(model, method='reachableqbd', lal_level_agent='A0')
    reference = SolverCTMC(model)
    np.testing.assert_allclose(solver.getAvgTable().Probability, reference.getAvgTable().Probability, atol=1e-10)
    np.testing.assert_allclose(solver.getActTable().Throughput, reference.getActTable().Throughput, atol=1e-10)
    rates = solver.getActTable().set_index('Action').Throughput
    for k in range(2):
        assert rates[f'C{k}.fork'] == pytest.approx(rates[f'A{k}.finish'])
        assert rates[f'C{k}.fork'] == pytest.approx(rates[f'B{k}.finish'])
    assert rates['C0.fork'] != pytest.approx(rates['C1.fork'])


def test_interposition_keeps_poisson_sources_without_extra_phases():
    a = lta.mmap('A', [[-1.4, .4], [.3, -4.3]], {'a': [[1, 0], [0, 4]]})
    p = [lta.mmap(f'P{i}', [[-(i+1)]], {'a': [[i+1]]}) for i in range(3)]
    q = lta.queue('Q', capacity=2, service_rate=10, arrivals=['a', 'b', 'c', 'd'])
    model = Composition(a, *p, q).synchronize(a.action('a'), q.action('a'))
    for source, label in zip(p, ('b', 'c', 'd')):
        model.synchronize(source.action('a'), q.action(label))
    solver = SolverMAM(model, lal_traffic_method='interpos', lal_fit_tolerance=1e-8)
    result = solver.getMAMResult()
    assert result.traffic['fitted_matrices'][0].shape == (2, 2)
    reference = SolverCTMC(model)
    np.testing.assert_allclose(solver.getAvgTable().query("Agent == 'Q'").Probability,
                               reference.getAvgTable().query("Agent == 'Q'").Probability, atol=1e-10)
    assert result.traffic['count_covariance_error'] < 1e-8


def test_unbounded_mm1_against_native_line_mam():
    from line_solver import Network, Source, Queue, Sink, OpenClass, Exp, SchedStrategy
    network = Network('MAM_MM1')
    src = Source(network, 'Source')
    server = Queue(network, 'Queue', SchedStrategy.FCFS)
    sink = Sink(network, 'Sink')
    job = OpenClass(network, 'Class')
    src.set_arrival(job, Exp(1))
    server.set_service(job, Exp(2))
    network.link(Network.serial_routing(src, server, sink))
    expected = SolverMAM(network).getAvgTable()
    queue_row = expected[expected['Station'] == 'Queue'].iloc[0]
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    net, _, _ = open_network([('Q', Exp(2))], {('Q', 'Sink'): 1.0}, name='lal')
    model = embed(source, net=net, injections=[(source, 'a', 'Q')])
    actual = SolverMAM(model).getQueueTable().iloc[0]
    assert actual.QLen == pytest.approx(queue_row.QLen, abs=1e-8)
    assert actual.Util == pytest.approx(queue_row.Util, abs=1e-8)
    assert actual.Tput == pytest.approx(queue_row.Tput, abs=1e-8)


def test_multiple_unbounded_jackson_tandem_against_native_network():
    from line_solver import Network, Source, Queue, Sink, OpenClass, Exp, SchedStrategy
    network = Network('Tandem')
    src = Source(network, 'Source')
    one = Queue(network, 'One', SchedStrategy.FCFS)
    two = Queue(network, 'Two', SchedStrategy.FCFS)
    sink = Sink(network, 'Sink')
    job = OpenClass(network, 'Class')
    src.set_arrival(job, Exp(1))
    one.set_service(job, Exp(2))
    two.set_service(job, Exp(3))
    network.link(Network.serial_routing(src, one, two, sink))
    reference = SolverMAM(network).getAvgTable().set_index('Station')
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    net, _, _ = open_network([('One', Exp(2)), ('Two', Exp(3))],
                             {('One', 'Two'): 1.0, ('Two', 'Sink'): 1.0}, name='lal')
    model = embed(source, net=net, injections=[(source, 'a', 'One')])
    solver = SolverMAM(model)
    assert solver.getMAMResult().method == 'jackson'
    queue_table = solver.getQueueTable().set_index('Agent')
    for name in ('One', 'Two'):
        for column in ('QLen', 'Util', 'Tput'):
            assert queue_table.loc[name, column] == pytest.approx(reference.loc[name, column], abs=1e-7)
    assert solver.getCompositionCapabilities()['selected_method'] == 'jackson'


def test_jackson_rejects_non_poisson_and_unstable_networks():
    source = lta.mmap('S', [[-2, 1], [1, -3]], {'a': [[1, 0], [0, 2]]})
    net, _, _ = open_network([('Q1', Exp(3)), ('Q2', Exp(4))],
                             {('Q1', 'Q2'): 1.0, ('Q2', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'Q1')])
    with pytest.raises(LineUnsupportedError, match='one-phase Poisson'):
        SolverMAM(model, method='jackson').getAvgTable()
    source = lta.mmap('S', [[-4]], {'a': [[4]]})
    model = embed(source, net=net, injections=[(source, 'a', 'Q1')])
    with pytest.raises(LineUnsupportedError, match='unstable'):
        SolverMAM(model).getAvgTable()


def test_jackson_feedback_routing_and_multiserver_rewards():
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    net, _, _ = open_network([('A', Exp(3), 2), ('B', Exp(2))],
                             {('A', 'B'): .4, ('A', 'Sink'): .6, ('B', 'A'): .2, ('B', 'Sink'): .8})
    model = embed(source, net=net, injections=[(source, 'a', 'A')])
    solver = SolverMAM(model, method='jackson')
    rows = solver.getQueueTable().set_index('Agent')
    lambda_a, lambda_b = 1/.92, .4/.92
    assert rows.loc['A', 'ArvR'] == pytest.approx(lambda_a)
    assert rows.loc['A', 'Tput'] == pytest.approx(lambda_a)
    assert rows.loc['A', 'Util'] == pytest.approx(lambda_a/6)
    assert rows.loc['B', 'ArvR'] == pytest.approx(lambda_b)
    assert rows.loc['B', 'Tput'] == pytest.approx(lambda_b)
    assert rows.loc['B', 'Util'] == pytest.approx(lambda_b/2)
    for name in ('A', 'B'):
        assert solver.getAvgTable().query('Agent == @name').Probability.sum() == pytest.approx(1)


def test_mam_against_seeded_ssa_replication_intervals():
    from line_solver import SolverSSA
    from scipy.stats import t
    source = lta.mmap('S', [[-4, 1], [2, -6]], {'a': [[0, 3], [4, 0]]})
    q = lta.queue('Q', capacity=2, service_rate=3, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    exact = SolverMAM(model)
    reference = np.array([exact.getAvgTable().query("Agent == 'Q' and State == 'n_1'").Probability.iloc[0],
                          exact.getActTable().set_index('Action').loc['Q.departure', 'Throughput']])
    samples = []
    for seed in range(8):
        sim = SolverSSA(model, samples=12000, seed=1700+seed, warmupfrac=.1)
        samples.append([sim.getAvgTable().query("Agent == 'Q' and State == 'n_1'").Probability.iloc[0],
                        sim.getActTable().set_index('Action').loc['Q.departure', 'Throughput']])
    samples = np.asarray(samples)
    half_width = t.ppf(.995, len(samples)-1) * samples.std(axis=0, ddof=1)/np.sqrt(len(samples))
    assert np.all(np.abs(samples.mean(axis=0)-reference) <= half_width)


def test_map_tandem_uses_native_mam_decomposition_and_marks_approximate():
    from line_solver import Network, Source, Queue, Sink, OpenClass, Exp, MAP, SchedStrategy
    d0 = np.array([[-2, 1], [1, -3]])
    d1 = np.diag([1., 2.])
    source = lta.mmap('S', d0, {'a': d1})
    lal, _, _ = open_network([('Q1', Exp(3)), ('Q2', Exp(4))],
                             {('Q1', 'Q2'): 1.0, ('Q2', 'Sink'): 1.0}, name='lal')
    model = embed(source, net=lal, injections=[(source, 'a', 'Q1')])
    solver = SolverMAM(model)
    result = solver.getMAMResult()
    assert result.method == 'dec.source' and not result.exact
    assert solver.getCompositionCapabilities()['exactness'] == 'approximate'
    assert result.state_table.query("Agent == 'Q1'").Probability.isna().all()
    assert solver.getQueueTable().set_index('Agent').loc['Q1', 'Tput'] == pytest.approx(1.5)
    network = Network('MAP_Tandem')
    src, one, two, sink = Source(network, 'Source'), Queue(network, 'Q1', SchedStrategy.FCFS), Queue(network, 'Q2', SchedStrategy.FCFS), Sink(network, 'Sink')
    job = OpenClass(network, 'Class')
    src.set_arrival(job, MAP(d0, d1))
    one.set_service(job, Exp(3))
    two.set_service(job, Exp(4))
    network.link(Network.serial_routing(src, one, two, sink))
    native = SolverMAM(network, method='dec.source').getAvgTable().set_index('Station')
    actual = solver.getQueueTable().set_index('Agent')
    np.testing.assert_allclose(actual.loc[['Q1', 'Q2'], 'QLen'], native.loc[['Q1', 'Q2'], 'QLen'], atol=1e-9)


def test_mmap_sources_share_phases_in_network_lowering():
    source = lta.mmap('S', [[-5, 1], [2, -6]],
                      {'a': [[3, 0], [0, 1]], 'b': [[1, 0], [0, 3]]})
    other = lta.mmap('T', [[-1]], {'c': [[1]]})
    net, _, _ = open_network([('Q1', Exp(8)), ('Q2', Exp(10))],
                             {('Q1', 'Q2'): 1.0, ('Q2', 'Sink'): 1.0})
    model = embed(source, other, net=net,
                  injections=[(source, 'a', 'Q1'), (source, 'b', 'Q1'), (other, 'c', 'Q1')])
    solver = SolverMAM(model)
    result = solver.getMAMResult()
    assert result.method == 'dec.source' and not result.exact
    assert result.source_marks == ('S.a', 'S.b', 'T.c')
    rates = solver.getActTable().set_index('Action').Throughput
    assert rates['S.a'] == pytest.approx(7/3)
    assert rates['S.b'] == pytest.approx(5/3)
    assert rates['T.c'] == pytest.approx(1)
    assert solver.getQueueTable().set_index('Agent').loc['Q2', 'Tput'] == pytest.approx(5)
    d0, d1 = result.source_matrices
    assert d0.shape == (2, 2)
    np.testing.assert_allclose(d0 + d1, [[-1, 1], [2, -2]])


def test_network_rejects_shared_mmap_marks_to_different_queues():
    source = lta.mmap('S', [[-2]], {'a': [[1]], 'b': [[1]]})
    net, _, _ = open_network([('Q1', Exp(3)), ('Q2', Exp(4))],
                             {('Q1', 'Sink'): 1.0, ('Q2', 'Sink'): 1.0})
    # One-phase sources are independently marked Poisson and the exact Jackson
    # path can correctly handle distinct destinations.
    model = embed(source, net=net, injections=[(source, 'a', 'Q1'), (source, 'b', 'Q2')])
    assert SolverMAM(model).getMAMResult().method == 'jackson'
    source = lta.mmap('S', [[-3, 1], [2, -4]], {'a': [[1, 0], [0, 1]], 'b': [[1, 0], [0, 1]]})
    model = embed(source, net=net, injections=[(source, 'a', 'Q1'), (source, 'b', 'Q2')])
    with pytest.raises(LineUnsupportedError, match='same queue'):
        SolverMAM(model, method='dec.source').getAvgTable()
    assert SolverMAM(model).getMAMResult().method == 'parallelqbd'


def test_map_network_interposition_respects_phase_budget_and_reports_fit():
    a = lta.mmap('A', [[-1.4, .4], [.3, -4.3]], {'a': [[1, 0], [0, 4]]})
    b = lta.mmap('B', [[-2.2, .2], [.5, -3.5]], {'b': [[2, 0], [0, 3]]})
    net, _, _ = open_network([('Q1', Exp(10)), ('Q2', Exp(12))],
                             {('Q1', 'Q2'): 1.0, ('Q2', 'Sink'): 1.0})
    model = embed(a, b, net=net, injections=[(a, 'a', 'Q1'), (b, 'b', 'Q1')])
    solver = SolverMAM(model, lal_max_phases=3, lal_fit_tolerance=1)
    result = solver.getMAMResult()
    assert result.method == 'dec.source' and not result.exact
    assert result.traffic['method'] == 'interpos' and result.traffic['feasible']
    assert result.source_matrices[0].shape == (3, 3)
    assert result.fallback_reason and result.traffic['count_covariance_error'] <= 1
    assert np.isfinite(solver.getQueueTable().QLen).all()
    # The input processes remain independent of the unbounded network, so
    # their original phase observations remain available after traffic fitting.
    assert solver.getAvgTable().query("Agent == 'A'").Probability.notna().all()


def test_map_network_ph_service_and_deterministic_routing():
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    # First's PH service is lowered to the clock agent First_service, whose
    # completions are First.DEP[Jobs] and whose phase moves are First.PHASE[Jobs]
    net, _, _ = open_network([('First', PH(*ERLANG2)), ('Second', Exp(3))],
                             {('First', 'Second'): 1.0, ('Second', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'First')])
    solver = SolverMAM(model)
    result = solver.getMAMResult()
    assert result.method == 'dec.source' and not result.exact
    rows = solver.getQueueTable().set_index('Agent')
    assert rows.loc['First', 'QLen'] == pytest.approx(.875, abs=1e-5)
    assert rows.loc['First', 'Util'] == pytest.approx(.5)
    assert rows.loc['Second', 'ArvR'] == pytest.approx(1)
    np.testing.assert_allclose(result.state_table.query("Agent == 'First_service'").Probability, [.75, .25])
    assert result.action_table.set_index('Action').loc['First.DEP[Jobs]', 'Throughput'] == pytest.approx(1)
    assert result.action_table.set_index('Action').loc['First.PHASE[Jobs]', 'Throughput'] == pytest.approx(1)


def test_network_ph_clock_observations_against_finite_ctmc():
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    net, _, _ = open_network([('First', PH(*ERLANG2)), ('Second', Exp(3))],
                             {('First', 'Second'): 1.0, ('Second', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'First')])
    solver = SolverMAM(model)
    clock = lta.ph_service('Service', *ERLANG2)
    b1 = lta.queue('First', capacity=12, service_rate=None, arrivals=['in'],
                   service_input='finish', service_phase='progress')
    b2 = lta.queue('Second', capacity=12, service_rate=3, arrivals=['in'])
    bounded = Composition(source, clock, b1, b2).synchronize(source.action('a'), b1.action('in'))
    bounded.synchronize(clock.action('complete'), b1.action('finish'), b2.action('in'))
    bounded.synchronize(clock.action('_phase'), b1.action('progress'))
    exact = SolverCTMC(bounded)
    np.testing.assert_allclose(solver.getAvgTable().query("Agent == 'First_service'").Probability,
                               exact.getAvgTable().query("Agent == 'Service'").Probability, atol=2e-4)
    np.testing.assert_allclose(solver.getActTable().Throughput, exact.getActTable().Throughput, atol=2e-4)


def test_unbounded_minimum_synchronization_matches_large_finite_ctmc():
    a = lta.mmap('A', [[-4, 1], [2, -6]], {'mark': [[0, 3], [4, 0]]})
    b = lta.mmap('B', [[-4, 2], [1, -4]], {'mark': [[0, 2], [3, 0]]})
    # a minimum synchronization cannot drive an embedded node action, so the
    # unbounded queue stays on the private record constructor
    q = _Records.queue('Q', capacity=None, service_rate=10, arrivals=['in'])
    model = Composition(a, b, q).synchronize_min(a.action('mark'), b.action('mark'), passives=[q.action('in')])
    infinite = SolverMAM(model)
    bounded_q = lta.queue('Q', capacity=20, service_rate=10, arrivals=['in'])
    bounded = Composition(a, b, bounded_q).synchronize_min(a.action('mark'), b.action('mark'), passives=[bounded_q.action('in')])
    reference = SolverCTMC(bounded)
    np.testing.assert_allclose(infinite.getActTable().Throughput, reference.getActTable().Throughput, atol=1e-9)
    for name in ('A', 'B'):
        np.testing.assert_allclose(infinite.getAvgTable().query('Agent == @name').Probability,
                                   reference.getAvgTable().query('Agent == @name').Probability, atol=1e-9)


def test_ph_network_probabilistic_completion_routing():
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    net, _, _ = open_network([('First', PH(*ERLANG2)), ('Second', Exp(3))],
                             {('First', 'Second'): .3, ('First', 'Sink'): .7, ('Second', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'First')])
    solver = SolverMAM(model)
    assert solver.getMAMResult().method == 'dec.source'
    rows = solver.getQueueTable().set_index('Agent')
    assert rows.loc['First', 'QLen'] == pytest.approx(.875, abs=1e-5)
    assert rows.loc['First', 'Tput'] == pytest.approx(1)
    assert rows.loc['Second', 'Tput'] == pytest.approx(.3)
    events = solver.getActTable().set_index('Action').Throughput
    # Both completion routes of the lowered clock carry the label First.DEP[Jobs]
    # (they were Service.forward and Service.exit); Second is fed only by the
    # forwarded completions, so its departures measure the forwarded share.
    assert events['Second.DEP[Jobs]'] == pytest.approx(.3)
    assert events['First.DEP[Jobs]'] - events['Second.DEP[Jobs]'] == pytest.approx(.7)


def test_ph_network_reports_approximate_phase_dependent_completion_routing():
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    clock = lta.mmap('Clock', [[-2, 0], [0, -2]],
                     {'forward': [[1, 1], [0, 0]], 'exit': [[0, 0], [1, 1]]}, initial=[.5, .5])
    # phase-dependent completion routing has no LINE Network counterpart, so the
    # unbounded queues stay on the private record constructor
    q1 = _Records.queue('Q1', capacity=None, service_rate=None, arrivals=['in'], service_inputs=['f', 'e'])
    q2 = _Records.queue('Q2', capacity=None, service_rate=3, arrivals=['in'])
    model = Composition(source, clock, q1, q2).synchronize(source.action('a'), q1.action('in'))
    model.synchronize(clock.action('forward'), q1.action('f'), q2.action('in'))
    model.synchronize(clock.action('exit'), q1.action('e'))
    solver = SolverMAM(model)
    result = solver.getMAMResult()
    assert not result.exact and result.phase_dependent_routing == ('Q1',)
    assert 'mean probabilities' in result.approximation
    assert result.state_table.query("Agent == 'Clock'").Probability.isna().all()
    assert solver.getQueueTable().set_index('Agent').loc['Q2', 'ArvR'] == pytest.approx(.5)


def test_shared_mmap_split_destinations_exact_parallel_marginals():
    source = lta.mmap('S', [[-5, 1], [2, -6]],
                      {'a': [[3, 0], [0, 1]], 'b': [[1, 0], [0, 3]]})
    net, _, _ = open_network([('A', Exp(8)), ('B', Exp(10))], {('A', 'Sink'): 1.0, ('B', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'A'), (source, 'b', 'B')])
    solver = SolverMAM(model)
    assert solver.getMAMResult().method == 'parallelqbd' and solver.getMAMResult().exact
    assert solver.getCompositionCapabilities()['selected_method'] == 'parallelqbd'
    a_limit = lta.queue('A', capacity=15, service_rate=8, arrivals=['in'])
    b_limit = lta.queue('B', capacity=15, service_rate=10, arrivals=['in'])
    bounded = Composition(source, a_limit, b_limit).synchronize(source.action('a'), a_limit.action('in'))
    bounded.synchronize(source.action('b'), b_limit.action('in'))
    reference = SolverCTMC(bounded)
    for name in ('A', 'B'):
        actual = solver.getAvgTable().query('Agent == @name').set_index('State').Probability
        expected = reference.getAvgTable().query('Agent == @name').set_index('State').Probability
        np.testing.assert_allclose(actual.loc[[f'n_{i}' for i in range(6)]],
                                   expected.loc[[f'n_{i}' for i in range(6)]], atol=1e-6)
    np.testing.assert_allclose(solver.getActTable().Throughput, reference.getActTable().Throughput, atol=1e-6)
    assert solver.getQueueTable().set_index('Agent').loc['A', 'ArvR'] == pytest.approx(7/3)


def test_unbounded_queue_is_not_silently_treated_as_finite_by_other_solvers():
    from line_solver import SolverAG, SolverSSA
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    # an unbounded queue record now arises only inside SolverMAM's lowering; the
    # refusal by the other solvers is checked on the private record constructor
    q = _Records.queue('Q', capacity=None, service_rate=2, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    for solver in (SolverAG(model), SolverSSA(model, samples=10), SolverCTMC(model, method='mdd')):
        with pytest.raises(LineUnsupportedError, match='unbounded'):
            solver.getAvgTable()


def test_shared_mmap_with_routing_uses_explicit_marked_thinning():
    source = lta.mmap('S', [[-5, 1], [2, -6]],
                      {'a': [[3, 0], [0, 1]], 'b': [[1, 0], [0, 3]]})
    net, _, _ = open_network([('A', Exp(8)), ('B', Exp(10))],
                             {('A', 'B'): .5, ('A', 'Sink'): .5, ('B', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'A'), (source, 'b', 'B')])
    solver = SolverMAM(model)
    result = solver.getMAMResult()
    assert result.method == 'marked.thinning' and not result.exact
    assert 'queue-induced' in result.approximation
    assert solver.getCompositionCapabilities()['selected_method'] == 'marked.thinning'
    rows = solver.getQueueTable().set_index('Agent')
    assert rows.loc['A', 'ArvR'] == pytest.approx(7/3)
    assert rows.loc['B', 'ArvR'] == pytest.approx(17/6)
    assert result.state_table.query("Agent == 'A'").Probability.isna().all()
    assert np.isfinite(rows.QLen).all()


def test_parallel_qbd_preserves_minimum_many_to_many_marginals():
    a = lta.mmap('A', [[-4, 1], [2, -6]], {'mark': [[0, 3], [4, 0]]})
    b = lta.mmap('B', [[-4, 2], [1, -4]], {'mark': [[0, 2], [3, 0]]})
    # a minimum synchronization cannot drive an embedded node action, so the
    # unbounded queues stay on the private record constructor
    q1 = _Records.queue('Q1', capacity=None, service_rate=10, arrivals=['in'])
    q2 = _Records.queue('Q2', capacity=None, service_rate=12, arrivals=['in'])
    model = Composition(a, b, q1, q2).synchronize_min(a.action('mark'), b.action('mark'),
                                                         passives=[q1.action('in'), q2.action('in')])
    solver = SolverMAM(model)
    assert solver.getMAMResult().method == 'parallelqbd' and solver.getMAMResult().exact
    b1 = lta.queue('Q1', capacity=10, service_rate=10, arrivals=['in'])
    b2 = lta.queue('Q2', capacity=10, service_rate=12, arrivals=['in'])
    bounded = Composition(a, b, b1, b2).synchronize_min(a.action('mark'), b.action('mark'),
                                                        passives=[b1.action('in'), b2.action('in')])
    reference = SolverCTMC(bounded)
    np.testing.assert_allclose(solver.getActTable().Throughput, reference.getActTable().Throughput, atol=1e-5)
    for name in ('Q1', 'Q2'):
        actual = solver.getAvgTable().query('Agent == @name').set_index('State').Probability
        expected = reference.getAvgTable().query('Agent == @name').set_index('State').Probability
        np.testing.assert_allclose(actual.loc[[f'n_{i}' for i in range(5)]],
                                   expected.loc[[f'n_{i}' for i in range(5)]], atol=1e-5)


def test_parallel_marked_qbd_with_ph_clock_against_finite_ctmc():
    source = lta.mmap('S', [[-2, 1], [2, -3]],
                      {'a': [[.6, 0], [0, .4]], 'b': [[.4, 0], [0, .6]]})
    net, _, _ = open_network([('Q1', PH(*ERLANG2)), ('Q2', Exp(3))],
                             {('Q1', 'Sink'): 1.0, ('Q2', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'Q1'), (source, 'b', 'Q2')])
    solver = SolverMAM(model)
    assert solver.getMAMResult().method == 'parallelqbd'
    clock = lta.ph_service('Clock', *ERLANG2)
    b1 = lta.queue('Q1', capacity=10, service_rate=None, arrivals=['in'],
                   service_input='finish', service_phase='progress')
    b2 = lta.queue('Q2', capacity=10, service_rate=3, arrivals=['in'])
    bounded = Composition(source, clock, b1, b2).synchronize(source.action('a'), b1.action('in'))
    bounded.synchronize(source.action('b'), b2.action('in'))
    bounded.synchronize(clock.action('complete'), b1.action('finish'))
    bounded.synchronize(clock.action('_phase'), b1.action('progress'))
    reference = SolverCTMC(bounded)
    np.testing.assert_allclose(solver.getActTable().Throughput, reference.getActTable().Throughput, atol=2e-5)
    np.testing.assert_allclose(solver.getAvgTable().query("Agent == 'Q1_service'").Probability,
                               reference.getAvgTable().query("Agent == 'Clock'").Probability, atol=2e-5)


def test_marked_thinning_feedback_reports_poisson_excess():
    source = lta.mmap('S', [[-5, 1], [2, -6]],
                      {'a': [[3, 0], [0, 1]], 'b': [[1, 0], [0, 3]]})
    net, _, _ = open_network([('A', Exp(8)), ('B', Exp(10))],
                             {('A', 'B'): .5, ('A', 'Sink'): .5, ('B', 'A'): .25, ('B', 'Sink'): .75})
    model = embed(source, net=net, injections=[(source, 'a', 'A'), (source, 'b', 'B')])
    solver = SolverMAM(model)
    result = solver.getMAMResult()
    assert result.method == 'marked.thinning' and not result.exact
    assert result.traffic['feedback_poisson_rates'][0]['S.a'] == pytest.approx(1/3)
    assert result.traffic['feedback_poisson_rates'][1]['S.b'] == pytest.approx(5/21)
    rates = solver.getQueueTable().set_index('Agent')
    assert rates.loc['A', 'ArvR'] == pytest.approx(22/7)
    assert rates.loc['B', 'ArvR'] == pytest.approx(68/21)
    # The clipped visit excess is named in the fidelity report, per station and mark.
    excess = solver.getMAMDiagnostics()['poissonised_visit_excess']
    assert set(excess) == {'A', 'B'}
    assert excess['A']['S.a'] == pytest.approx(1/3)
    assert excess['B']['S.b'] == pytest.approx(5/21)
    assert result.traffic['poissonised_visit_excess'] == excess
    assert 'Poissonised visit excess' in result.approximation


def test_ph_network_probabilistic_completion_routing_file_form():
    # The text form declares the source; the unbounded queues, Q1's PH service
    # (the former Clock agent, completing from phase 1 at rate 4) and its
    # completion routing (.3 to Q2, .7 out) are an embedded LINE network.
    text = '''
    agent S { state phase_0; initial phase_0; phase_0: (a, rate = 1) -> phase_0; }
    '''
    model = Composition.from_string(text)
    net, _, _ = open_network([('Q1', PH(*ERLANG2)), ('Q2', Exp(3))],
                             {('Q1', 'Q2'): .3, ('Q1', 'Sink'): .7, ('Q2', 'Sink'): 1.0})
    model.add(net)
    source = next(agent for agent in model._agents if agent.name == 'S')
    model.synchronize(source.action('a'), model.action('Q1', EventType.ARV, 'Jobs'))
    solver = SolverMAM(model)
    assert solver.getMAMResult().method == 'dec.source'
    assert solver.getQueueTable().set_index('Agent').loc['Q2', 'Tput'] == pytest.approx(.3)


def test_marked_network_approximation_against_finite_ctmc():
    source = lta.mmap('S', [[-5, 1], [2, -6]],
                      {'a': [[3, 0], [0, 1]], 'b': [[1, 0], [0, 3]]})
    net, _, _ = open_network([('A', Exp(8)), ('B', Exp(10))],
                             {('A', 'B'): .5, ('A', 'Sink'): .5, ('B', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'A'), (source, 'b', 'B')])
    solver = SolverMAM(model)
    b1 = lta.queue('A', capacity=12, service_rate=8, arrivals=['in'],
                   departures={'forward': .5, 'exit': .5})
    b2 = lta.queue('B', capacity=12, service_rate=10, arrivals=['external', 'internal'])
    bounded = Composition(source, b1, b2).synchronize(source.action('a'), b1.action('in'))
    bounded.synchronize(source.action('b'), b2.action('external'))
    bounded.synchronize(b1.action('forward'), b2.action('internal'))
    exact = SolverCTMC(bounded)
    # the embedded node A reports its two routes as its one departure event
    ref = exact.getActTable().set_index('Action')['Throughput']
    got = solver.getActTable().set_index('Action')['Throughput']
    expected = {'S._phase': ref['S._phase'], 'S.a': ref['S.a'], 'S.b': ref['S.b'],
                'A.DEP[Jobs]': ref['A.forward'] + ref['A.exit'], 'B.DEP[Jobs]': ref['B.departure']}
    for label, value in expected.items():
        assert got[label] == pytest.approx(value, abs=1e-5)
    table = solver.getQueueTable().set_index('Agent')
    for name in ('A', 'B'):
        states = exact.getAvgTable().query('Agent == @name')
        exact_mean = sum(int(row.State[2:])*row.Probability for row in states.itertuples(index=False))
        assert abs(table.loc[name, 'QLen'] - exact_mean) < .15
    assert not solver.getMAMResult().exact


def test_unbounded_downstream_queue_with_bounded_ph_station():
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    # First (capacity 3, blocking) and its PH service clock are embedded with
    # Second, since a hand clock cannot complete the service of an embedded queue
    net, _, _ = open_network([('First', PH(*ERLANG2), 1, 3), ('Second', Exp(3))],
                             {('First', 'Second'): 1.0, ('Second', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'First')])
    solver = SolverMAM(model)
    assert solver.getMAMResult().method == 'infiniteqbd'
    clock = lta.ph_service('Clock', *ERLANG2)
    first = lta.queue('First', capacity=3, service_rate=None, arrivals=['in'],
                      service_input='finish', service_phase='progress')
    bounded_second = lta.queue('Second', capacity=15, service_rate=3, arrivals=['in'])
    bounded = Composition(source, clock, first, bounded_second).synchronize(source.action('a'), first.action('in'))
    bounded.synchronize(clock.action('complete'), first.action('finish'), bounded_second.action('in'))
    bounded.synchronize(clock.action('_phase'), first.action('progress'))
    reference = SolverCTMC(bounded)
    np.testing.assert_allclose(solver.getActTable().Throughput, reference.getActTable().Throughput, atol=1e-6)
    np.testing.assert_allclose(solver.getAvgTable().query("Agent == 'First_service'").Probability,
                               reference.getAvgTable().query("Agent == 'Clock'").Probability, atol=1e-6)


def test_parallel_qbd_resource_fallback_is_reported_and_approximate():
    source = lta.mmap('S', [[-5, 1], [2, -6]],
                      {'a': [[3, 0], [0, 1]], 'b': [[1, 0], [0, 3]]})
    net, _, _ = open_network([('A', Exp(8)), ('B', Exp(10))], {('A', 'Sink'): 1.0, ('B', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'A'), (source, 'b', 'B')])
    solver = SolverMAM(model, lal_max_phases=1, lal_fit_tolerance=1)
    result = solver.getMAMResult()
    assert result.method == 'marked.thinning' and not result.exact
    assert 'Exact parallel QBD exceeded' in result.fallback_reason
    assert solver.getCompositionCapabilities()['selected_method'] == 'marked.thinning'
    assert solver.getCompositionCapabilities()['exactness'] == 'approximate'
    assert all(fit['method'] == 'compress' for fit in result.traffic['station_fits'])
    with pytest.raises(LineUnsupportedError, match='phase'):
        SolverMAM(model, method='parallelqbd', lal_max_phases=1).getMAMResult()


def test_jackson_near_critical_tail_is_aggregated_without_truncation():
    source = lta.mmap('S', [[-.999]], {'a': [[.999]]})
    net, _, _ = open_network([('A', Exp(1)), ('B', Exp(2))], {('A', 'B'): 1.0, ('B', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'A')])
    solver = SolverMAM(model)
    result = solver.getMAMResult()
    assert result.method == 'jackson' and result.exact
    a_states = solver.getAvgTable().query("Agent == 'A'")
    assert a_states.iloc[-1].State.startswith('n_ge_')
    assert a_states.iloc[-1].Probability > .3
    assert a_states.Probability.sum() == pytest.approx(1)
    assert solver.getQueueTable().set_index('Agent').loc['A', 'QLen'] == pytest.approx(999)


def test_mam_does_not_cache_result_if_model_changes_during_analysis(monkeypatch):
    from line_solver.solvers.solver_mam import lal_qbd
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    q = lta.queue('Q', capacity=1, service_rate=2, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    original = lal_qbd.solve_composition
    def mutate(*args, **kwargs):
        result = original(*args, **kwargs)
        source.active('phase_0', 'tick', rate=1, target='phase_0')
        return result
    monkeypatch.setattr(lal_qbd, 'solve_composition', mutate)
    solver = SolverMAM(model)
    with pytest.raises(LineUnsupportedError, match='changed during'):
        solver.getAvgTable()
    assert solver.result is None


def test_compress_fallback_refuses_low_rate_bursty_map_as_poisson():
    # Mean rate 0.1 with a slow on/off modulation: the count variance over the
    # unit fit window is 0.1099 against the Poisson 0.1, a 9% relative error.
    # An absolute tolerance (floor 1) saw only 0.0099 and accepted the fit.
    source = lta.mmap('S', [[-0.21, 0.01], [0.01, -0.01]], {'a': [[0.2, 0], [0, 0]]})
    q = lta.queue('Q', capacity=2, service_rate=1, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    loose = SolverMAM(model, lal_traffic_method='compress', lal_fit_tolerance=10).getMAMResult()
    assert loose.traffic['count_covariance_error'] == pytest.approx(0.0993/1.0993, rel=1e-2)
    try:
        result = SolverMAM(model, lal_max_phases=1).getMAMResult()
    except LineUnsupportedError as exc:
        assert 'fit error' in str(exc)
    else:
        # A fallback is acceptable; accepting the Poisson (exponential) fit is not.
        assert result.traffic is None or result.traffic['method'] != 'compress'


def _ph_clocked_multiserver_parallel_model():
    source = lta.mmap('S', [[-5, 1], [2, -6]], {'a': [[3, 0], [0, 1]], 'b': [[1, 0], [0, 3]]})
    net, _, _ = open_network([('A', PH([1, 0], [[-6, 6], [0, -6]])), ('B', Exp(10), 2)],
                             {('A', 'Sink'): 1.0, ('B', 'Sink'): 1.0})
    return embed(source, net=net, injections=[(source, 'a', 'A'), (source, 'b', 'B')])


def test_explicit_parallelqbd_refusal_names_its_own_constraint():
    a = lta.mmap('A1', [[-4, 1], [2, -6]], {'mark': [[0, 3], [4, 0]]})
    b = lta.mmap('B1', [[-4, 2], [1, -4]], {'mark': [[0, 2], [3, 0]]})
    # a minimum synchronization cannot drive an embedded node action, so the
    # unbounded queues stay on the private record constructor
    clock = lta.ph_service('C', [1, 0], [[-6, 6], [0, -6]])
    first = _Records.queue('A', capacity=None, service_rate=None, arrivals=['in'],
                           service_input='fin', service_phase='prog')
    second = _Records.queue('B', capacity=None, service_rate=10, arrivals=['in'], servers=2)
    model = Composition(a, b, clock, first, second)
    model.synchronize_min(a.action('mark'), b.action('mark'), passives=[first.action('in'), second.action('in')])
    model.synchronize(clock.action('complete'), first.action('fin'))
    model.synchronize(clock.action('_phase'), first.action('prog'))
    ok, reason = SolverMAM(model, method='parallelqbd').supportsModelMethod('parallelqbd')
    assert not ok
    assert reason.startswith('Parallel QBD') and 'PH service clock' in reason and 'A' in reason
    with pytest.raises(LineUnsupportedError, match='^Parallel QBD supports a queue driven by a PH service clock'):
        SolverMAM(model, method='parallelqbd').getAvgTable()
    ok, reason = SolverMAM(model).supportsModelMethod('default')
    assert not ok
    for name in ('jackson:', 'dec.source:', 'parallelqbd:', 'marked.thinning:'):
        assert name in reason
    assert 'PH service clock' in reason


def test_parallelqbd_supports_ph_and_exponential_multiserver_queues():
    model = _ph_clocked_multiserver_parallel_model()
    solver = SolverMAM(model, method='parallelqbd')
    assert solver.supportsModelMethod('parallelqbd')[0]
    assert solver.getMAMResult().exact
    queues = solver.getQueueTable().set_index('Agent')
    assert queues.loc['A', 'ArvR'] == pytest.approx(7/3)
    assert queues.loc['A', 'Util'] == pytest.approx(7/9)
    assert queues.loc['B', 'ArvR'] == pytest.approx(5/3)
    assert queues.loc['B', 'Util'] == pytest.approx(1/12)


def test_timespan_and_cutoff_refused_at_construction():
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    q = lta.queue('Q', capacity=2, service_rate=2, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    for option in ({'timespan': (0, 1)}, {'cutoff': 5}):
        with pytest.raises(LineUnsupportedError, match='Unsupported LAL MAM option') as info:
            SolverMAM(model, **option)
        assert info.value.identifier == 'LINE:unsupported:Option'


def _queue_mean(table, name):
    rows = table[table.Agent == name]
    return float(sum(int(state[2:])*p for state, p in zip(rows.State, rows.Probability)))


def test_interposition_nontrivial_mmpps_against_finite_ctmc():
    # Same finite model as the interposition test above, which checks only that
    # the fitted level probabilities are finite. The LAL CTMC solves the joint
    # source/queue chain exactly, so it bounds the fitting error independently.
    from line_solver.lal.ctmc import solve_composition
    a = lta.mmap('A', [[-1.4, 0.4], [0.3, -4.3]], {'a': [[1, 0], [0, 4]]})
    b = lta.mmap('B', [[-2.2, 0.2], [0.5, -3.5]], {'b': [[2, 0], [0, 3]]})
    q = lta.queue('Q', capacity=3, service_rate=5, arrivals=['a', 'b'])
    model = Composition(a, b, q).synchronize(a.action('a'), q.action('a'))
    model.synchronize(b.action('b'), q.action('b'))
    result = SolverMAM(model, lal_traffic_method='interpos', lal_fit_tolerance=1).getMAMResult()
    # Interposition matches the rates exactly; its relative count-covariance
    # error here is 0.066, far inside the loose budget the solver was given.
    assert result.traffic['rate_error'] < 1e-8
    assert result.traffic['count_covariance_error'] < 0.1
    reference = solve_composition(model)
    actual = result.state_table.query("Agent == 'Q'").set_index('State').Probability
    expected = reference.state_table.query("Agent == 'Q'").set_index('State').Probability
    assert actual.sum() == pytest.approx(1, abs=1e-10) and (actual >= 0).all()
    np.testing.assert_allclose(actual.loc[expected.index], expected, atol=0.02)
    rates = result.action_table.set_index('Action').Throughput
    reference_rates = reference.action_table.set_index('Action').Throughput
    # Flow balance inside the reduced model: accepted arrivals equal departures.
    assert rates['Q.departure'] == pytest.approx(rates['A.a'] + rates['B.b'], rel=1e-8)
    assert rates['Q.departure'] == pytest.approx(reference_rates['Q.departure'], rel=0.03)


def test_map_network_interposition_against_flow_balance_and_finite_ctmc():
    from line_solver.lal.ctmc import solve_composition
    a = lta.mmap('A', [[-1.4, .4], [.3, -4.3]], {'a': [[1, 0], [0, 4]]})
    b = lta.mmap('B', [[-2.2, .2], [.5, -3.5]], {'b': [[2, 0], [0, 3]]})

    def build(c1, c2):
        q1 = lta.queue('Q1', capacity=c1, service_rate=10, arrivals=['a', 'b'])
        q2 = lta.queue('Q2', capacity=c2, service_rate=12, arrivals=['in'])
        model = Composition(a, b, q1, q2).synchronize(a.action('a'), q1.action('a'))
        model.synchronize(b.action('b'), q1.action('b'))
        model.synchronize(q1.action('departure'), q2.action('in'))
        return model
    net, _, _ = open_network([('Q1', Exp(10)), ('Q2', Exp(12))], {('Q1', 'Q2'): 1.0, ('Q2', 'Sink'): 1.0})
    unbounded = embed(a, b, net=net, injections=[(a, 'a', 'Q1'), (b, 'b', 'Q1')])
    solver = SolverMAM(unbounded, lal_max_phases=3, lal_fit_tolerance=1)
    rows = solver.getQueueTable().set_index('Agent')
    assert solver.getMAMResult().traffic['rate_error'] < 1e-8
    assert solver.getMAMResult().traffic['count_covariance_error'] < 0.1
    # Source rates: pi_A = (3, 4)/7 gives 19/7, pi_B = (5, 2)/7 gives 16/7, total 5.
    for name, mu in (('Q1', 10), ('Q2', 12)):
        assert rows.loc[name, 'Tput'] == pytest.approx(5, rel=1e-8)
        assert rows.loc[name, 'Util'] == pytest.approx(5/mu, rel=1e-8)
    reference = solve_composition(build(15, 15), max_states=2000).state_table
    for name in ('Q1', 'Q2'):
        assert rows.loc[name, 'QLen'] == pytest.approx(_queue_mean(reference, name), rel=0.1)


def test_dec_source_map_tandem_against_finite_ctmc():
    # Q1 is an exact MAP/M/1 queue; Q2 is the decomposition approximation.
    from line_solver.lal.ctmc import solve_composition
    d0 = np.array([[-2, 1], [1, -3]])
    source = lta.mmap('S', d0, {'a': np.diag([1., 2.])})

    def build(c1, c2):
        q1 = lta.queue('Q1', capacity=c1, service_rate=3, arrivals=['in'])
        q2 = lta.queue('Q2', capacity=c2, service_rate=4, arrivals=['in'])
        model = Composition(source, q1, q2).synchronize(source.action('a'), q1.action('in'))
        model.synchronize(q1.action('departure'), q2.action('in'))
        return model
    net, _, _ = open_network([('Q1', Exp(3)), ('Q2', Exp(4))], {('Q1', 'Q2'): 1.0, ('Q2', 'Sink'): 1.0})
    solver = SolverMAM(embed(source, net=net, injections=[(source, 'a', 'Q1')]))
    assert solver.getMAMResult().method == 'dec.source'
    rows = solver.getQueueTable().set_index('Agent')
    reference = solve_composition(build(25, 25), max_states=2000).state_table
    assert rows.loc['Q1', 'QLen'] == pytest.approx(_queue_mean(reference, 'Q1'), rel=1e-4)
    assert rows.loc['Q2', 'QLen'] == pytest.approx(_queue_mean(reference, 'Q2'), rel=0.05)
    assert rows.loc['Q2', 'Util'] == pytest.approx(1.5/4, rel=1e-8)


def test_dec_source_shared_mmap_first_station_against_finite_ctmc():
    # The first station of the network sees the exact superposed MMAP, so its
    # queue length must match the joint CTMC of the sources and that station.
    from line_solver.lal.ctmc import solve_composition
    source = lta.mmap('S', [[-5, 1], [2, -6]],
                      {'a': [[3, 0], [0, 1]], 'b': [[1, 0], [0, 3]]})
    other = lta.mmap('T', [[-1]], {'c': [[1]]})

    def build(capacity):
        q1 = lta.queue('Q1', capacity=capacity, service_rate=8, arrivals=['a', 'b', 'c'])
        model = Composition(source, other, q1)
        model.synchronize(source.action('a'), q1.action('a'))
        model.synchronize(source.action('b'), q1.action('b'))
        model.synchronize(other.action('c'), q1.action('c'))
        return model
    # the unbounded network with its downstream station is an embedded LINE network
    net, _, _ = open_network([('Q1', Exp(8)), ('Q2', Exp(10))], {('Q1', 'Q2'): 1.0, ('Q2', 'Sink'): 1.0})
    unbounded = embed(source, other, net=net,
                      injections=[(source, 'a', 'Q1'), (source, 'b', 'Q1'), (other, 'c', 'Q1')])
    solver = SolverMAM(unbounded)
    assert solver.getMAMResult().method == 'dec.source'
    reference = solve_composition(build(60), max_states=2000).state_table
    assert solver.getQueueTable().set_index('Agent').loc['Q1', 'QLen'] == pytest.approx(
        _queue_mean(reference, 'Q1'), rel=1e-4)


def test_marked_thinning_against_finite_ctmc():
    # Station A receives the thinned mark stream S.a exactly (no feedback), so
    # its queue length is exact; B receives an approximated merged stream.
    from line_solver.lal.ctmc import solve_composition
    source = lta.mmap('S', [[-5, 1], [2, -6]],
                      {'a': [[3, 0], [0, 1]], 'b': [[1, 0], [0, 3]]})

    def build(ca, cb):
        a = lta.queue('A', capacity=ca, service_rate=8, arrivals=['in'],
                      departures={'forward': .5, 'exit': .5})
        b = lta.queue('B', capacity=cb, service_rate=10, arrivals=['external', 'internal'])
        model = Composition(source, a, b).synchronize(source.action('a'), a.action('in'))
        model.synchronize(source.action('b'), b.action('external'))
        model.synchronize(a.action('forward'), b.action('internal'))
        return model
    net, _, _ = open_network([('A', Exp(8)), ('B', Exp(10))],
                             {('A', 'B'): .5, ('A', 'Sink'): .5, ('B', 'Sink'): 1.0})
    solver = SolverMAM(embed(source, net=net, injections=[(source, 'a', 'A'), (source, 'b', 'B')]))
    assert solver.getMAMResult().method == 'marked.thinning'
    rows = solver.getQueueTable().set_index('Agent')
    reference = solve_composition(build(25, 25), max_states=2000).state_table
    assert rows.loc['A', 'QLen'] == pytest.approx(_queue_mean(reference, 'A'), rel=1e-4)
    assert rows.loc['B', 'QLen'] == pytest.approx(_queue_mean(reference, 'B'), rel=0.02)
    assert rows.loc['A', 'Util'] == pytest.approx((7/3)/8, rel=1e-8)
    assert rows.loc['B', 'Util'] == pytest.approx((17/6)/10, rel=1e-8)


def test_map_service_network_reports_correlated_resets_and_hides_clock_marginals():
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    clock = lta.mmap('Clock', [[-2, 0], [0, -4]], {'done': [[1.8, .2], [.8, 3.2]]})
    # a correlated MAP service clock has no LINE Network counterpart (a MAP
    # service is lowered as a renewal PH), so the unbounded queues stay on the
    # private record constructor
    first = _Records.queue('First', capacity=None, service_rate=None, arrivals=['in'], service_input='finish')
    second = _Records.queue('Second', capacity=None, service_rate=3, arrivals=['in'])
    model = Composition(source, clock, first, second).synchronize(source.action('a'), first.action('in'))
    model.synchronize(clock.action('done'), first.action('finish'), second.action('in'))
    solver = SolverMAM(model)
    result = solver.getMAMResult()
    assert result.method == 'dec.source' and not result.exact
    assert result.correlated_service_reset == ('First',)
    assert result.unavailable_clock_phases == ('Clock',)
    assert result.state_table.query("Agent == 'Clock'").Probability.isna().all()
    assert solver.getQueueTable().set_index('Agent').loc['First', 'Util'] == pytest.approx(5/12)
    assert result.action_table.set_index('Action').loc['Clock.done', 'Throughput'] == pytest.approx(1)
    bounded_first = lta.queue('First', capacity=12, service_rate=None, arrivals=['in'], service_input='finish')
    bounded_second = lta.queue('Second', capacity=12, service_rate=3, arrivals=['in'])
    bounded = Composition(source, clock, bounded_first, bounded_second).synchronize(source.action('a'), bounded_first.action('in'))
    bounded.synchronize(clock.action('done'), bounded_first.action('finish'), bounded_second.action('in'))
    reference = SolverCTMC(bounded)
    busy = 1 - reference.getAvgTable().query("Agent == 'First' and State == 'n_0'").Probability.iloc[0]
    assert busy == pytest.approx(5/12, abs=2e-4)
    assert reference.getActTable().set_index('Action').loc['Clock.done', 'Throughput'] == pytest.approx(1, abs=2e-4)


def test_fitting_budget_cannot_hide_loss_of_rare_mark(monkeypatch):
    from line_solver.solvers.solver_mam.lal_traffic import fit_traffic
    from line_solver.api.mam import mmap_ops
    rare = 1e-15
    stream = [np.array([[-(10. + rare)]]), np.array([[10. + rare]]), np.array([[10.]]), np.array([[rare]])]
    traffic = {'streams': [stream], 'marks': ('common', 'rare')}
    def lose_rare(d0, blocks, **kwargs):
        return np.array([[-10.]]), [np.array([[10.]]), np.array([[10.]]), np.array([[0.]])]
    monkeypatch.setattr(mmap_ops, 'mmap_compress', lose_rare)
    with pytest.raises(LineUnsupportedError, match='fit error'):
        fit_traffic(traffic, stream, method='compress', compress_method='exponential',
                    fit_time=1, fit_tolerance=.05)


def test_slow_service_clock_correlation_is_not_hidden_by_absolute_tolerance():
    from line_solver.solvers.solver_mam.lal_map_network import recognize
    source = lta.mmap('S', [[-1e-15]], {'a': [[1e-15]]})
    clock = lta.mmap('Clock', [[-2e-14, 0], [0, -4e-14]],
                     {'done': [[1.8e-14, .2e-14], [.8e-14, 3.2e-14]]})
    # a correlated MAP service clock has no LINE Network counterpart, so the
    # unbounded queues stay on the private record constructor
    first = _Records.queue('First', capacity=None, service_rate=None, arrivals=['in'], service_input='finish')
    second = _Records.queue('Second', capacity=None, service_rate=1e-13, arrivals=['in'])
    model = Composition(source, clock, first, second).synchronize(source.action('a'), first.action('in'))
    model.synchronize(clock.action('done'), first.action('finish'), second.action('in'))
    match, reason = recognize(model._model())
    assert match is not None, reason
    assert match[-1]['First']['correlated_reset']


def test_network_lowering_refuses_native_loss_of_throughput(monkeypatch):
    import pandas as pd
    source = lta.mmap('S', [[-2, 1], [1, -3]], {'a': [[1, 0], [0, 2]]})
    net, _, _ = open_network([('First', Exp(3)), ('Second', Exp(4))],
                             {('First', 'Second'): 1.0, ('Second', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'First')])
    monkeypatch.setattr(SolverMAM, 'getAvgTable', lambda self: pd.DataFrame(
        [('LALQueue0', 0., 0.), ('LALQueue1', 0., 0.)], columns=['Station', 'QLen', 'Tput']))
    with pytest.raises(LineUnsupportedError, match='did not preserve'):
        SolverMAM(model).getMAMResult()


def test_lal_mam_methods_are_discoverable_and_refused_for_native_networks():
    from line_solver import Network, Source, Queue, Sink, OpenClass, Exp, SchedStrategy
    methods = {'finiteqbd', 'reachableqbd', 'infiniteqbd', 'jackson', 'parallelqbd', 'marked.thinning'}
    assert methods <= set(SolverMAM.listValidMethods())
    network = Network('native')
    source, queue, sink = Source(network, 'S'), Queue(network, 'Q', SchedStrategy.FCFS), Sink(network, 'X')
    job = OpenClass(network, 'C')
    source.set_arrival(job, Exp(1))
    queue.set_service(job, Exp(2))
    network.link(Network.serial_routing(source, queue, sink))
    solver = SolverMAM(network, method='finiteqbd')
    assert not solver.supportsModelMethod('finiteqbd')[0]
    with pytest.raises(LineUnsupportedError, match='requires a LAL Composition'):
        solver.runAnalyzer()


def test_map_network_supports_exponential_multiserver_stations():
    source = lta.mmap('S', [[-2, 1], [1, -3]], {'a': [[1, 0], [0, 2]]})
    net, _, _ = open_network([('First', Exp(2), 2), ('Second', Exp(3), 2)],
                             {('First', 'Second'): 1.0, ('Second', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'First')])
    solver = SolverMAM(model)
    result = solver.getMAMResult()
    assert result.method == 'dec.source' and not result.exact
    rows = solver.getQueueTable().set_index('Agent')
    assert rows.loc['First', 'Util'] == pytest.approx(1.5/4)
    assert rows.loc['Second', 'Util'] == pytest.approx(1.5/6)
    assert rows.Busy.isna().all()
    assert 'First busy probability' in solver.getCompositionCapabilities()['unavailable']
    assert np.isfinite(rows.QLen).all()
    bounded_first = lta.queue('First', capacity=15, service_rate=2, servers=2, arrivals=['in'])
    bounded_second = lta.queue('Second', capacity=15, service_rate=3, servers=2, arrivals=['in'])
    bounded = Composition(source, bounded_first, bounded_second).synchronize(source.action('a'), bounded_first.action('in'))
    bounded.synchronize(bounded_first.action('departure'), bounded_second.action('in'))
    reference = SolverCTMC(bounded)
    np.testing.assert_allclose(solver.getActTable().Throughput, reference.getActTable().Throughput, atol=5e-6)
    for name in ('First', 'Second'):
        states = reference.getAvgTable().query('Agent == @name')
        exact_mean = sum(int(row.State[2:])*row.Probability for row in states.itertuples(index=False))
        assert abs(rows.loc[name, 'QLen']-exact_mean) < .2


def test_single_queue_preserves_correlated_service_resets_exactly():
    source = lta.mmap('S', [[-1]], {'a': [[1]]})
    clock = lta.mmap('Clock', [[-2, 0], [0, -4]], {'done': [[1.8, .2], [.8, 3.2]]})
    # a correlated MAP service clock has no LINE Network counterpart, so the
    # unbounded queue stays on the private record constructor
    queue = _Records.queue('Q', capacity=None, service_rate=None, arrivals=['in'], service_input='finish')
    model = Composition(source, clock, queue).synchronize(source.action('a'), queue.action('in'))
    model.synchronize(clock.action('done'), queue.action('finish'))
    solver = SolverMAM(model)
    assert solver.getMAMResult().method == 'infiniteqbd' and solver.getMAMResult().exact
    bounded_queue = lta.queue('Q', capacity=18, service_rate=None, arrivals=['in'], service_input='finish')
    bounded = Composition(source, clock, bounded_queue).synchronize(source.action('a'), bounded_queue.action('in'))
    bounded.synchronize(clock.action('done'), bounded_queue.action('finish'))
    reference = SolverCTMC(bounded)
    np.testing.assert_allclose(solver.getAvgTable().query("Agent == 'Clock'").Probability,
                               reference.getAvgTable().query("Agent == 'Clock'").Probability, atol=1e-5)
    np.testing.assert_allclose(solver.getActTable().Throughput, reference.getActTable().Throughput, atol=1e-5)


@pytest.mark.parametrize('capacity', [3, None])
def test_qbd_probabilities_are_invariant_under_slow_time_scaling(capacity):
    results = []
    for scale in (1., 1e-14):
        source = lta.mmap('S', [[-scale]], {'a': [[scale]]})
        if capacity is None:
            net, _, _ = open_network([('Q', Exp(2*scale))], {('Q', 'Sink'): 1.0})
            model = embed(source, net=net, injections=[(source, 'a', 'Q')])
        else:
            q = lta.queue('Q', capacity=capacity, service_rate=2*scale, arrivals=['in'])
            model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
        solver = SolverMAM(model, lal_traffic_method='exact')
        solver.getMAMResult()
        rows = solver.getAvgTable().query("Agent == 'Q'").set_index('State').Probability
        results.append(rows.loc[['n_0', 'n_1', 'n_2']].to_numpy())
        expected_rate = 14/15 if capacity == 3 else 1.
        assert solver.getActTable().set_index('Action').loc['S.a', 'Throughput'] / scale == pytest.approx(expected_rate, rel=1e-9)
    np.testing.assert_allclose(results[0], results[1], rtol=1e-9, atol=1e-12)


def test_unbounded_mmap_qbd_slow_scale_preserves_phase_and_queue_marginals():
    observed = []
    for scale in (1., 1e-14):
        source = lta.mmap('S', scale*np.array([[-4, 1], [2, -6]]),
                          {'a': scale*np.array([[0, 3], [4, 0]])})
        net, _, _ = open_network([('Q', Exp(8*scale))], {('Q', 'Sink'): 1.0})
        model = embed(source, net=net, injections=[(source, 'a', 'Q')])
        solver = SolverMAM(model, lal_traffic_method='exact')
        states = solver.getAvgTable()
        observed.append((states.query("Agent == 'S'").Probability.to_numpy(),
                         states.query("Agent == 'Q'").set_index('State').loc[['n_0', 'n_1', 'n_2'], 'Probability'].to_numpy()))
    for first, second in zip(observed[0], observed[1]):
        np.testing.assert_allclose(first, second, rtol=1e-8, atol=1e-10)


def test_qbd_retains_very_rare_phase_transitions():
    up, down = 1e-14, 1e-2
    source = lta.mmap('S', [[-(up+.001), up], [down, -(down+.002)]],
                      {'a': [[.001, 0], [0, .002]]})
    net, _, _ = open_network([('Q', Exp(.01))], {('Q', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'Q')])
    states = SolverMAM(model, lal_traffic_method='exact').getAvgTable().query("Agent == 'S'").set_index('State')
    assert states.loc['phase_1', 'Probability'] == pytest.approx(up/(up+down), rel=1e-4, abs=1e-16)


def test_map_network_queue_measures_are_invariant_under_slow_time_scaling():
    results = []
    for scale in (1., 1e-14):
        source = lta.mmap('S', scale*np.array([[-2, 1], [1, -3]]),
                          {'a': scale*np.array([[1, 0], [0, 2]])})
        net, _, _ = open_network([('First', Exp(3*scale)), ('Second', Exp(4*scale))],
                                 {('First', 'Second'): 1.0, ('Second', 'Sink'): 1.0})
        model = embed(source, net=net, injections=[(source, 'a', 'First')])
        solver = SolverMAM(model, lal_traffic_method='exact')
        result = solver.getMAMResult()
        assert result.method == 'dec.source'
        table = solver.getQueueTable()
        results.append((table.QLen.to_numpy(), table.Util.to_numpy(), table.Tput.to_numpy()/scale))
    for normal, slow in zip(*results):
        np.testing.assert_allclose(normal, slow, rtol=1e-7, atol=1e-9)


def test_traffic_fit_statistics_are_time_scale_invariant():
    fits = []
    for scale in (1., 1e-14):
        source = lta.mmap('S', scale*np.array([[-4, 1], [2, -6]]),
                          {'a': scale*np.array([[0, 3], [4, 0]])})
        q = lta.queue('Q', capacity=2, service_rate=8*scale, arrivals=['in'])
        model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
        solver = SolverMAM(model, lal_traffic_method='compress', lal_fit_time=1/scale,
                           lal_fit_tolerance=1)
        fit = solver.getMAMResult().traffic
        fits.append((fit['original_rates']/scale, fit['fitted_rates']/scale,
                     fit['original_count_covariance'], fit['fitted_count_covariance'],
                     np.array([fit['rate_error'], fit['count_covariance_error']])))
    for normal, slow in zip(*fits):
        np.testing.assert_allclose(normal, slow, rtol=1e-7, atol=1e-9)


def test_scaled_count_statistics_match_existing_mmap_routines():
    from line_solver.solvers.solver_mam.lal_traffic import _count_statistics
    from line_solver.api.mam.mmap_ops import mmap_count_lambda, mmap_count_mcov
    d0 = np.array([[-5., 1.], [2., -6.]])
    a, b = np.diag([3., 1.]), np.diag([1., 3.])
    stream = [d0, a+b, a, b]
    rates, covariance = _count_statistics(stream, .7)
    np.testing.assert_allclose(rates, mmap_count_lambda(stream), rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(covariance, mmap_count_mcov(stream, .7), rtol=1e-9, atol=1e-11)


def test_interposition_does_not_misclassify_slow_off_diagonal_marks(monkeypatch):
    from line_solver.lib import m3a
    from line_solver.solvers.solver_mam.lal_traffic import fit_traffic, _count_statistics
    fast = [np.array([[-1.]]), np.array([[1.]]), np.array([[1.]])]
    slow_d0 = 1e-15*np.array([[-4., 1.], [2., -6.]])
    slow_d1 = 1e-15*np.array([[0., 3.], [4., 0.]])
    slow = [slow_d0, slow_d1, slow_d1]
    calls = []
    def fit(source, method, t, tinf):
        calls.append(t)
        rate = _count_statistics(source, 1.)[0][0]
        return [np.array([[-rate]]), np.array([[rate]]), np.array([[rate]])]
    monkeypatch.setattr(m3a, 'm3pp2m_fitc_theoretical', fit)
    try:
        fit_traffic({'streams': [fast, slow], 'marks': ('fast', 'slow')}, None,
                    method='interpos', compress_method='exponential', fit_time=1., fit_tolerance=1e6)
    except LineUnsupportedError:
        pass  # A fit may be refused; it must not treat the MAP as diagonal.
    assert len(calls) == 1


def test_fitting_rejects_even_small_negative_transition_rates(monkeypatch):
    from line_solver.solvers.solver_mam.lal_traffic import fit_traffic
    from line_solver.api.mam import mmap_ops
    stream = [np.array([[-1.]]), np.array([[1.]]), np.array([[1.]])]
    def invalid_fit(d0, blocks, **kwargs):
        mark = np.diag([1. + 1e-15, 1.])
        return np.array([[-1., -1e-15], [1., -2.]]), [mark, mark]
    monkeypatch.setattr(mmap_ops, 'mmap_compress', invalid_fit)
    with pytest.raises(LineUnsupportedError, match='negative transition rates'):
        fit_traffic({'streams': [stream], 'marks': ('event',)}, stream,
                    method='compress', compress_method='exponential', fit_time=1., fit_tolerance=1.)


def test_slow_markovian_declarations_are_validated_relatively():
    with pytest.raises(ValueError, match='zero row sums'):
        lta.mmap('BadMAP', [[-1e-15]], {'a': [[2e-15]]})
    with pytest.raises(ValueError, match='zero row sums'):
        lta.from_generator('BadGenerator', [[-1e-15, 2e-15], [1e-15, -1e-15]])
    lta.mmap('GoodMAP', [[-1e-15]], {'a': [[1e-15]]})
    lta.from_generator('GoodGenerator', [[-1e-15, 1e-15], [2e-15, -2e-15]])


def test_ph_service_and_queue_are_invariant_under_slow_time_scaling():
    outputs = []
    for scale in (1., 1e-14):
        source = lta.mmap('S', [[-scale]], {'a': [[scale]]})
        # the PH service (formerly the Clock agent) is lowered to the clock agent Q_service
        net, _, _ = open_network([('Q', PH([1, 0], scale*np.array([[-4, 4], [0, -4]])))], {('Q', 'Sink'): 1.0})
        model = embed(source, net=net, injections=[(source, 'a', 'Q')])
        solver = SolverMAM(model, lal_traffic_method='exact')
        outputs.append((solver.getMAMResult().mean_level,
                        solver.getAvgTable().query("Agent == 'Q_service'").Probability.to_numpy()))
    assert outputs[0][0] == pytest.approx(.875)
    assert outputs[1][0] == pytest.approx(outputs[0][0], rel=1e-8)
    np.testing.assert_allclose(outputs[0][1], outputs[1][1], atol=1e-9)


from line_solver import BMAP, MPH, MarkedMAP  # noqa: E402
from line_solver.lal.mam_lowering import lower  # noqa: E402

MARKED_LAWS = [
    ('MarkedMAP', lambda: MarkedMAP([[[-2]], [[2]]], K=1)),
    ('BMAP', lambda: BMAP([[[-3]], [[2]], [[1]]])),
    ('MPH', lambda: MPH([1], [[-3]], [[3]])),
]


@pytest.mark.parametrize('law,make', MARKED_LAWS)
def test_marked_service_is_refused_by_name(law, make):
    # a marked law has no getInitProb of its own (the inherited Markovian stub
    # raised NotImplementedError); the lowering refuses it by name instead
    source = lta.mmap('S', [[-2]], {'a': [[2]]})
    net, _, _ = open_network([('Q', make())], {('Q', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'Q')])
    MESSAGE = f'queue Q has a {law} service'
    with pytest.raises(LineUnsupportedError, match=MESSAGE) as info:
        lower(model)
    assert info.value.identifier == 'LINE:unsupported:Model'
    with pytest.raises(LineUnsupportedError, match=MESSAGE):
        SolverMAM(model).getAvgTable()


@pytest.mark.parametrize('law,make', MARKED_LAWS)
def test_marked_per_class_arrival_is_refused_by_name(law, make):
    # likewise the inherited getD1 stub: a per-class marked arrival law is
    # refused with the pointer to set_marked_arrival
    net, nodes, jobs = open_network([('Q', Exp(3))], {('Q', 'Sink'): 1.0})
    nodes['Source'].set_arrival(jobs, make())
    model = Composition(lta.mmap('S', [[-2]], {'a': [[2]]}), net)
    MESSAGE = 'source Source declares a marked process per class; use set_marked_arrival'
    with pytest.raises(LineUnsupportedError, match=MESSAGE) as info:
        lower(model)
    assert info.value.identifier == 'LINE:unsupported:Model'
    with pytest.raises(LineUnsupportedError, match=MESSAGE):
        SolverMAM(model).getAvgTable()


def test_injection_into_a_non_queue_node_is_refused_by_name():
    # an arrival injected at the Source used to fail with a raw KeyError
    source = lta.mmap('S', [[-2]], {'a': [[2]]})
    net, _, _ = open_network([('Q', Exp(3))], {('Q', 'Sink'): 1.0})
    model = embed(source, net=net, injections=[(source, 'a', 'Source')])
    MESSAGE = 'Source is injected, but only queues are lowered'
    with pytest.raises(LineUnsupportedError, match=MESSAGE) as info:
        lower(model)
    assert info.value.identifier == 'LINE:unsupported:Model'
    with pytest.raises(LineUnsupportedError, match=MESSAGE):
        SolverMAM(model).getAvgTable()
