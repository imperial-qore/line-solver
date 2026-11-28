"""Finite LAL composition integration with SolverAG's CTMC path."""
import numpy as np
import pytest

from line_solver import SolverAG
from line_solver.api.io.errors import LineUnsupportedError
from line_solver.lal import Agent, Composition
from line_solver.lal._records import _Records

import lal_test_agents as lta


def handshake():
    producer = Agent('Producer', states=['ready', 'waiting'], initial='ready')
    producer.active('ready', 'send', rate=2, target='waiting')
    producer.passive('waiting', 'done', target='ready')
    server = Agent('Server', states=['idle', 'busy'], initial='idle')
    server.passive('idle', 'receive', target='busy')
    server.active('busy', 'complete', rate=3, target='idle')
    model = Composition(producer, server)
    model.synchronize(producer.action('send'), server.action('receive'))
    model.synchronize(server.action('complete'), producer.action('done'))
    return model, producer


def test_handshake_state_probabilities_and_actions():
    model, _ = handshake()
    solver = SolverAG(model)
    table = solver.getAvgTable().set_index(['Agent', 'State'])
    assert table.loc[('Producer', 'ready'), 'Probability'] == pytest.approx(.6)
    assert table.loc[('Producer', 'waiting'), 'Probability'] == pytest.approx(.4)
    assert table.loc[('Server', 'idle'), 'Probability'] == pytest.approx(.6)
    actions = solver.getActTable().set_index('Action')
    assert actions.loc['Producer.send', 'Throughput'] == pytest.approx(1.2)
    assert actions.loc['Server.complete', 'Throughput'] == pytest.approx(1.2)
    assert solver.getAGResult().method == 'ctmc'
    assert solver.getAvgTable().attrs['method'] == 'ctmc'
    assert SolverAG(model, method='ctmc').getAGResult().method == 'ctmc'


def test_file_and_programmatic_compositions_have_same_solver_result(tmp_path):
    from pathlib import Path
    example = Path(__file__).parents[1] / 'examples' / 'advanced' / 'lal' / 'handshake.lal'
    model = Composition.from_file(example)
    original, _ = handshake()
    # The fixture and the file have the same two active/passive interactions.
    a = SolverAG(original).getAvgTable()
    b = SolverAG(model).getAvgTable()
    np.testing.assert_allclose(a['Probability'], b['Probability'])
    np.testing.assert_allclose(SolverAG(original).getActTable()['Throughput'],
                               SolverAG(model).getActTable()['Throughput'])
    path = tmp_path / 'model.lal'
    path.write_text(example.read_text())
    assert Composition.from_string(path.read_text()).get_struct().states == model.get_struct().states


def test_transient_states_and_marked_self_events():
    a = Agent('A', states=['start', 'end'], initial='start')
    a.active('start', 'finish', rate=2, target='end')
    a.active('end', 'tick', rate=3, target='end')
    solver = SolverAG(Composition(a))
    table = solver.getAvgTable().set_index('State')
    assert table.loc['start', 'Probability'] == 0
    assert table.loc['end', 'Probability'] == 1
    assert solver.getActTable().set_index('Action').loc['A.tick', 'Throughput'] == 3


def test_mutation_recomputes_solver_results():
    model, producer = handshake()
    solver = SolverAG(model)
    assert 'Producer.tick' not in set(solver.getActTable()['Action'])
    producer.active('ready', 'tick', rate=4, target='ready')
    actions = solver.getActTable().set_index('Action')
    assert actions.loc['Producer.tick', 'Throughput'] == pytest.approx(2.4)


def test_multiple_reachable_closed_classes_use_initial_absorption_weights():
    a = Agent('A', states=['start', 'left', 'right'], initial='start')
    a.active('start', 'x', rate=1, target='left')
    a.active('start', 'y', rate=3, target='right')
    result = SolverAG(Composition(a)).getAvgTable().set_index('State')
    assert result.loc['start', 'Probability'] == 0
    assert result.loc['left', 'Probability'] == pytest.approx(.25)
    assert result.loc['right', 'Probability'] == pytest.approx(.75)


def test_explicit_rcat_method_is_not_misrepresented():
    model, _ = handshake()
    with pytest.raises(LineUnsupportedError, match='RCAT methods'):
        SolverAG(model, method='inapinf').getAvgTable()


def test_blocked_event_has_zero_throughput():
    a = Agent('A', states=['a'], initial='a').active('a', 'send', rate=2, target='a')
    b = Agent('B', states=['idle', 'ready'], initial='idle')
    b.passive('ready', 'receive', target='idle')
    model = Composition(a, b).synchronize(a.action('send'), b.action('receive'))
    assert SolverAG(model).getActTable().set_index('Action').loc['A.send', 'Throughput'] == 0


def test_state_space_limit_and_queueing_metric_refusal():
    agents = [Agent(f'A{i}', states=['a', 'b'], initial='a') for i in range(10)]
    for agent in agents:
        agent.active('a', 'flip', rate=1, target='b')
    with pytest.raises(LineUnsupportedError, match='reachable state space exceeds limit'):
        SolverAG(Composition(*agents)).getAvgTable()
    model, _ = handshake()
    with pytest.raises(LineUnsupportedError, match='Queueing-network averages'):
        SolverAG(model).getAvg()


def test_large_cartesian_product_with_one_reachable_state_is_supported():
    agents = [Agent(f'A{i}', states=['a', 'b'], initial='a') for i in range(15)]
    result = SolverAG(Composition(*agents)).getAGResult()
    assert len(result.states) == 1
    np.testing.assert_array_equal(result.probabilities, [1])


def test_mmap_shared_phase_and_marked_self_events():
    d0 = np.array([[-5., 1.], [2., -6.]])
    ordinary = np.diag([3., 1.])
    control = np.diag([1., 3.])
    workload = lta.mmap('Workload', d0, {'ordinary': ordinary, 'control': control})
    model = Composition(workload)
    compiled = model.get_struct()
    np.testing.assert_array_equal(compiled.generator, [[-1., 1.], [2., -2.]])
    np.testing.assert_array_equal(compiled.events['Workload.ordinary'], ordinary)
    np.testing.assert_array_equal(compiled.events['Workload.control'], control)
    solver = SolverAG(model)
    actions = solver.getActTable().set_index('Action')
    assert actions.loc['Workload.ordinary', 'Throughput'] == pytest.approx(7 / 3)
    assert actions.loc['Workload.control', 'Throughput'] == pytest.approx(5 / 3)


def test_mmap_file_and_api_are_equivalent():
    # the MMAP (D0 = [[-5, 1], [2, -6]], ordinary = diag(3, 1), control = diag(1, 3),
    # initial phase 1) declared transition by transition
    text = '''agent Workload {
      state phase_0, phase_1;
      initial phase_1;
      phase_0: (_phase, rate = 1) -> phase_1;
      phase_1: (_phase, rate = 2) -> phase_0;
      phase_0: (ordinary, rate = 3) -> phase_0;
      phase_1: (ordinary, rate = 1) -> phase_1;
      phase_0: (control, rate = 1) -> phase_0;
      phase_1: (control, rate = 3) -> phase_1;
    }'''
    file_model = Composition.from_string(text)
    source = lta.mmap('Workload', [[-5, 1], [2, -6]],
                      {'ordinary': [[3, 0], [0, 1]], 'control': [[1, 0], [0, 3]]}, initial=1)
    api_model = Composition(source)
    a, b = file_model.get_struct(), api_model.get_struct()
    assert a.initial == b.initial
    np.testing.assert_array_equal(a.generator, b.generator)
    assert a.events.keys() == b.events.keys()
    for label in a.events: np.testing.assert_array_equal(a.events[label], b.events[label])
    np.testing.assert_allclose(SolverAG(file_model).getAvgTable()['Probability'],
                               SolverAG(api_model).getAvgTable()['Probability'])


def test_line_marked_map_m3a_is_not_double_counted():
    from line_solver import MarkedMAP
    d0 = np.array([[-5., 1.], [2., -6.]])
    ordinary, control = np.diag([3., 1.]), np.diag([1., 3.])
    mmap = MarkedMAP([d0, ordinary + control, ordinary, control], K=2)
    source = lta.from_marked_map('W', mmap, ['ordinary', 'control'])
    compiled = Composition(source).get_struct()
    np.testing.assert_array_equal(compiled.events['W.ordinary'], ordinary)
    np.testing.assert_array_equal(compiled.events['W.control'], control)
    np.testing.assert_array_equal(compiled.generator, [[-1., 1.], [2., -2.]])
    with pytest.raises(ValueError, match='one distinct name'):
        lta.from_marked_map('W', mmap, ['only_one'])


@pytest.mark.parametrize('kind', ['map', 'mmpp'])
def test_line_map_intensity_matches_matrix_analytic_result(kind):
    from line_solver import MAP, MMPP2
    from line_solver.api.mam.map_analysis import map_lambda
    if kind == 'map':
        process = MAP([[-3, 1], [2, -4]], [[1, 1], [0.5, 1.5]])
    else:
        process = MMPP2(1, 4, 0.5, 2)
    model = Composition(lta.from_map('Source', process, action='request'))
    actual = SolverAG(model).getActTable().set_index('Action').loc['Source.request', 'Throughput']
    assert actual == pytest.approx(map_lambda(process.getD0(), process.getD1()))


def test_import_marked_source_process_from_network_struct():
    from line_solver import (Network, Source, Queue, Sink, OpenClass, SchedStrategy,
                             Exp, MarkedMAP)
    net = Network('marked')
    src, queue, sink = Source(net, 'src'), Queue(net, 'queue', SchedStrategy.FCFS), Sink(net, 'sink')
    first, second = OpenClass(net, 'first'), OpenClass(net, 'second')
    d0 = np.array([[-3., 1.], [2., -4.]])
    one = np.eye(2)
    src.set_marked_arrival(MarkedMAP([d0, one, one], K=2), [first, second])
    queue.set_service(first, Exp(4)); queue.set_service(second, Exp(4))
    routing = net.init_routing_matrix()
    for cls in (first, second):
        routing.set(cls, cls, src, queue, 1)
        routing.set(cls, cls, queue, sink, 1)
    net.link(routing)
    sn = net.get_struct()
    agent = lta.from_network_process('Source', sn, 0, 0, labels=['first', 'second'])
    events = Composition(agent).get_struct().events
    np.testing.assert_array_equal(events['Source.first'], one)
    np.testing.assert_array_equal(events['Source.second'], one)
    assert 'Source.arrival' not in events  # no duplicate aggregate event
    with pytest.raises(ValueError, match='first-mark carrier'):
        lta.from_network_process('Source', sn, 0, 1, labels=['first', 'second'])


def test_import_map_source_process_from_network_struct():
    from line_solver import Network, Source, Queue, Sink, OpenClass, SchedStrategy, Exp, MMPP2
    net = Network('map')
    src, queue, sink = Source(net, 'src'), Queue(net, 'queue', SchedStrategy.FCFS), Sink(net, 'sink')
    jobs = OpenClass(net, 'jobs')
    process = MMPP2(1, 4, 0.5, 2)
    src.set_arrival(jobs, process); queue.set_service(jobs, Exp(5))
    net.link(Network.serial_routing(src, queue, sink))
    agent = lta.from_network_process('Source', net.get_struct(), 0, 0, labels='request')
    expected = lta.from_map('Source', process, action='request')
    np.testing.assert_array_equal(Composition(agent).get_struct().generator,
                                  Composition(expected).get_struct().generator)
    np.testing.assert_array_equal(Composition(agent).get_struct().events['Source.request'],
                                  Composition(expected).get_struct().events['Source.request'])


def test_zero_mark_is_preserved_with_zero_throughput():
    # an all-zero mark is a zero-rate placeholder, which the public API cannot
    # declare, so the agent stays on the private record constructor
    source = _Records.mmap('W', [[-1]], {'live': [[1]], 'quiet': [[0]]})
    table = SolverAG(Composition(source)).getActTable().set_index('Action')
    assert table.loc['W.live', 'Throughput'] == 1
    assert table.loc['W.quiet', 'Throughput'] == 0


def test_random_initial_phase_preserves_closed_class_weights():
    source = lta.mmap('W', [[-1, 0], [0, -3]],
                      {'arrival': [[1, 0], [0, 3]]}, initial=[0.25, 0.75])
    solver = SolverAG(Composition(source))
    table = solver.getAvgTable().set_index('State')
    assert table.loc['phase_0', 'Probability'] == pytest.approx(0.25)
    assert table.loc['phase_1', 'Probability'] == pytest.approx(0.75)
    assert solver.getActTable().set_index('Action').loc['W.arrival', 'Throughput'] == pytest.approx(2.5)
    loaded = Composition.from_string('''agent W {
        state phase_0, phase_1;
        initial [0.25, 0.75];
        phase_0: (arrival, rate = 1) -> phase_0;
        phase_1: (arrival, rate = 3) -> phase_1;
    }''')
    np.testing.assert_array_equal(loaded.get_struct().initial_distribution, [0.25, 0.75])
    np.testing.assert_allclose(SolverAG(loaded).getAvgTable()['Probability'], table['Probability'])


def test_mmap_mark_synchronizes_without_splitting_carrier():
    workload = lta.mmap('W', [[-3, 1], [2, -4]],
                        {'arrival': [[2, 0], [0, 2]]})
    queue = Agent('Q', states=['empty', 'full'], initial='empty')
    queue.passive('empty', 'receive', target='full')
    queue.passive('full', 'receive', target='full')
    queue.active('full', 'serve', rate=3, target='empty')
    model = Composition(workload, queue).synchronize(workload.action('arrival'), queue.action('receive'))
    result = SolverAG(model).getAGResult()
    assert len(result.states) == 4
    assert np.sum(result.probabilities) == pytest.approx(1)
    assert SolverAG(model).getActTable().set_index('Action').loc['W.arrival', 'Throughput'] == pytest.approx(2)


@pytest.mark.parametrize('d0, marks', [
    ([[-1, -1], [0, -1]], {'a': [[2, 0], [0, 1]]}),
    ([[-1]], {'a': [[-1]]}),
    ([[-1]], {'a': [[0.5]]}),
    ([[-1]], {'_phase': [[1]]}),
])
def test_mmap_validation(d0, marks):
    with pytest.raises(ValueError):
        lta.mmap('W', d0, marks)


def rcat_example(modulated=False):
    if modulated:
        source = Agent('Source', states=['a', 'b'], initial='a')
        source.active('a', 'arrival', rate=2, target='b')
        source.active('b', 'reset', rate=1, target='a')
    else:
        source = lta.mmap('Source', [[-2]], {'arrival': [[2]]})
    receiver = Agent('Receiver', states=['idle', 'busy'], initial='idle')
    receiver.passive('idle', 'receive', target='busy')
    receiver.passive('busy', 'receive', target='idle')
    receiver.active('busy', 'service', rate=3, target='idle')
    model = Composition(source, receiver)
    return model.synchronize(source.action('arrival'), receiver.action('receive'))


@pytest.mark.parametrize('method', ['inap', 'inaprc'])
def test_finite_inaprc_product_form_matches_ctmc(method):
    model = rcat_example()
    solver = SolverAG(model, method=method, tol=1e-10)
    rcat = solver.getAGResult()
    exact = SolverAG(model).getAGResult()
    np.testing.assert_allclose(rcat.state_table['Probability'], exact.state_table['Probability'], atol=1e-9)
    np.testing.assert_allclose(rcat.action_table['Throughput'], exact.action_table['Throughput'], atol=1e-9)
    assert rcat.converged and rcat.rcat_residual < 1e-9
    assert rcat.method == method and not rcat.exact


def test_finite_inaprc_reports_nonproduct_residual():
    result = SolverAG(rcat_example(modulated=True), method='inaprc').getAGResult()
    assert result.converged and result.rcat_residual > 0.1 and not result.exact


def test_ag_diagnostics_report_local_reversed_rates_without_certifying():
    solver = SolverAG(rcat_example(modulated=True), method='inaprc', tol=1e-10)
    result = solver.getAGResult()
    diag = solver.getAGDiagnostics()
    assert diag['structural_conditions']['pairwise']
    assert diag['structural_conditions']['passive_always_enabled']
    assert not diag['product_form_certified']
    assert len(diag['actions']) == 1
    action = diag['actions'][0]
    assert action['action'] == 'Source.arrival'
    assert action['reversed_rate_residual'] > .1
    assert len(action['reversed_rates_by_state']) == 2
    assert result.state_table.attrs['product_form_certified'] is False


def test_ag_ctmc_diagnostic_matches_product_form_and_detects_error():
    good = SolverAG(rcat_example(), method='inaprc', tol=1e-12)
    comparison = good.getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']
    assert comparison['max_probability_error'] < 1e-10
    assert comparison['generator_residual'] < 1e-10
    assert comparison['numerical_comparison_only']
    bad = SolverAG(rcat_example(modulated=True), method='inaprc', tol=1e-12)
    comparison = bad.getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']
    assert comparison['max_probability_error'] > .01
    with pytest.raises(LineUnsupportedError, match='state space'):
        good.getAGDiagnostics(compare_ctmc=True, max_states=1)


def test_ag_capability_matches_structural_refusals():
    model, _ = handshake()
    solver = SolverAG(model)
    supported, reason = solver.supports_model_method('inaprc')
    assert not supported and 'enabled in every state' in reason
    with pytest.raises(LineUnsupportedError, match='enabled in every state'):
        SolverAG(model, method='inaprc').getAGResult()


def test_ag_default_reports_approximation_when_explicit_limit_reached(monkeypatch):
    import line_solver.solvers.solver_ag.lal_ctmc as backend
    def exceed(*args, **kwargs):
        raise LineUnsupportedError('test state limit', error_id='LINE:unsupported:StateSpace')
    monkeypatch.setattr(backend, 'solve_composition', exceed)
    model = rcat_example(modulated=True)
    solver = SolverAG(model, tol=1e-10)
    result = solver.getAGResult()
    assert result.method == 'inaprc' and not result.exact
    assert result.state_table.attrs['fallback_reason'] == 'test state limit'
    with pytest.raises(LineUnsupportedError, match='test state limit'):
        SolverAG(model, method='ctmc').getAGResult()


def test_ag_solver_recomputes_when_method_changes():
    solver = SolverAG(rcat_example())
    assert solver.getAGResult().method == 'ctmc'
    solver.options.method = 'inaprc'
    assert solver.getAGResult().method == 'inaprc'


def certified_rcat_model(asymmetry=0):
    a = Agent('A', states=['a', 'b'], initial='a')
    a.active('a', 'local', rate=1, target='b').active('b', 'local', rate=1, target='a')
    a.active('a', 'sync', rate=2, target='b').active('b', 'sync', rate=2 + asymmetry, target='a')
    b = Agent('B', states=['x', 'y'], initial='x')
    b.active('x', 'local', rate=3, target='y').active('y', 'local', rate=3, target='x')
    b.passive('x', 'receive', target='y').passive('y', 'receive', target='x')
    return Composition(a, b).synchronize(a.action('sync'), b.action('receive'))


def test_certified_rcat_matches_exact_joint_ctmc():
    model = certified_rcat_model()
    solver = SolverAG(model, method='rcat', tol=1e-10)
    result = solver.getAGResult()
    assert result.method == 'rcat' and result.exact and result.converged
    assert solver.getAGDiagnostics()['product_form_certified']
    np.testing.assert_allclose(result.state_table['Probability'], [.5, .5, .5, .5])
    comparison = solver.getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']
    assert comparison['max_probability_error'] < 1e-12
    assert comparison['generator_residual'] < 1e-12


def test_ag_default_uses_certificate_after_ctmc_limit(monkeypatch):
    import line_solver.solvers.solver_ag.lal_ctmc as backend
    def exceed(*args, **kwargs):
        raise LineUnsupportedError('test state limit', error_id='LINE:unsupported:StateSpace')
    monkeypatch.setattr(backend, 'solve_composition', exceed)
    solver = SolverAG(certified_rcat_model(), tol=1e-10)
    result = solver.getAGResult()
    assert result.method == 'rcat' and result.exact
    assert result.state_table.attrs['fallback_reason'] == 'test state limit'


def test_rcat_refuses_near_zero_residual_without_exact_certificate():
    model = certified_rcat_model(asymmetry=1e-10)
    with pytest.raises(LineUnsupportedError, match='could not be certified'):
        SolverAG(model, method='rcat', tol=1e-8).getAGResult()
    result = SolverAG(model, method='inaprc', tol=1e-8).getAGResult()
    assert result.rcat_residual < 1e-8 and not result.exact


def test_rcat_refuses_when_global_irreducibility_cannot_be_certified():
    a = Agent('A', states=['a', 'b'], initial='a')
    a.active('a', 'send', rate=2, target='b').active('b', 'send', rate=2, target='a')
    b = Agent('B', states=['x', 'y'], initial='x')
    b.passive('x', 'receive', target='y').passive('y', 'receive', target='x')
    model = Composition(a, b).synchronize(a.action('send'), b.action('receive'))
    with pytest.raises(LineUnsupportedError, match='Cartesian states are reachable'):
        SolverAG(model, method='rcat', tol=1e-10).getAGResult()


def test_rcat_certifies_with_global_reachability_when_autonomous_check_fails():
    model = rcat_example()
    solver = SolverAG(model, method='rcat', tol=1e-10)
    assert solver.getAGResult().exact
    assert solver.getAGDiagnostics()['irreducibility_proof'] == 'full_reachability'
    assert solver.getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']['max_probability_error'] < 1e-12


def test_certified_multi_party_synchronization_matches_ctmc():
    a = Agent('A', states=['a', 'b'], initial='a')
    a.active('a', 'local', rate=1, target='b').active('b', 'local', rate=1, target='a')
    a.active('a', 'send', rate=2, target='b').active('b', 'send', rate=2, target='a')
    targets = []
    for name in ('B', 'C'):
        b = Agent(name, states=['x', 'y'], initial='x')
        b.active('x', 'local', rate=3, target='y').active('y', 'local', rate=3, target='x')
        b.passive('x', 'receive', target='y').passive('y', 'receive', target='x')
        targets.append(b)
    model = Composition(a, *targets).synchronize(a.action('send'), *(b.action('receive') for b in targets))
    solver = SolverAG(model, method='rcat', tol=1e-10)
    assert solver.getAGResult().exact
    assert not solver.getAGDiagnostics()['structural_conditions']['pairwise']
    assert solver.getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']['max_probability_error'] < 1e-12


def test_multi_party_certificate_refuses_unchecked_cross_terms():
    a = Agent('A', states=['a', 'b'], initial='a')
    a.active('a', 'local', rate=1, target='b').active('b', 'local', rate=1, target='a')
    a.active('a', 'send', rate=2, target='b').active('b', 'send', rate=2, target='a')
    targets = []
    for name in ('B', 'C'):
        b = Agent(name, states=['x', 'y'], initial='x')
        b.active('x', 'local', rate=3, target='y').active('y', 'local', rate=3, target='x')
        b.passive('x', 'receive', target='y').passive('y', 'receive', target='y')
        targets.append(b)
    model = Composition(a, *targets).synchronize(a.action('send'), *(b.action('receive') for b in targets))
    assert not SolverAG(model, method='inaprc').getAGResult().exact
    with pytest.raises(LineUnsupportedError, match='multi-party balance'):
        SolverAG(model, method='rcat').getAGResult()


def test_dominated_minimum_lowering_certifies_and_matches_ctmc():
    a = Agent('A', states=['a', 'b'], initial='a')
    a.active('a', 'local', rate=1, target='b').active('b', 'local', rate=1, target='a')
    a.active('a', 'send', rate=2, target='b').active('b', 'send', rate=2, target='a')
    b = Agent('B', states=['x', 'y'], initial='x')
    b.active('x', 'local', rate=3, target='y').active('y', 'local', rate=3, target='x')
    b.active('x', 'send', rate=5, target='y').active('y', 'send', rate=5, target='x')
    model = Composition(a, b).synchronize_min(a.action('send'), b.action('send'))
    solver = SolverAG(model, method='rcat', tol=1e-10)
    assert solver.getAGResult().exact
    assert solver.getAGDiagnostics()['transformations'][0]['type'] == 'dominated_minimum'
    assert solver.getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']['max_probability_error'] < 1e-12
    assert list(solver.getActTable()['Action']) == ['A.local', 'A.send', 'B.local']


def test_minimum_lowering_preserves_label_when_later_supplier_is_bottleneck():
    a = Agent('A', states=['a', 'b'], initial='a')
    a.active('a', 'local', rate=1, target='b').active('b', 'local', rate=1, target='a')
    a.active('a', 'send', rate=5, target='b').active('b', 'send', rate=5, target='a')
    b = Agent('B', states=['x', 'y'], initial='x')
    b.active('x', 'local', rate=3, target='y').active('y', 'local', rate=3, target='x')
    b.active('x', 'send', rate=2, target='y').active('y', 'send', rate=2, target='x')
    model = Composition(a, b).synchronize_min(a.action('send'), b.action('send'))
    solver = SolverAG(model, method='rcat', tol=1e-10)
    assert solver.getAGResult().exact
    assert solver.getAGDiagnostics()['transformations'][0]['active'] == ('B', 'send')
    assert list(solver.getActTable()['Action']) == ['A.local', 'A.send', 'B.local']
    assert solver.getActTable().set_index('Action').loc['A.send', 'Throughput'] == pytest.approx(2)
    assert solver.getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']['max_probability_error'] < 1e-12


def test_nondominated_minimum_is_refused_for_ag_decomposition():
    a = Agent('A', states=['a', 'b'], initial='a')
    a.active('a', 'send', rate=2, target='b').active('b', 'send', rate=6, target='a')
    b = Agent('B', states=['x', 'y'], initial='x')
    b.active('x', 'send', rate=5, target='y').active('y', 'send', rate=5, target='x')
    model = Composition(a, b).synchronize_min(a.action('send'), b.action('send'))
    with pytest.raises(LineUnsupportedError, match='bottleneck'):
        SolverAG(model, method='inaprc').getAGResult()


def test_meanfield_uses_expected_minimum_not_minimum_of_means():
    a = Agent('A', states=['low', 'high'], initial='low')
    b = Agent('B', states=['low', 'high'], initial='low')
    for agent in (a, b):
        agent.active('low', 'phase', rate=1, target='high')
        agent.active('high', 'phase', rate=1, target='low')
        agent.active('low', 'send', rate=1, target='low')
        agent.active('high', 'send', rate=9, target='high')
    model = Composition(a, b).synchronize_min(a.action('send'), b.action('send'))
    solver = SolverAG(model, method='meanfield', tol=1e-10)
    result = solver.getAGResult()
    assert result.converged and not result.exact
    assert solver.getActTable().set_index('Action').loc['A.send', 'Throughput'] == pytest.approx(3)
    assert solver.getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']['max_probability_error'] < 1e-12


def test_meanfield_handles_passive_blocking():
    a = Agent('A', states=['ready'], initial='ready').active('ready', 'send', rate=2, target='ready')
    b = Agent('B', states=['idle', 'busy'], initial='idle')
    b.passive('idle', 'receive', target='busy').active('busy', 'service', rate=3, target='idle')
    model = Composition(a, b).synchronize(a.action('send'), b.action('receive'))
    solver = SolverAG(model, method='meanfield', tol=1e-9)
    table = solver.getAvgTable().set_index(['Agent', 'State'])
    assert table.loc[('B', 'idle'), 'Probability'] == pytest.approx(.6, abs=1e-8)
    assert solver.getActTable().set_index('Action').loc['A.send', 'Throughput'] == pytest.approx(1.2, abs=1e-8)
    assert not solver.getAGResult().exact


def test_meanfield_diagnostic_detects_marginal_error_on_closed_handshake():
    model, _ = handshake()
    solver = SolverAG(model, method='meanfield', tol=1e-10)
    comparison = solver.getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']
    # Conditioning the product on reachable states can hide wrong local
    # marginals, so the diagnostic must check those independently.
    assert comparison['max_probability_error'] < 1e-10
    assert comparison['max_marginal_error'] > .04


def test_meanfield_default_fallback_for_general_minimum(monkeypatch):
    import line_solver.solvers.solver_ag.lal_ctmc as backend
    def exceed(*args, **kwargs):
        raise LineUnsupportedError('test state limit', error_id='LINE:unsupported:StateSpace')
    monkeypatch.setattr(backend, 'solve_composition', exceed)
    a = Agent('A', states=['low', 'high'], initial='low')
    b = Agent('B', states=['low', 'high'], initial='low')
    for agent in (a, b):
        agent.active('low', 'phase', rate=1, target='high').active('high', 'phase', rate=1, target='low')
        agent.active('low', 'send', rate=1, target='low').active('high', 'send', rate=9, target='high')
    model = Composition(a, b).synchronize_min(a.action('send'), b.action('send'))
    result = SolverAG(model).getAGResult()
    assert result.method == 'meanfield' and not result.exact
    assert result.state_table.attrs['fallback_reason'] == 'test state limit'


def test_finite_inaprc_refuses_blocking():
    model, _ = handshake()
    with pytest.raises(LineUnsupportedError, match='enabled in every state'):
        SolverAG(model, method='inaprc').getAGResult()


def test_finite_inaprc_reports_nonconvergence():
    with pytest.warns(RuntimeWarning, match='did not converge'):
        result = SolverAG(rcat_example(modulated=True), method='inaprc', max_iter=1).getAGResult()
    assert not result.converged
    assert result.iterations == 1


def test_multi_party_event_is_atomic_and_weights_multiply():
    trigger = Agent('T', states=['t'], initial='t').active('t', 'fire', rate=4, target='t')
    left = Agent('L', states=['b', 'c'], initial='b')
    left.passive('b', 'take', target='b', weight=1).passive('b', 'take', target='c', weight=2)
    right = Agent('R', states=['x', 'y'], initial='x')
    right.passive('x', 'put', target='x', weight=1).passive('x', 'put', target='y', weight=3)
    model = Composition(trigger, left, right)
    model.synchronize(trigger.action('fire'), left.action('take'), right.action('put'))
    c = model.get_struct()
    row = c.events['T.fire'][c.initial]
    assert row[c.states.index(('t', 'b', 'x'))] == pytest.approx(1/3)
    assert row[c.states.index(('t', 'b', 'y'))] == pytest.approx(1)
    assert row[c.states.index(('t', 'c', 'x'))] == pytest.approx(2/3)
    assert row[c.states.index(('t', 'c', 'y'))] == pytest.approx(2)
    # L has no passive transition in c, so the whole event is blocked.
    assert c.events['T.fire'][c.states.index(('t', 'c', 'x'))].sum() == 0
    text = '''agent T { state t; initial t; t: (fire, rate = 4) -> t; }
      agent L { state b,c; initial b; b: (take, passive, weight = 1) -> b;
                b: (take, passive, weight = 2) -> c; }
      agent R { state x,y; initial x; x: (put, passive, weight = 1) -> x;
                x: (put, passive, weight = 3) -> y; }
      system { synchronize T.fire -> L.take, R.put; }'''
    np.testing.assert_allclose(Composition.from_string(text).get_struct().generator, c.generator)
    with pytest.raises(LineUnsupportedError, match='enabled in every state'):
        SolverAG(model, method='inaprc').getAGResult()


def test_finite_network_ctmc_import_preserves_generator_and_event_filters():
    from line_solver import Network, Queue, Delay, ClosedClass, Exp, SchedStrategy
    from line_solver.solvers.solver_ctmc.solver_ctmc import SolverCTMC
    net = Network('closed')
    delay, queue = Delay(net, 'Delay'), Queue(net, 'Queue', SchedStrategy.FCFS)
    jobs = ClosedClass(net, 'Jobs', 2, delay)
    delay.set_service(jobs, Exp(1)); queue.set_service(jobs, Exp(2))
    net.link(Network.serial_routing(delay, queue))
    original = SolverCTMC(net)
    generator, filters = original.getGenerator()
    model = lta.network_ctmc(net)
    compiled = model.get_struct()
    q = generator.toarray() if hasattr(generator, 'toarray') else generator
    np.testing.assert_allclose(compiled.generator, q)
    for i, matrix in enumerate(filters):
        dense = matrix.toarray() if hasattr(matrix, 'toarray') else matrix
        np.testing.assert_allclose(compiled.events[f'Network.event_{i}'], dense)
    np.testing.assert_array_equal(compiled.initial_distribution, original._network_init_distribution())
    assert model.source_sync is not None and len(model.source_sync) == len(filters)
    assert not model.source_truncated
    result = SolverAG(model).getAGResult()
    assert result.method == 'ctmc' and not result.truncated
    expected = np.asarray(original.getSteadyState()).ravel()
    reordered = [result.probabilities[result.states.index((f'state_{i}',))] for i in range(len(expected))]
    np.testing.assert_allclose(reordered, expected, atol=1e-12)


def test_open_network_import_requires_truncation_opt_in():
    from line_solver import Network, Source, Queue, Sink, OpenClass, Exp, SchedStrategy
    net = Network('open')
    source, queue, sink = Source(net, 'Source'), Queue(net, 'Queue', SchedStrategy.FCFS), Sink(net, 'Sink')
    jobs = OpenClass(net, 'Jobs')
    source.set_arrival(jobs, Exp(1)); queue.set_service(jobs, Exp(2))
    net.link(Network.serial_routing(source, queue, sink))
    with pytest.raises(ValueError, match='allow_truncation'):
        lta.network_ctmc(net)
    model = lta.network_ctmc(net, cutoff=3, allow_truncation=True)
    result = SolverAG(model).getAGResult()
    assert result.truncated and result.state_table.attrs['truncated']


def test_generator_import_rejects_overlapping_filters():
    with pytest.raises(ValueError, match='filters may overlap'):
        lta.from_generator('X', [[-1, 1], [1, -1]],
                           events={'a': [[0, 1], [0, 0]], 'b': [[0, 1], [0, 0]]})


def test_generator_import_keeps_unlabelled_rates_and_self_events():
    q = np.array([[-3., 3.], [2., -2.]])
    event = np.array([[5., 1.], [0., 0.]])
    model = Composition(lta.from_generator('X', q, events={'observed': event}, initial=[.2, .8]))
    compiled = model.get_struct()
    np.testing.assert_allclose(compiled.generator, q)
    np.testing.assert_allclose(compiled.events['X.observed'], event)
    np.testing.assert_allclose(compiled.events['X._internal'], [[0, 2], [2, 0]])
    np.testing.assert_allclose(compiled.initial_distribution, [.2, .8])


def test_bounded_queue_agents_match_closed_line_network():
    from line_solver import Network, Queue, Delay, ClosedClass, Exp, SchedStrategy
    from line_solver.solvers.solver_ctmc.solver_ctmc import SolverCTMC
    from line_solver.lang.sync import refresh_sync

    net = Network('closed_queues')
    delay, queue = Delay(net, 'Delay'), Queue(net, 'Queue', SchedStrategy.FCFS)
    jobs = ClosedClass(net, 'Jobs', 2, delay)
    delay.set_service(jobs, Exp(1)); queue.set_service(jobs, Exp(2))
    net.link(Network.serial_routing(delay, queue))
    line = SolverCTMC(net)
    q, events = line.getGenerator()
    rows, _ = line.getStateSpace()

    a = lta.queue('Delay', capacity=2, service_rate=1, servers=2,
                  initial=2, arrivals=['receive'])
    b = lta.queue('Queue', capacity=2, service_rate=2, arrivals=['receive'])
    model = Composition(a, b)
    model.synchronize(a.action('departure'), b.action('receive'))
    model.synchronize(b.action('departure'), a.action('receive'))
    compiled = model.get_struct()
    indices = [compiled.states.index((f'n_{int(row[0])}', f'n_{2-int(row[0])}')) for row in rows]
    np.testing.assert_allclose(compiled.generator[np.ix_(indices, indices)], q)
    for sync, expected in zip(refresh_sync(line._sn), events):
        label = ('Delay' if sync.active.node == 0 else 'Queue') + '.departure'
        np.testing.assert_allclose(compiled.events[label][np.ix_(indices, indices)], expected.toarray())
    result = SolverAG(model).getAGResult()
    assert len(result.states) == 3
    np.testing.assert_allclose([result.probabilities[result.states.index(compiled.states[i])] for i in indices],
                               np.asarray(line.getSteadyState()).ravel())


def test_queue_competing_senders_and_full_queue_blocking():
    a = lta.queue('A', capacity=1, service_rate=2, initial=1, arrivals=[])
    b = lta.queue('B', capacity=1, service_rate=3, initial=1, arrivals=[])
    target = lta.queue('Target', capacity=1, service_rate=1, arrivals=['from_a', 'from_b'])
    model = Composition(a, b, target)
    model.synchronize(a.action('departure'), target.action('from_a'))
    model.synchronize(b.action('departure'), target.action('from_b'))
    compiled = model.get_struct()
    both = compiled.states.index(('n_1', 'n_1', 'n_0'))
    a_sent = compiled.states.index(('n_0', 'n_1', 'n_1'))
    b_sent = compiled.states.index(('n_1', 'n_0', 'n_1'))
    assert compiled.generator[both, a_sent] == 2
    assert compiled.generator[both, b_sent] == 3
    full = compiled.states.index(('n_1', 'n_1', 'n_1'))
    assert compiled.events['A.departure'][full].sum() == 0
    assert compiled.events['B.departure'][full].sum() == 0


def test_queue_routing_and_validation():
    queue = lta.queue('Q', capacity=3, service_rate=2, servers=2,
                      arrivals=['receive'], departures={'left': .25, 'right': .75})
    source = Agent('Source', states=['s'], initial='s').active('s', 'send', rate=1, target='s')
    compiled = Composition(queue, source)
    compiled.synchronize(source.action('send'), queue.action('receive'))
    struct = compiled.get_struct()
    n2 = struct.states.index(('n_2', 's'))
    n1 = struct.states.index(('n_1', 's'))
    assert struct.events['Q.left'][n2, n1] == 1
    assert struct.events['Q.right'][n2, n1] == 3
    with pytest.raises(ValueError, match='sum to one'):
        lta.queue('Q', capacity=1, service_rate=1, arrivals=[], departures={'out': .5})
    with pytest.raises(ValueError, match='distinct'):
        lta.queue('Q', capacity=1, service_rate=1, arrivals=['departure'])


@pytest.mark.parametrize('method', ['default', 'ctmc', 'inap', 'inaprc', 'rcat', 'meanfield', 'grouped'])
def test_support_query_refuses_unbounded_queue_instead_of_raising(method):
    source = lta.mmap('S', [[-2]], {'a': [[2]]})
    # an unbounded queue record now arises only inside SolverMAM's lowering; the
    # refusal is checked on the private record constructor
    q = _Records.queue('Q', capacity=None, service_rate=3, arrivals=['in'])
    model = Composition(source, q).synchronize(source.action('a'), q.action('in'))
    ok, reason = SolverAG(model).supportsModelMethod(method)
    assert not ok
    assert 'unbounded queue' in reason


def test_ctmc_comparison_reports_product_mass_on_unreachable_states():
    # The conditioned errors match the CTMC to rounding on the closed
    # handshake, yet half of the product's mass sits on unreachable states.
    model, _ = handshake()
    comparison = SolverAG(model, method='meanfield', tol=1e-10).getAGDiagnostics(compare_ctmc=True)['ctmc_comparison']
    assert comparison['total_variation'] < 1e-10
    assert comparison['unreachable_product_mass'] == pytest.approx(1 - comparison['reachable_product_mass'])
    assert comparison['unreachable_product_mass'] > .4
    assert comparison['unconditioned_total_variation'] >= comparison['unreachable_product_mass'] / 2
