import numpy as np
import pytest

from line_solver import SolverCTMC
from line_solver.constants import EventType
from line_solver.distributions.continuous import Exp, Erlang
from line_solver.distributions.markovian import MAP, MarkedMAP
from line_solver.lal import Agent, Composition
from line_solver.solvers.solver_mam import SolverMAM

import lal_test_agents as lta


def test_line_objects_match_lal_helpers_and_refresh():
    # The LINE queue is embedded and fed by the hand MMAP Workload; its finite
    # capacity blocks the injected arrival at a full queue, as the former queue
    # agent did. Composition.refresh() re-reads the queue after it changes.
    net, nodes, jobs = lta.open_network([('Queue', Exp(6), 1, 2)], {('Queue', 'Sink'): 1.0},
                                        name='Example')
    queue = nodes['Queue']
    process = MarkedMAP([[[-5, 1], [2, -6]], [[3, 0], [0, 1]], [[1, 0], [0, 3]]])
    w = lta.from_marked_map('Workload', process, ['ordinary', 'control'])
    model = Composition(w, net)
    model.synchronize(w.action('ordinary'), model.action(queue, EventType.ARV, jobs))

    old_w = lta.mmap('Workload', [[-5, 1], [2, -6]],
                     {'ordinary': [[3, 0], [0, 1]], 'control': [[1, 0], [0, 3]]})
    old_q = lta.queue('Queue', capacity=2, service_rate=6, arrivals=['in'])
    expected = Composition(old_q, old_w).synchronize(old_w.action('ordinary'), old_q.action('in'))
    np.testing.assert_allclose(SolverCTMC(model).getAvgAct(queue, EventType.DEP, jobs),
                               SolverCTMC(expected).getAvgAct(old_q.action('departure')))

    queue.set_service(jobs, Exp(3))
    queue.set_capacity(3)
    model.refresh()
    old_q = lta.queue('Queue', capacity=3, service_rate=3, arrivals=['in'])
    expected = Composition(old_q, old_w).synchronize(old_w.action('ordinary'), old_q.action('in'))
    np.testing.assert_allclose(SolverCTMC(model).getAvgAct(queue, EventType.DEP, jobs),
                               SolverCTMC(expected).getAvgAct(old_q.action('departure')))


def test_line_queue_rejects_unsupported_and_wrong_owner():
    net, _, jobs = lta.open_network([('Queue', Exp(1))], {('Queue', 'Sink'): 1.0})
    _, other_nodes, _ = lta.open_network([('Other', Exp(1))], {('Other', 'Sink'): 1.0}, name='other')
    model = Composition(net)
    with pytest.raises(ValueError, match='has no node'):
        model.action(other_nodes['Other'], EventType.ARV, jobs)
    # SolverMAM lowers exponential service on c servers or PH service on one server only
    net, _, _ = lta.open_network([('Queue', Erlang(2, 2), 2)], {('Queue', 'Sink'): 1.0})
    ok, reason = SolverMAM(Composition(net)).supportsModelMethod('default')
    assert not ok
    assert 'Queue' in reason and 'service' in reason


def test_map_and_empty_composition():
    model = Composition()
    with pytest.raises(ValueError, match='one or more agents'):
        model.get_struct()
    model.add(lta.from_map('Source', MAP([[-2]], [[2]]), action='send'))
    assert 'Source.send' in model.get_struct().events
    with pytest.raises(ValueError, match='unique'):
        model.add(lta.from_map('Source', MAP([[-2]], [[2]])))
