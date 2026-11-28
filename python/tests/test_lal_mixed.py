"""Mixed compositions: a standard Network joined to hand-declared agents.

A hand agent may inject arrivals of an open class into a node of an embedded
Network, or join a node's events as a passive participant (observer or gate).
"""
import numpy as np
import pytest

from line_solver import (ClosedClass, Delay, Disabled, Exp, MAP, Network, OpenClass, Queue,
                         SchedStrategy, Sink, SolverCTMC, Source)
from line_solver.api.io.errors import LineInputError, LineUnsupportedError
from line_solver.constants import EventType
from line_solver.lal import Agent, Composition

TOL = 1e-8
D0 = [[-3.0, 1.0], [0.5, -2.5]]
D1 = [[1.5, 0.5], [1.0, 1.0]]


def _open_queue(arrival):
    net = Network('net')
    source, queue, sink = Source(net, 'Src'), Queue(net, 'Q', SchedStrategy.FCFS), Sink(net, 'Snk')
    jobs = OpenClass(net, 'Jobs')
    source.set_arrival(jobs, arrival)
    queue.set_service(jobs, Exp(4.0))
    net.link(Network.serial_routing(source, queue, sink))
    return net, queue, jobs


def _hand_map_source():
    src = Agent('Src2', states=['p0', 'p1'], initial='p0')
    for i, a in enumerate(('p0', 'p1')):
        for j, b in enumerate(('p0', 'p1')):
            if i != j and D0[i][j] > 0:
                src.active(a, 'phase', rate=D0[i][j], target=b)
            if D1[i][j] > 0:
                src.active(a, 'arr', rate=D1[i][j], target=b)
    return src


def test_hand_map_source_matches_line_source():
    ref_net, ref_q, ref_jobs = _open_queue(MAP(np.array(D0), np.array(D1)))
    ref = SolverCTMC(Composition().add(ref_net, cutoff=5))

    net, queue, jobs = _open_queue(Disabled())
    src = _hand_map_source()
    comp = Composition(src).add(net, cutoff=5)
    comp.synchronize(src.action('arr'), comp.action(queue, EventType.ARV, jobs))
    lal = SolverCTMC(comp)
    assert lal.getAvgAct(queue, EventType.DEP, jobs) == pytest.approx(
        ref.getAvgAct(ref_q, EventType.DEP, ref_jobs), abs=TOL)
    # every injected arrival is an event of the hand source
    assert lal.getAvgAct(src.action('arr')) == pytest.approx(
        lal.getAvgAct(queue, EventType.ARV, jobs), abs=TOL)


def _closed():
    net = Network('closed')
    delay = Delay(net, 'Think')
    queue = Queue(net, 'Server', SchedStrategy.FCFS)
    jobs = ClosedClass(net, 'Jobs', 2, delay)
    delay.set_service(jobs, Exp(1.0))
    queue.set_service(jobs, Exp(2.0))
    net.link(Network.serial_routing(delay, queue))
    return net, delay, queue, jobs


def test_always_enabled_observer_changes_nothing():
    net, delay, queue, jobs = _closed()
    base = SolverCTMC(Composition(net)).getAvgAct(queue, EventType.DEP, jobs)
    obs = Agent('Counter', states=['c'], initial='c').passive('c', 'tick', target='c')
    comp = Composition(net, obs)
    comp.synchronize(comp.action(queue, EventType.DEP, jobs), obs.action('tick'))
    assert SolverCTMC(comp).getAvgAct(queue, EventType.DEP, jobs) == pytest.approx(base, abs=TOL)


def test_gate_blocks_departures_while_closed():
    net, delay, queue, jobs = _closed()
    gate = Agent('Gate', states=['open', 'shut'], initial='open')
    gate.passive('open', 'pass', target='open')
    gate.active('open', 'close', rate=1.0, target='shut')
    gate.active('shut', 'reopen', rate=1.0, target='open')
    comp = Composition(net, gate)
    comp.synchronize(comp.action(queue, EventType.DEP, jobs), gate.action('pass'))
    gated = SolverCTMC(comp).getAvgAct(queue, EventType.DEP, jobs)
    free = SolverCTMC(Composition(net)).getAvgAct(queue, EventType.DEP, jobs)
    assert 0 < gated < free


def test_injection_into_closed_class_is_refused():
    net, delay, queue, jobs = _closed()
    src = Agent('S', states=['s'], initial='s').active('s', 'go', rate=1.0, target='s')
    comp = Composition(src, net)
    with pytest.raises(LineInputError, match='closed class'):
        comp.synchronize(src.action('go'), comp.action(queue, EventType.ARV, jobs))


def test_minimum_with_node_action_is_refused():
    net, delay, queue, jobs = _closed()
    a = Agent('A', states=['a'], initial='a').active('a', 'x', rate=1.0, target='a')
    b = Agent('B', states=['b'], initial='b').active('b', 'y', rate=1.0, target='b')
    comp = Composition(a, b, net)
    comp.synchronize_min(a.action('x'), b.action('y'))
    with pytest.raises((ValueError, LineUnsupportedError)):
        comp.synchronize(comp.action(queue, EventType.DEP, jobs), a.action('x'))
