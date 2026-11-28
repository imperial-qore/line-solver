"""Embedded LINE models in a LAL composition reproduce SolverCTMC exactly.

Each LINE model is solved twice: by SolverCTMC on the model itself, and by
SolverCTMC on ``Composition(model)``, where every node is an agent whose
actions are keyed ``(node, EventType, class | mode)``. The embedded agents read
LINE's own sync-action generator (``api/solvers/ctmc/handler.py``), so node
action throughputs must equal the station throughputs and the rewards built
from node states must equal the mean queue lengths.
"""
import numpy as np
import pytest

from line_solver import (ClassSwitch, ClosedClass, Delay, Erlang, Exp, Network, OpenClass, Place,
                         Queue, SchedStrategy, Sink, SolverCTMC, Source, Transition)
from line_solver.api.io.errors import LineUnsupportedError
from line_solver.constants import EventType
from line_solver.lal import Composition
from line_solver.lang.processes import MarkovChain, MarkovProcess

TOL = 1e-8


def _tput(solver, station_index, class_index):
    return float(np.asarray(solver.getAvgTput())[station_index, class_index])


def _qlen(solver, station_index, class_index):
    return float(np.asarray(solver.getAvgQLen())[station_index, class_index])


def _closed(service=None):
    net = Network('closed')
    delay = Delay(net, 'Think')
    queue = Queue(net, 'Server', SchedStrategy.FCFS)
    jobs = ClosedClass(net, 'Jobs', 3, delay)
    delay.set_service(jobs, Exp(1.0))
    queue.set_service(jobs, service if service is not None else Exp(2.0))
    net.link(Network.serial_routing(delay, queue))
    return net, delay, queue, jobs


@pytest.mark.parametrize('service', [Exp(2.0), Erlang.fit_mean_and_order(0.5, 3)])
def test_closed_network_throughput_and_qlen(service):
    net, delay, queue, jobs = _closed(service)
    ref = SolverCTMC(net)
    comp = Composition(net)
    comp.setReward('QServer', lambda v: v.jobs('closed', 'Server'))
    lal = SolverCTMC(comp)
    assert lal.getAvgAct(queue, EventType.DEP, jobs) == pytest.approx(_tput(ref, 1, 0), abs=TOL)
    assert lal.getAvgAct(delay, EventType.DEP, jobs) == pytest.approx(_tput(ref, 0, 0), abs=TOL)
    # a departure from the delay is an arrival at the server: same event, two rows
    assert lal.getAvgAct(queue, EventType.ARV, jobs) == pytest.approx(
        lal.getAvgAct(delay, EventType.DEP, jobs), abs=TOL)
    R, names = lal.getAvgReward()
    assert names == ['QServer']
    assert R[0] == pytest.approx(_qlen(ref, 1, 0), abs=1e-7)


def test_lookup_forms_agree():
    net, delay, queue, jobs = _closed()
    comp = Composition(net)
    lal = SolverCTMC(comp)
    by_objects = lal.getAvgAct(queue, EventType.DEP, jobs)
    by_names = lal.getAvgAct('Server', EventType.DEP, 'Jobs')
    by_ref = lal.getAvgAct(comp.action(queue, EventType.DEP, jobs))
    by_label = lal.getAvgAct('Server.DEP[Jobs]')
    by_family = lal.getAvgAct('Server.DEP[*]')
    assert by_objects == by_names == by_ref == by_label == pytest.approx(by_family)


def test_open_network_with_cutoff():
    net = Network('open')
    source, queue, sink = Source(net, 'Src'), Queue(net, 'Q', SchedStrategy.FCFS), Sink(net, 'Snk')
    jobs = OpenClass(net, 'Jobs')
    source.set_arrival(jobs, Exp(1.0))
    queue.set_service(jobs, Exp(2.0))
    net.link(Network.serial_routing(source, queue, sink))
    ref = SolverCTMC(net, cutoff=6)
    lal = SolverCTMC(Composition().add(net, cutoff=6))
    assert lal.getAvgAct(queue, EventType.DEP, jobs) == pytest.approx(_tput(ref, 1, 0), abs=TOL)
    # the departure path ends in the Sink, which is a node agent of its own
    assert lal.getAvgAct(sink, EventType.ARV, jobs) == pytest.approx(_tput(ref, 1, 0), abs=TOL)


def test_class_switch_node_is_an_agent():
    net = Network('switch')
    delay = Delay(net, 'Think')
    queue = Queue(net, 'Server', SchedStrategy.PS)
    a = ClosedClass(net, 'A', 2, delay)
    b = ClosedClass(net, 'B', 0, delay)
    cs = ClassSwitch(net, 'CS')
    cs.set_class_switching_matrix(np.array([[0.0, 1.0], [1.0, 0.0]]))
    for cls, rate in ((a, 1.0), (b, 2.0)):
        delay.set_service(cls, Exp(rate))
        queue.set_service(cls, Exp(3.0))
    routing = net.init_routing_matrix()
    for cls in (a, b):
        routing.set(cls, cls, delay, cs, 1.0)
        routing.set(cls, cls, cs, queue, 1.0)
        routing.set(cls, cls, queue, delay, 1.0)
    net.link(routing)
    ref = SolverCTMC(net)
    lal = SolverCTMC(Composition(net))
    # an A job leaving the delay crosses the switch and arrives at the server as B
    assert lal.getAvgAct(cs, EventType.ARV, a) == pytest.approx(lal.getAvgAct(delay, EventType.DEP, a), abs=TOL)
    assert lal.getAvgAct(cs, EventType.DEP, b) == pytest.approx(lal.getAvgAct(cs, EventType.ARV, a), abs=TOL)
    assert lal.getAvgAct(queue, EventType.DEP, b) == pytest.approx(_tput(ref, 1, 1), abs=TOL)


def test_petri_net_fire_and_marking():
    m = Network('spn')
    p1, p2 = Place(m, 'P1'), Place(m, 'P2')
    t1, t2 = Transition(m, 'T1'), Transition(m, 'T2')
    jc = ClosedClass(m, 'C', 2, p1, 0)
    for T, name, rate, src, dst in ((t1, 'm1', 3.0, p1, p2), (t2, 'm2', 4.0, p2, p1)):
        md = T.addMode(name)
        T.setDistribution(md, Exp(rate))
        T.setEnablingConditions(md, jc, src, 1)
        T.setFiringOutcome(md, jc, dst, 1)
    R = m.initRoutingMatrix()
    R.set(jc, jc, p1, t1, 1.0); R.set(jc, jc, t1, p2, 1.0)
    R.set(jc, jc, p2, t2, 1.0); R.set(jc, jc, t2, p1, 1.0)
    m.link(R)
    ref = SolverCTMC(m).getAvgTable()
    qref = {str(r.Station): float(r.QLen) for r in ref.itertuples()}
    comp = Composition(m)
    comp.setReward('P1', lambda v: v.jobs('spn', 'P1'))
    lal = SolverCTMC(comp)
    R_, _ = lal.getAvgReward()
    assert R_[0] == pytest.approx(qref['P1'], abs=1e-7)
    # every firing of T1 moves one token, so FIRE balances between the two modes
    assert lal.getAvgAct(t1, EventType.FIRE, mode='m1') == pytest.approx(
        lal.getAvgAct(t2, EventType.FIRE, mode='m2'), abs=1e-8)


def test_markov_process_and_chain():
    q = np.array([[-3.0, 2.0, 1.0], [1.0, -1.0, 0.0], [0.0, 4.0, -4.0]])
    mp = MarkovProcess(q)
    lal = SolverCTMC(Composition(mp))
    pi = np.linalg.lstsq(np.vstack([q.T, np.ones(3)]), np.r_[np.zeros(3), 1.0], rcond=None)[0]
    flow = pi[0] * 2.0
    assert lal.getAvgAct('MarkovProcess.T[0->1]') == pytest.approx(flow, abs=1e-8)

    P = np.array([[0.5, 0.5], [0.2, 0.8]])
    chain = SolverCTMC(Composition(MarkovChain(P)))
    table = chain.getActTable()
    assert table.attrs.get('time') == 'discrete'
    # per-step frequency of 0 -> 1 is pi_0 * P(0,1), with pi = (2/7, 5/7)
    assert chain.getAvgAct('MarkovChain.T[0->1]') == pytest.approx(2.0 / 7.0 * 0.5, abs=1e-10)


def _mm1_stage(name, lam, mu):
    net = Network(name)
    source, queue, sink = Source(net, 'Src'), Queue(net, 'Q', SchedStrategy.FCFS), Sink(net, 'Snk')
    jobs = OpenClass(net, 'C')
    source.set_arrival(jobs, Exp(lam))
    queue.set_service(jobs, Exp(mu))
    net.link(Network.serial_routing(source, queue, sink))
    return net


def _open_environment(reset_ab, reset_ba):
    from line_solver.environment import Environment
    env = Environment('E', 2)
    env.add_stage(0, 'A', 'UP', _mm1_stage('A', 1.0, 2.0))
    env.add_stage(1, 'B', 'DOWN', _mm1_stage('B', 0.5, 3.0))
    env.add_transition(0, 1, Exp(0.3), reset_ab)
    env.add_transition(1, 0, Exp(0.7), reset_ba)
    return env


def test_clear_reset_on_open_environment_stages():
    # In the queue-length map a reset reads, a Source row is 0 (LINE's QN
    # table, and the q SolverENV hands resetFun), not the +Inf sentinel of the
    # Source state, so 'clear' empties the queue and keeps the Source as it is.
    # It used to find no destination state on any open stage.
    from line_solver.environment import Environment
    clear, name = Environment.resolve_reset_policy('clear')
    assert name == 'clear'
    N, lam, mu, alpha = 4, (1.0, 0.5), (2.0, 3.0), (0.3, 0.7)
    comp = Composition().add(_open_environment(clear, clear), cutoff=N)
    comp.setReward('QLen', lambda v: v.jobs('E', 'Q'))
    lal = SolverCTMC(comp)
    (qlen,), _ = lal.getAvgReward()
    # exact reference: the CTMC on (stage, n), n <= N, in which a stage switch
    # at rate alpha_e moves (e, n) to (1-e, 0)
    idx = lambda e, n: e * (N + 1) + n
    Q = np.zeros((2 * (N + 1), 2 * (N + 1)))
    for e in range(2):
        for n in range(N + 1):
            if n < N:
                Q[idx(e, n), idx(e, n + 1)] += lam[e]
            if n > 0:
                Q[idx(e, n), idx(e, n - 1)] += mu[e]
            Q[idx(e, n), idx(1 - e, 0)] += alpha[e]
    np.fill_diagonal(Q, -Q.sum(axis=1))
    pi = np.linalg.lstsq(np.vstack([Q.T, np.ones(len(Q))]), np.r_[np.zeros(len(Q)), 1.0], rcond=None)[0]
    assert qlen == pytest.approx(sum(pi[idx(e, n)] * n for e in range(2) for n in range(N + 1)), abs=1e-8)
    assert lal.getAvgAct('E.Q.DEP[C]') == pytest.approx(
        sum(pi[idx(e, n)] * mu[e] for e in range(2) for n in range(1, N + 1)), abs=1e-8)
    assert lal.getAvgAct('E.Env.STAGE[0->1]') == pytest.approx(alpha[0] * alpha[1] / sum(alpha), abs=1e-8)
    # the entry law of every stage switch puts the queue at 0 with probability
    # 1, and the Source keeps its state
    emb = next(a.embedded for a in comp._model().agents.values() if a.embedded is not None)
    nets = emb._stage_nets()
    src_isf = int(nets[0].sn.nodeToStateful[int(nets[0].sn.stationToNode[0])])
    switches = 0
    for s in range(len(emb.state_list)):
        _, x = emb.state_list[s]
        e = emb.stage_of(s)
        for t, keys, rate, _ in emb.outgoing(s):
            if not any(k.event == EventType.STAGE for k in keys):
                continue
            switches += 1
            h = emb.stage_of(t)
            y = emb.state_list[t][1]
            assert h == 1 - e
            q, _ = emb._queue_lengths(nets[h], y)
            assert np.array_equal(q, np.zeros_like(q))
            assert int(nets[h].hashed[y, src_isf]) == int(nets[e].hashed[x, src_isf])
    assert switches == 2 * (N + 1)


def test_queue_reset_writing_a_source_row_is_refused():
    # a Source row reads 0 in the queue-length map; a reset that writes a
    # nonzero value there asks for a state no stage has
    def fill_source(q):
        out = np.zeros_like(q)
        out[0, :] = 1.0
        return out
    comp = Composition().add(_open_environment(fill_source, fill_source), cutoff=3)
    with pytest.raises(LineUnsupportedError, match='no state with the queue lengths') as info:
        SolverCTMC(comp).getActTable()
    assert info.value.identifier == 'LINE:unsupported:Model'
