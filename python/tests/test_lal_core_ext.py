"""Core LAL extensions: immediate actions, priorities, functional rates, typed
variables, arrays, hiding, nesting and rewards. References are closed forms."""
import numpy as np
import pytest

from line_solver import SolverCTMC, SolverSSA
from line_solver.api.io.errors import LineUnsupportedError
from line_solver.lal import Agent, Composition

TOL = 1e-10


def test_immediate_branch_is_eliminated():
    # work -> (rate 2) -> choose (immediate, weights 1:3) -> a | b -> back at rate 1 / 3
    agent = Agent('A', states=['work', 'choose', 'a', 'b'], initial='work')
    agent.active('work', 'done', rate=2.0, target='choose')
    agent.immediate('choose', 'left', weight=1.0, target='a')
    agent.immediate('choose', 'right', weight=3.0, target='b')
    agent.active('a', 'back', rate=1.0, target='work')
    agent.active('b', 'back2', rate=3.0, target='work')
    comp = Composition(agent)
    struct = comp.get_struct()
    assert len(struct.states) == 3 and struct.vanishing_eliminated == 1
    solver = SolverCTMC(comp)
    # cycle: E[work]=1/2, then a w.p. 1/4 (mean 1), b w.p. 3/4 (mean 1/3); X = 1/(1/2+1/4+1/4)
    x = 1.0 / (0.5 + 0.25 * 1.0 + 0.75 / 3.0)
    assert solver.getAvgAct('A.done') == pytest.approx(x, abs=TOL)
    assert solver.getAvgAct('A.left') == pytest.approx(0.25 * x, abs=TOL)
    assert solver.getAvgAct('A.right') == pytest.approx(0.75 * x, abs=TOL)


def test_priority_preempts_lower_immediate():
    agent = Agent('A', states=['w', 'c', 'x', 'y'], initial='w')
    agent.active('w', 'go', rate=1.0, target='c')
    agent.immediate('c', 'low', weight=10.0, priority=0, target='x')
    agent.immediate('c', 'high', weight=1.0, priority=1, target='y')
    agent.active('x', 'r1', rate=1.0, target='w')
    agent.active('y', 'r2', rate=1.0, target='w')
    solver = SolverCTMC(Composition(agent))
    assert solver.getAvgAct('A.low') == pytest.approx(0.0, abs=TOL)
    assert solver.getAvgAct('A.high') == pytest.approx(solver.getAvgAct('A.go'), abs=TOL)


def test_immediate_cycle_is_refused():
    agent = Agent('A', states=['w', 'c', 'd'], initial='w')
    agent.active('w', 'go', rate=1.0, target='c')
    agent.immediate('c', 'x', target='d')
    agent.immediate('d', 'y', target='c')
    with pytest.raises(LineUnsupportedError, match='cycle'):
        SolverCTMC(Composition(agent)).getActTable()


def test_typed_variables_give_an_mm1k_queue():
    K, lam, mu = 4, 1.0, 2.0
    q = Agent('Q', vars={'n': range(0, K + 1)}, initial={'n': 0})
    q.command('arr', rate=lam, guard=lambda v: v['n'] < K, update=lambda v: {'n': v['n'] + 1})
    q.command('dep', rate=mu, guard=lambda v: v['n'] > 0, update=lambda v: {'n': v['n'] - 1})
    comp = Composition(q)
    comp.setReward('N', lambda view: view['Q'][0])
    solver = SolverCTMC(comp)
    rho = lam / mu
    p = np.array([rho ** n for n in range(K + 1)]); p /= p.sum()
    R, names = solver.getAvgReward()
    assert R[0] == pytest.approx(float(np.arange(K + 1) @ p), abs=TOL)
    assert solver.getAvgAct('Q.dep') == pytest.approx(lam * (1 - p[-1]), abs=TOL)


def test_functional_rate_reads_another_agent():
    # the server works at rate 2 only while the controller is on
    ctl = Agent('Ctl', states=['on', 'off'], initial='on')
    ctl.active('on', 'down', rate=1.0, target='off').active('off', 'up', rate=1.0, target='on')
    srv = Agent('Srv', states=['idle', 'busy'], initial='idle')
    srv.active('idle', 'start', rate=1.0, target='busy')
    srv.active('busy', 'finish', rate=lambda view: 2.0 if view['Ctl'] == 'on' else 0.0, target='idle')
    solver = SolverCTMC(Composition(ctl, srv))
    table = solver.getActTable()
    assert table['Throughput'].sum() > 0
    assert solver.getAvgAct('Srv.finish') == pytest.approx(solver.getAvgAct('Srv.start'), abs=TOL)


def test_arrays_hide_nest():
    proto = Agent('W', states=['a', 'b'], initial='a')
    proto.active('a', 'f', rate=1.0, target='b', label='flip').active('b', 'g', rate=1.0, target='a')
    w0, w1 = Agent.array(proto, 2)
    inner = Composition(w0)
    outer = Composition(w1).add(inner)
    outer.hide(w1.action('g'))
    table = SolverCTMC(outer).getActTable()
    assert 'flip[0]' in set(table['Action']) and 'flip[1]' in set(table['Action'])
    assert 'W_1.g' not in set(table['Action'])


def test_lal_file_immediate_matches_api():
    text = """
    agent A {
        state work, choose, a, b;
        initial work;
        work: (done, rate = 2) -> choose;
        choose: (left, immediate, weight = 1) -> a;
        choose: (right, immediate, weight = 3) -> b;
        a: (back, rate = 1) -> work;
        b: (back2, rate = 3) -> work;
    }
    """
    parsed = SolverCTMC(Composition.from_string(text)).getAvgAct('A.left')
    x = 1.0 / (0.5 + 0.25 * 1.0 + 0.75 / 3.0)
    assert parsed == pytest.approx(0.25 * x, abs=TOL)


def test_ssa_serial_handles_immediate_actions():
    agent = Agent('A', states=['work', 'choose', 'a', 'b'], initial='work')
    agent.active('work', 'done', rate=2.0, target='choose')
    agent.immediate('choose', 'left', weight=1.0, target='a')
    agent.immediate('choose', 'right', weight=3.0, target='b')
    agent.active('a', 'back', rate=1.0, target='work')
    agent.active('b', 'back2', rate=3.0, target='work')
    x = 1.0 / (0.5 + 0.25 * 1.0 + 0.75 / 3.0)
    est = SolverSSA(Composition(agent), samples=200000, seed=1).getAvgAct('A.left')
    assert est == pytest.approx(0.25 * x, rel=0.05)
    with pytest.raises(LineUnsupportedError):
        SolverSSA(Composition(agent), method='nrm', samples=1000, seed=1).getActTable()
