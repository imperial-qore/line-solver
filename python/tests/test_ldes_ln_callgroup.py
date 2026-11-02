"""
Routed call groups (synch_call_rrobin, synch_call_jsq) in the LDES layered engine.

Two users with no think time each make exactly one call per cycle to a group of two
single-threaded targets of deterministic demand 1. Round robin and JSQ both send the
two users to different targets, so no call ever queues: each user cycles in 1, the
reference throughput is 2 and each target is busy all the time. The same calls
dispatched independently (probability 1/2 each, the ungrouped model) collide and
queue. With targets of demands 1 and 3, round robin splits the calls evenly while JSQ
favours the fast target.

Twin of the JAR test jline.solvers.ldes.LDESLayeredCallGroupTest and of the C++
cpp/tests/test_ldes_ln_callgroup.cpp.
"""

import pytest

from line_solver import (Activity, Det, Entry, Immediate, LayeredNetwork, Processor, SchedStrategy,
                         Task)
from line_solver.solvers import LDES

TOL = 1e-2


def _model(strategy, demand_b=1.0):
    m = LayeredNetwork('callgroup')
    PC = Processor(m, 'PC', float('inf'), SchedStrategy.INF)
    PA = Processor(m, 'PA', 1, SchedStrategy.FCFS)
    PB = Processor(m, 'PB', 1, SchedStrategy.FCFS)
    TC = Task(m, 'C', 2, SchedStrategy.REF).on(PC).set_think_time(Immediate())
    TA = Task(m, 'A', 1, SchedStrategy.FCFS).on(PA)
    TB = Task(m, 'B', 1, SchedStrategy.FCFS).on(PB)
    EC = Entry(m, 'EC').on(TC)
    EA = Entry(m, 'EA').on(TA)
    EB = Entry(m, 'EB').on(TB)
    AC = Activity(m, 'AC', Immediate()).on(TC).bound_to(EC)
    if strategy == 'rr':
        AC.synch_call_rrobin([EA, EB], 1.0)
    elif strategy == 'jsq':
        AC.synch_call_jsq([EA, EB], 1.0)
    else:
        AC.synch_call(EA, 0.5)
        AC.synch_call(EB, 0.5)
    Activity(m, 'AA', Det(1.0)).on(TA).bound_to(EA).replies_to(EA)
    Activity(m, 'AB', Det(demand_b)).on(TB).bound_to(EB).replies_to(EB)
    return m


def _solve(m):
    t = LDES(m, seed=23000, samples=20000).get_avg_table()
    return getattr(t, 'data', t).set_index('Node')


@pytest.mark.parametrize('strategy', ['rr', 'jsq'])
def test_grouped_calls_never_queue(strategy):
    t = _solve(_model(strategy))
    assert t.loc['EC', 'Tput'] == pytest.approx(2.0, rel=TOL)
    assert t.loc['EC', 'RespT'] == pytest.approx(1.0, rel=TOL)
    for p in ('PA', 'PB'):
        assert t.loc[p, 'Util'] == pytest.approx(1.0, rel=TOL)


def test_ungrouped_calls_queue():
    assert _solve(_model('none')).loc['EC', 'Tput'] < 1.9


def test_round_robin_splits_evenly_and_jsq_favours_the_fast_target():
    rr = _solve(_model('rr', 3.0))
    assert rr.loc['EA', 'Tput'] == pytest.approx(rr.loc['EB', 'Tput'], rel=TOL)
    jsq = _solve(_model('jsq', 3.0))
    assert jsq.loc['EA', 'Tput'] > 1.5 * jsq.loc['EB', 'Tput']
    assert jsq.loc['EC', 'Tput'] > rr.loc['EC', 'Tput']
