"""
Processor speed factors (Processor.setSpeedFactor, lqnx speed-factor).

A processor of speed factor s serves its activities' host demands s times faster,
as lqns reads the attribute. getStruct applies it to the host demands, so every
solver of the struct sees it: a model whose processor has speed s and demand d must
solve as the same model at speed 1 with demand d/s. SolverLN must agree to its own
tolerance; LDES draws the rate-scaled demands from the same streams, so its sample
path is the same one up to rounding. writeXML must carry the factor to lqns.

Twin of the JAR test jline.solvers.ln.LayeredSpeedFactorTest and of the C++
cpp/tests/test_lqn_speed_factor.cpp.
"""

import xml.etree.ElementTree as ET

import numpy as np
import pytest

from line_solver import (Activity, Entry, Erlang, Exp, Immediate, LayeredNetwork, Processor,
                         SchedStrategy, Task)
from line_solver.solvers import LDES, LN

TOL = 1e-6


def _model(demand, speed, erlang=False):
    m = LayeredNetwork('speed')
    PC = Processor(m, 'PC', float('inf'), SchedStrategy.INF)
    P = Processor(m, 'P', 2, SchedStrategy.PS)
    if speed != 1.0:
        P.setSpeedFactor(speed)
    TC = Task(m, 'C', 4, SchedStrategy.REF).on(PC).set_think_time(Exp.fit_mean(1.0))
    T = Task(m, 'T', 4, SchedStrategy.FCFS).on(P)
    EC = Entry(m, 'EC').on(TC)
    E = Entry(m, 'E').on(T)
    Activity(m, 'AC', Immediate()).on(TC).bound_to(EC).synch_call(E, 1)
    dist = Erlang.fit_mean_and_scv(demand, 0.25) if erlang else Exp.fit_mean(demand)
    Activity(m, 'A', dist).on(T).bound_to(E).replies_to(E)
    return m


def _frame(table):
    return getattr(table, 'data', table).set_index('Node')


def _same(ref, t, tol, what):
    for n in ('T', 'EC'):
        assert t.loc[n, 'Tput'] == pytest.approx(ref.loc[n, 'Tput'], rel=tol), '%s Tput of %s' % (what, n)
    assert t.loc['EC', 'RespT'] == pytest.approx(ref.loc['EC', 'RespT'], rel=tol), what + ' RespT of EC'
    assert t.loc['P', 'Util'] == pytest.approx(ref.loc['P', 'Util'], rel=tol), what + ' Util of P'


def test_struct_divides_the_demand_by_speed():
    m = _model(1.0, 2.0, erlang=True)
    lsn = m.getStruct()
    a = list(np.asarray(lsn.names).ravel()).index('A')
    assert lsn.hostdem[a] == pytest.approx(0.5)
    assert lsn.hostdem_proc[a].getMean() == pytest.approx(0.5)
    assert lsn.hostdem_scv[a] == pytest.approx(0.25)


def test_solver_ln_honours_speed_factor():
    ref = _frame(LN(_model(0.5, 1.0)).get_avg_table())
    for speed in (2.0, 0.5):
        _same(ref, _frame(LN(_model(0.5 * speed, speed)).get_avg_table()), TOL, 'LN speed %g' % speed)


def test_ldes_honours_speed_factor():
    ref = _frame(LDES(_model(0.5, 1.0, erlang=True), seed=23000, samples=20000).get_avg_table())
    for speed in (2.0, 0.5):
        t = _frame(LDES(_model(0.5 * speed, speed, erlang=True), seed=23000, samples=20000).get_avg_table())
        _same(ref, t, TOL, 'LDES speed %g' % speed)


def test_write_xml_carries_speed_factor(tmp_path):
    path = str(tmp_path / 'speed.lqnx')
    _model(1.0, 2.0).writeXML(path)
    procs = {p.get('name'): p for p in ET.parse(path).getroot().iter('processor')}
    assert float(procs['P'].get('speed-factor')) == 2.0
    assert float(procs['PC'].get('speed-factor')) == 1.0


def test_constructor_takes_quantum_and_speed_factor():
    # Processor(model, name, mult, sched, quantum, speedFactor), as in MATLAB and the JAR
    m = LayeredNetwork('ctor')
    P = Processor(m, 'P', 2, SchedStrategy.PS, 0.01, 2.0)
    assert P.getSpeedFactor() == 2.0 and P.getQuantum() == 0.01
    Q = Processor(m, 'Q', 1, SchedStrategy.PS, speed_factor=0.5)
    assert Q.getSpeedFactor() == 0.5 and Q.getQuantum() == 0.001
    assert Processor(m, 'R', 1, SchedStrategy.PS).getSpeedFactor() == 1.0
