"""SolverAG closed-chain conditioning (ag_inap._condition_closed_chains).

The RCAT methods condition the marginals of a closed chain on its population
by convolution. The convolution runs over STATIONS, because several classes of
one chain at a station share its server: convolving them as independent
(station, class) queues gives a different, wrong answer. The tests pin the
exact cases against exact MVA and the cases that are not exact against the
documented warning.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import warnings

import numpy as np
import pytest

from line_solver import (Network, Queue, Delay, ClosedClass, SchedStrategy, Exp,
                         Erlang, SolverAG, SolverMVA)
from line_solver.solvers.solver_ag.algorithms.ag_inap import (
    INAPAlgorithm, _build_rcat, _inap_solve, _condition_closed_chains)

METHODS = ('inap', 'inaprc', 'inapinf')


def _tandem(sched=SchedStrategy.FCFS, switch=False, rates_b=(2.0, 1.0),
            dist_q2=None, N=3):
    """Two single-server queues in a cycle; with SWITCH, classes A and B form
    one chain by switching class at every departure from Q2."""
    m = Network('closed_chain')
    q1 = Queue(m, 'Q1', sched)
    q2 = Queue(m, 'Q2', sched)
    a = ClosedClass(m, 'A', N, q1)
    q1.setService(a, Exp(2.0))
    q2.setService(a, dist_q2 if dist_q2 is not None else Exp(1.0))
    P = m.initRoutingMatrix()
    if switch:
        b = ClosedClass(m, 'B', 0, q1)
        q1.setService(b, Exp(rates_b[0]))
        q2.setService(b, Exp(rates_b[1]))
        P.set(a, a, q1, q2, 1.0)
        P.set(a, b, q2, q1, 1.0)
        P.set(b, b, q1, q2, 1.0)
        P.set(b, a, q2, q1, 1.0)
    else:
        P.set(a, a, q1, q2, 1.0)
        P.set(a, a, q2, q1, 1.0)
    m.link(P)
    return m


def _delay_queue():
    m = Network('delay_queue')
    d = Delay(m, 'D')
    q = Queue(m, 'Q', SchedStrategy.PS)
    a = ClosedClass(m, 'A', 4, d)
    d.setService(a, Exp(1.0))
    q.setService(a, Exp(2.0))
    P = m.initRoutingMatrix()
    P.set(a, a, d, q, 1.0)
    P.set(a, a, q, d, 1.0)
    m.link(P)
    return m


def _ag(model, method):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        QN, UN, RN, TN, _, _ = SolverAG(model, method=method).getAvg()
    return (np.asarray(QN), np.asarray(UN), np.asarray(TN)), w


def _mva(model):
    QN, UN, RN, TN, _, _ = SolverMVA(model, method='exact').getAvg()
    return np.asarray(QN), np.asarray(UN), np.asarray(TN)


def _closed_warnings(w):
    return [str(x.message) for x in w
            if issubclass(x.category, UserWarning) and 'Closed chain' in str(x.message)]


def _assert_equals_mva(model, method):
    (Q, U, T), w = _ag(model, method)
    Qm, Um, Tm = _mva(model)
    np.testing.assert_allclose(Q, Qm, rtol=1e-6, atol=1e-8)
    np.testing.assert_allclose(U, Um, rtol=1e-6, atol=1e-8)
    np.testing.assert_allclose(T, Tm, rtol=1e-6, atol=1e-8)
    assert _closed_warnings(w) == []
    assert INAPAlgorithm.supports_network(model.getStruct()) == (True, None)


@pytest.mark.parametrize('method', METHODS)
def test_single_class_closed_tandem_equals_mva(method):
    _assert_equals_mva(_tandem(), method)


@pytest.mark.parametrize('method', METHODS)
def test_class_switching_fcfs_equal_rates_equals_mva(method):
    # Classes A and B of one chain share each server: FCFS with equal rates
    # (Q1 at 2, Q2 at 1) is a BCMP station, conditioned as one station.
    _assert_equals_mva(_tandem(switch=True), method)


@pytest.mark.parametrize('method', METHODS)
def test_class_switching_ps_unequal_rates_equals_mva(method):
    _assert_equals_mva(_tandem(SchedStrategy.PS, switch=True, rates_b=(5.0, 0.5)), method)


@pytest.mark.parametrize('method', METHODS)
def test_delay_station_equals_mva(method):
    # An infinite server is conditioned as rho^n / n!, not as a single server.
    _assert_equals_mva(_delay_queue(), method)


def test_ps_station_insensitive_to_service_law():
    # PS is insensitive: an Erlang-2 service gives the exponential product form.
    _assert_equals_mva(_tandem(SchedStrategy.PS, dist_q2=Erlang(2.0, 2)), 'inap')


@pytest.mark.parametrize('method', METHODS)
def test_class_switching_fcfs_unequal_rates_warns(method):
    # FCFS with class-dependent rates is not a product-form station, so the
    # chain cannot be conditioned exactly and must say so.
    model = _tandem(switch=True, rates_b=(5.0, 0.5))
    ok, reason = INAPAlgorithm.supports_network(model.getStruct())
    assert ok and reason is not None and 'approximate' in reason
    _, w = _ag(model, method)
    msgs = _closed_warnings(w)
    assert len(msgs) == 1
    assert 'not a product-form station' in msgs[0] and 'approximate' in msgs[0]


def test_fcfs_non_exponential_warns():
    model = _tandem(dist_q2=Erlang(2.0, 2))
    ok, reason = INAPAlgorithm.supports_network(model.getStruct())
    assert ok and reason is not None and 'approximate' in reason
    _, w = _ag(model, 'inap')
    msgs = _closed_warnings(w)
    assert len(msgs) == 1 and 'not exponential' in msgs[0]


def test_scale_not_converged_warns():
    sn = _tandem(switch=True).getStruct()
    model = _build_rcat(sn)
    x, pi, _, _ = _inap_solve(model, 1e-6, 100, 'inap')
    with pytest.warns(RuntimeWarning, match='did not converge'):
        _condition_closed_chains(sn, x, pi, model, 1e-14, 1)
