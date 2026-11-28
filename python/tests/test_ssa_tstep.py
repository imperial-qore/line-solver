"""SolverSSA method 'tstep' (fixed-increment time-stepped simulation, WanSH23).

Accuracy is checked against exact MVA on small product-form models.

Tolerance reasoning. 'tstep' is an APPROXIMATION whose bias is O(h) (Theorem 1
of Wang-Song-Hong, WSC 2023): arrivals are pushed to the end of their step, so
a job that reaches an idle server waits for the next step boundary, and at
most two completions per server fit in one step. At x = mu*h around 0.05 that
bias is a few percent on QN, and less on TN, which is pinned by the Poisson
arrivals (open) or by the population (closed). Sampling error then dominates:
it scales with 1/sqrt(simulated time), not with the number of steps, so a
smaller h buys less bias but a shorter horizon at a fixed step budget. On the
closed models 2e5 steps of h <= 0.05 leave QN within about 1-2% of MVA, and
the tests assert 8% on QN and 5% on TN. The M/M/2 at utilisation 0.75 in the
open tandem relaxes slowly (QN autocorrelation time of tens of time units):
over the 12800 post-warmup time units of 4e5 default steps (h = 0.04) one
standard error of its QN is about 6%, so that station is held to 15% (2.5
sigma) and the rest of the model to 8% on QN and 3% on TN. A real defect (a
wrong routing row or departure law) moves QN by tens of percent.
"""
import numpy as np
import pytest

from line_solver import (Network, Source, Sink, Delay, Queue, OpenClass, ClosedClass,
                         Exp, SchedStrategy)
from line_solver.solvers.solver_ssa.solver_ssa import SolverSSA
from line_solver.solvers.solver_mva.solver_mva import SolverMVA
from line_solver.api.io.errors import LineError, LineUnsupportedError


def open_tandem():
    m = Network('tstep_tandem')
    src = Source(m, 'Source')
    q1 = Queue(m, 'Q1', SchedStrategy.FCFS)
    q2 = Queue(m, 'Q2', SchedStrategy.PS)
    snk = Sink(m, 'Sink')
    q1.setNumberOfServers(2)
    c = OpenClass(m, 'C')
    src.setArrival(c, Exp(1.5))
    q1.setService(c, Exp(1.0))
    q2.setService(c, Exp(2.5))
    m.link(Network.serialRouting(src, q1, q2, snk))
    return m


def closed_multiserver():
    m = Network('tstep_closed')
    d = Delay(m, 'Delay')
    q = Queue(m, 'Queue', SchedStrategy.FCFS)
    q.setNumberOfServers(3)
    c = ClosedClass(m, 'C', 10, d)
    d.setService(c, Exp(1.0))
    q.setService(c, Exp(0.5))
    m.link(Network.serialRouting(d, q))
    return m


def closed_two_class(sched=SchedStrategy.PS):
    m = Network('tstep_2class')
    d = Delay(m, 'Delay')
    q = Queue(m, 'Queue', sched)
    a = ClosedClass(m, 'A', 4, d)
    b = ClosedClass(m, 'B', 3, d)
    d.setService(a, Exp(1.0))
    d.setService(b, Exp(0.5))
    q.setService(a, Exp(2.0))
    q.setService(b, Exp(1.5))
    P = m.initRoutingMatrix()
    for k in (a, b):
        P.set(k, k, d, q, 1.0)
        P.set(k, k, q, d, 1.0)
    m.link(P)
    return m


def closed_class_switch():
    # A at the Delay switches to B on the way to a 2-server FCFS queue, and
    # back to A on return: each station serves one class, the chain is one.
    m = Network('tstep_cs')
    d = Delay(m, 'Delay')
    q = Queue(m, 'Queue', SchedStrategy.FCFS)
    q.setNumberOfServers(2)
    a = ClosedClass(m, 'A', 6, d)
    b = ClosedClass(m, 'B', 0, d)
    d.setService(a, Exp(1.0))
    q.setService(b, Exp(1.5))
    P = m.initRoutingMatrix()
    P.set(a, b, d, q, 1.0)
    P.set(b, a, q, d, 1.0)
    m.link(P)
    return m


def _compare(model_fn, qtol=0.08, ttol=0.05, qtol_rows=None, **kw):
    mva = SolverMVA(model_fn(), verbose=False)
    Q0 = np.asarray(mva.getAvgQLen())
    T0 = np.asarray(mva.getAvgTput())
    s = SolverSSA(model_fn(), method='tstep', seed=23000, verbose=False, **kw)
    Q = np.asarray(s.getAvgQLen())
    T = np.asarray(s.getAvgTput())
    mask = Q0 > 1e-9
    tol = np.full(Q0.shape, qtol)
    for row, t in (qtol_rows or {}).items():
        tol[row, :] = t
    relerr = np.abs(Q[mask] - Q0[mask]) / Q0[mask]
    assert np.all(relerr <= tol[mask]), (Q, Q0)
    np.testing.assert_allclose(T[mask], T0[mask], rtol=ttol)
    return s, Q, Q0, T, T0


def test_open_tandem_mm2_fcfs_ps():
    # default h = 0.1/2.5 = 0.04 (x = 0.04 at Q1, 0.1 at Q2); Q1 is row 1
    _compare(open_tandem, samples=400000, ttol=0.03, qtol_rows={1: 0.15})


def test_closed_delay_fcfs_multiserver():
    _compare(closed_multiserver, samples=200000, timestep=0.05)


def test_closed_two_class_ps():
    # multiclass PS: frozen-share departure law (extension of Algorithm 1)
    _compare(closed_two_class, samples=200000, timestep=0.02)


def test_class_switch():
    _compare(closed_class_switch, samples=200000, timestep=0.02)


def test_seed_reproducible():
    a = SolverSSA(closed_multiserver(), method='tstep', samples=2000, seed=5, verbose=False)
    b = SolverSSA(closed_multiserver(), method='tstep', samples=2000, seed=5, verbose=False)
    np.testing.assert_array_equal(np.asarray(a.getAvgQLen()), np.asarray(b.getAvgQLen()))


def test_closed_population_conserved():
    s = SolverSSA(closed_multiserver(), method='tstep', samples=5000, seed=3, verbose=False)
    assert np.sum(np.asarray(s.getAvgQLen())) == pytest.approx(10.0, abs=1e-9)


def test_refuses_multiclass_fcfs():
    model = closed_two_class(SchedStrategy.FCFS)
    s = SolverSSA(model, method='tstep', samples=1000, verbose=False)
    ok, reason = s.supportsModelMethod('tstep')
    assert not ok and 'single class' in reason
    with pytest.raises(LineUnsupportedError):
        s.getAvgTable()
    # the other SSA methods still take it
    assert s.supportsModelMethod('nrm')[0]


def test_explicit_timestep_honoured():
    n = 4000
    s = SolverSSA(closed_multiserver(), method='tstep', samples=n, timestep=0.0125,
                  seed=1, verbose=False)
    s.getAvgTable()
    # closed model: no warmup, so the simulated horizon is nsteps * h
    assert s.getTotalSimulatedTime() == pytest.approx(n * 0.0125)
    d = SolverSSA(closed_multiserver(), method='tstep', samples=n, seed=1, verbose=False)
    d.getAvgTable()
    # default rule: c = 3 -> min(0.1, 1/sqrt(3 ln 3)) / mumax(1) = 0.1
    assert d.getTotalSimulatedTime() == pytest.approx(n * 0.1)
    with pytest.raises(LineError):
        SolverSSA(closed_multiserver(), method='tstep', samples=n, timestep=-1.0,
                  verbose=False).getAvgTable()


def test_sample_paths_refused():
    model = closed_multiserver()
    s = SolverSSA(model, method='tstep', samples=1000, verbose=False)
    node = model.get_nodes()[1]
    for call in (lambda: s.sample(node), lambda: s.sampleAggr(node),
                 lambda: s.sampleSys(), lambda: s.sampleSysAggr()):
        with pytest.raises(LineUnsupportedError, match='no sample path'):
            call()


def test_feature_set_and_listing():
    s = SolverSSA(open_tandem(), method='tstep', verbose=False)
    assert 'tstep' in s.listValidMethods()
    fs = s.getMethodFeatureSet('tstep')
    assert 'SchedStrategy_SIRO' in fs and 'SchedStrategy_LCFS' not in fs
    assert s.supportsModelMethod('tstep')[0]


def _single_queue(sched, dist):
    m = Network('tstep_single')
    d = Delay(m, 'Delay')
    q = Queue(m, 'Queue', sched)
    c = ClosedClass(m, 'C', 3, d)
    d.setService(c, Exp(1.0))
    q.setService(c, dist)
    m.link(Network.serialRouting(d, q))
    return m


def test_refuses_lcfs_station():
    from line_solver.api.solvers.ssa.tstep import ssa_tstep_refusal
    model = _single_queue(SchedStrategy.LCFS, Exp(2.0))
    ok, reason = ssa_tstep_refusal(model.getStruct())
    assert not ok and 'INF, PS, FCFS and SIRO' in reason
    s = SolverSSA(model, method='tstep', samples=1000, verbose=False)
    assert not s.supportsModelMethod('tstep')[0]
    with pytest.raises(LineUnsupportedError):
        s.getAvgTable()


def test_refuses_phase_type_service():
    from line_solver import Erlang
    from line_solver.api.solvers.ssa.tstep import ssa_tstep_refusal
    model = _single_queue(SchedStrategy.FCFS, Erlang.fitMeanAndOrder(0.5, 2))
    ok, reason = ssa_tstep_refusal(model.getStruct())
    assert not ok and 'exponential service' in reason
