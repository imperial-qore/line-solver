"""Closed-form checks for scientific provenance at the public solver interface."""

import numpy as np
import pytest

from line_solver import Delay, Det, Erlang, Exp, HyperExp, Network, OpenClass, Queue
from line_solver import SchedStrategy, Sink, SolverCTMC, SolverMVA, Source
from line_solver.api.qsys.basic import qsys_mginf, qsys_mmck


def open_station(law, sched, arrival=0.8, capacity=None):
    model = Network("one-station")
    source = Source(model, "Source")
    station = Delay(model, "Delay") if sched is None else Queue(model, "Queue", sched)
    sink = Sink(model, "Sink")
    jobs = OpenClass(model, "Jobs")
    source.setArrival(jobs, Exp(arrival))
    station.setService(jobs, law)
    if capacity is not None:
        station.setCapacity(capacity)
    model.link(Network.serialRouting(source, station, sink))
    return model


def test_many_server_probabilities():
    erlang_b = 1.0
    for n in range(1, 151):
        erlang_b = 135 * erlang_b / (n + 135 * erlang_b)
    result = qsys_mmck(135, 1, 150, 150)
    assert result['lossProbability'] == pytest.approx(erlang_b, rel=1e-12)
    assert sum(result['queueLengthDist']) == pytest.approx(1)
    assert qsys_mginf(200, 1, 200)['Pk'] == pytest.approx(0.028197727685921, rel=1e-12)


def test_sjf_deterministic_and_moment_fit_labels():
    deterministic = SolverMVA(open_station(Det(1), SchedStrategy.SJF))
    assert deterministic.getAvgRespT()[1, 0] == pytest.approx(3)
    assert deterministic.result['method'] == 'mg1.sjf'
    # Both mixtures have mean 1 and SCV 3. Integrating the Phipps conditional wait
    # over the original two densities gives distinct response times.
    for law, expected in [(HyperExp(0.8, 2, 1 / 3), 3.80056482),
                          (HyperExp(100 / 101, 1 / 0.9, 1 / 11), 4.24961475)]:
        solver = SolverMVA(open_station(law, SchedStrategy.SJF))
        assert solver.getAvgRespT()[1, 0] == pytest.approx(expected, abs=3e-5)
        assert solver.result['method'] == 'mg1.sjf'
    fitted = SolverMVA(open_station(Erlang(2, 2), SchedStrategy.SJF))
    assert fitted.getAvgRespT()[1, 0] > 1
    assert fitted.result['method'] == 'mg1.sjf.fit'


@pytest.mark.parametrize('law,sched,method', [
    (Det(1), None, 'service-law'),
    (Exp(1), SchedStrategy.FCFS, 'exponential-fit'),
])
def test_fractional_tail_levels(law, sched, method):
    solver = SolverMVA(open_station(law, sched))
    levels = np.array([99, 99.9, 99.99])
    rows, table = solver.getPerctRespT(levels)
    times = table[['P99', 'P99.9', 'P99.99']].iloc[0].to_numpy(dtype=float)
    expected = np.ones(3) if sched is None else -5 * np.log1p(-levels / 100)
    np.testing.assert_allclose(times, expected)
    assert rows[0]['method'] == table['Method'].iloc[0] == method
    assert solver.getCdfRespT().methods[1][0] == method


@pytest.mark.parametrize('cutoff', [2, 10, 20])
def test_stationary_mass_at_artificial_boundary(cutoff):
    model = open_station(Exp(1), SchedStrategy.FCFS, arrival=0.9)
    table = SolverCTMC(model, cutoff=cutoff).getAvgTable()
    diagnostic = table.data.attrs['truncation']
    assert diagnostic['cutoff'][1][0] == cutoff
    weights = 0.9 ** np.arange(cutoff + 1)
    assert diagnostic['boundaryMass'] == pytest.approx(weights[-1] / weights.sum())
    assert float(table.data.loc[table.data.Station == 'Queue', 'QLen'].iloc[0]) == pytest.approx(
        np.dot(weights, np.arange(cutoff + 1)) / weights.sum())


def test_physical_capacity_has_no_artificial_boundary():
    model = open_station(Exp(1), SchedStrategy.FCFS, arrival=0.9, capacity=2)
    assert 'truncation' not in SolverCTMC(model, cutoff=10).getAvgTable().data.attrs
