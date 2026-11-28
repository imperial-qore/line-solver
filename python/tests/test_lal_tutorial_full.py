"""Original tutorial budgets: runs with every suite (no opt-in gate since 2026-11-25).

This is a potentially long integration suite. It compares separate runs against
models constructed by the original tutorials, including their original seeds.
"""
import numpy as np
import pytest
from test_lal_tutorial_parity import original_model, lal_model, assert_average_tables_match

def test_01_full_ldes():
    from line_solver import LDES
    a = original_model('tut01_mm1_basics.py', '# Block 4: solution')
    assert_average_tables_match(LDES(a, samples=10000, seed=23000).avg_table(),
                                LDES(lal_model('tut01_mm1.lal'), samples=10000, seed=23000).avg_table())


def test_02_full_trace_is_refused_as_non_markovian():
    # the trace-driven tutorial declares a Replayer service law, which LAL refuses
    from line_solver.api.io.errors import LineUnsupportedError
    with pytest.raises(LineUnsupportedError, match='Replayer') as info:
        lal_model('tut02_multiclass.lal')
    assert info.value.identifier == 'LINE:unsupported:NonMarkovian'


@pytest.mark.parametrize('lal,rr', [('tut04_lb_random.lal', False), ('tut04_lb_roundrobin.lal', True)])
def test_04_full_ldes(lal, rr):
    from line_solver import LDES, RoutingStrategy
    a = original_model('tut04_lb_routing.py', 'ldesAvgTable =')
    if rr:
        a.reset(); a.getNodeByName('LB').set_routing(a.classes[0], RoutingStrategy.RROBIN)
    assert_average_tables_match(LDES(a, samples=10000, seed=23000).avg_table(),
                                LDES(lal_model(lal), samples=10000, seed=23000).avg_table())


def test_06_full_ssa():
    from line_solver.solvers.solver_ssa.solver_ssa import SolverSSA
    a = original_model('tut06_cache_lru_zipf.py', 'ssaAvgTablePara =')
    assert_average_tables_match(SolverSSA(a, samples=20000, seed=1, method='serial').avg_table(),
                                SolverSSA(lal_model('tut06_cache.lal'), samples=20000, seed=1, method='serial').avg_table())


def test_10_full_departure_events():
    from line_solver import gallery_merl1
    from line_solver.solvers.solver_ctmc.solver_ctmc import SolverCTMC
    a = SolverCTMC(gallery_merl1()[0], cutoff=150, seed=23000).sample_sys_aggr(100000)
    b = SolverCTMC(lal_model('tut10_departure.lal'), cutoff=150, seed=23000).sample_sys_aggr(100000)
    assert len(a.event) == len(b.event)
    for x, y in zip(a.event, b.event):
        assert (x.event, x.node, x.jobclass) == (y.event, y.node, y.jobclass)
        np.testing.assert_allclose(x.t, y.t, rtol=1e-12, atol=1e-12)


def test_16_full_ldes():
    from line_solver import LDES
    a = original_model('tut16_queueing_petri_net.py', 'print(SolverLDES')
    assert_average_tables_match(LDES(a, samples=200000, seed=23000).avg_table(),
                                LDES(lal_model('tut16_queueing_petri.lal'), samples=200000, seed=23000).avg_table())


def test_17_full_ssa():
    from line_solver.solvers.solver_ssa.solver_ssa import SolverSSA
    a = original_model('tut17_colored_gspn.py', 'print(SolverCTMC')
    assert_average_tables_match(SolverSSA(a, samples=200000, seed=23000).avg_table(),
                                SolverSSA(lal_model('tut17_colored_gspn.lal'), samples=200000, seed=23000).avg_table())


def test_08_full_ldes_cdf():
    from line_solver import LDES
    from test_lal_tutorial_parity import assert_nested_equal
    a = original_model('tut08_respt_cdf.py', '# Block 4: solution')
    a_cdf = LDES(a, samples=10000, seed=23000).cdf_resp_t()
    b_cdf = LDES(lal_model('tut08_respt.lal'), samples=10000, seed=23000).cdf_resp_t()
    assert_nested_equal(a_cdf, b_cdf)


def test_15_full_ldes():
    from line_solver import LDES
    a = original_model('tut15_loss_network.py', 'print(SolverNC')
    assert_average_tables_match(LDES(a, samples=100000, seed=23000).avg_table(),
                                LDES(lal_model('tut15_loss.lal'), samples=100000, seed=23000).avg_table())


def test_14_full_multiserver_simulators():
    from line_solver import Cluster, SchedStrategy, LDES
    from line_solver.solvers.solver_ssa.solver_ssa import SolverSSA
    def original():
        return (Cluster().set_num_stations(3).set_arrival_rate(0.4).set_service_rate(1.0)
                .set_scheduling(SchedStrategy.FCFS).set_station_servers([2, 1, 1]).build())
    assert_average_tables_match(LDES(original(), samples=20000, seed=23000).avg_table(),
                                LDES(lal_model('tut14_cluster_fcfs.lal'), samples=20000, seed=23000).avg_table())
    assert_average_tables_match(SolverSSA(original(), samples=20000, seed=23000).avg_table(),
                                SolverSSA(lal_model('tut14_cluster_fcfs.lal'), samples=20000, seed=23000).avg_table())


@pytest.mark.parametrize('lal,policy', [('tut14_cluster.lal', 'RAND'), ('tut14_cluster_roundrobin.lal', 'RROBIN')])
def test_14_full_dispatch_ldes(lal, policy):
    from line_solver import Cluster, SchedStrategy, RoutingStrategy, LDES
    original = (Cluster().set_num_stations(3).set_arrival_rate(0.4).set_service_rate(1.0)
                .set_scheduling(SchedStrategy.PS).set_dispatching(getattr(RoutingStrategy, policy)).build())
    assert_average_tables_match(LDES(original, samples=5000, seed=23000).avg_table(),
                                LDES(lal_model(lal), samples=5000, seed=23000).avg_table())


def test_15_full_mci():
    from line_solver.solvers.solver_nc.solver_nc import SolverNC
    a = original_model('tut15_loss_network.py', 'print(SolverNC')
    assert_average_tables_match(SolverNC(a, method='mci', samples=100000, seed=23000).avg_table(),
                                SolverNC(lal_model('tut15_loss.lal'), method='mci', samples=100000, seed=23000).avg_table())
