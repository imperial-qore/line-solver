"""Analytic and invariant checks for the SSA MLMC reward interface."""
import math
import numpy as np
import pytest
from line_solver import Network, Source, Sink, Delay, Queue, OpenClass, ClosedClass, Exp, SchedStrategy
from line_solver.solvers.solver_ssa.solver_ssa import SolverSSA
from line_solver.api.io.errors import LineUnsupportedError
from line_solver.api.solvers.ssa.mlmc import JumpProcess, estimate, network_problem


def immigration():
    return JumpProcess([0], [[1, -1]], lambda x: [5, 2*max(x[0], 0)], lambda x: [x[0]])


def test_exact_correction_matches_immigration_death():
    e = estimate(immigration(), 1, absTol=.25, pilotPaths=128, minPaths=256, seed=734,
                 levels=2, baseSteps=2)
    truth = 2.5*(1-math.exp(-2))
    assert abs(e['estimate'][0]-truth) < 5*e['standardError'][0]
    assert e['exactCorrectionIncluded']
    assert e['biasStatus'] == 'zero-discretization-bias'
    assert len(e['pathsPerLevel']) == 4
    np.testing.assert_allclose(e['estimate'], e['levelMeans'].sum(axis=1))
    np.testing.assert_allclose(e['standardError']**2,
                               (e['levelVariances']/e['pathsPerLevel']).sum(axis=1))


def test_constant_intensity_pairs_cancel_exactly_and_rng_is_local():
    p = JumpProcess([0], [[1]], lambda x: [4], lambda x: [x[0]])
    np.random.seed(122)
    before = np.random.get_state()
    e = estimate(p, 1, absTol=.5, pilotPaths=32, minPaths=64, seed=8)
    after = np.random.get_state()
    np.testing.assert_array_equal(before[1], after[1])
    np.testing.assert_array_equal(e['levelMeans'][:, 1:], 0)
    np.testing.assert_array_equal(e['levelVariances'][:, 1:], 0)
    assert abs(e['estimate'][0]-4) < 5*e['standardError'][0]
    np.testing.assert_array_equal(e['estimate'], estimate(p, 1, absTol=.5,
                                  pilotPaths=32, minPaths=64, seed=8)['estimate'])


def test_signed_leaps_preserve_closed_population():
    def rates(x):
        return [8*max(x[0], 0), 3*max(x[1], 0)]
    def observe(x):
        assert sum(x) == 10
        return [sum(x), x[1]]
    p = JumpProcess([10, 0], [[-1, 1], [1, -1]], rates, observe)
    e = estimate(p, .2, absTol=[.001, .4], baseSteps=2, levels=2,
                 pilotPaths=64, minPaths=64, seed=4)
    assert e['estimate'][0] == 10
    assert e['standardError'][0] == 0
    truth = 80/11*(1-math.exp(-11*.2))
    assert abs(e['estimate'][1]-truth) < 5*e['standardError'][1]


def test_zero_horizon_and_absorbing_status():
    p = JumpProcess([7], [[1]], lambda x: [0], lambda x: [x[0], x[0]**2])
    for t in [0, 1]:
        e = estimate(p, t, pilotPaths=4, minPaths=4)
        np.testing.assert_array_equal(e['estimate'], [7, 49])
        np.testing.assert_array_equal(e['standardError'], 0)
        assert e['biasStatus'] == ('zero' if t == 0 else 'zero-discretization-bias')


def model_delay():
    m=Network('MLMC immigration-death')
    s=Source(m,'source'); q=Delay(m,'delay'); z=Sink(m,'sink'); c=OpenClass(m,'jobs')
    s.setArrival(c,Exp(5)); q.setService(c,Exp(2))
    m.link(m.serialRouting(s,q,z)); m.setReward('jobs',lambda x:x.at(q,c))
    return m,q,c


def test_network_getters_and_method_refusals():
    m,q,c=model_delay()
    solver=SolverSSA(m,method='mlmc',timespan=(0,1),seed=23,lang='python')
    assert 'mlmc' in solver.listValidMethods()
    assert solver.supportsModelMethod('mlmc')[0]
    e=solver.getTranReward('jobs',times=[1],absTol=.4,pilotPaths=64,minPaths=128,levels=1)[0]
    assert abs(e['estimate'][0]-2.5*(1-math.exp(-2))) < 5*e['standardError'][0]
    assert e['names'] == ['jobs']
    assert solver.getTranReward('jobs',times=[0])[0]['estimate'][0] == 0
    with pytest.raises(LineUnsupportedError,match='finite-horizon'):
        solver.runAnalyzer()
    with pytest.raises(ValueError,match='Unknown reward'):
        solver.getTranReward('absent')
    q.setCapacity(2)
    with pytest.raises(ValueError,match='FiniteCapacity'):
        solver.getTranReward('jobs')


def test_routing_class_switch_and_initial_state():
    m=Network('MLMC closed routing')
    a=Delay(m,'a'); b=Queue(m,'b',SchedStrategy.PS)
    c=ClosedClass(m,'c',6,a); d=ClosedClass(m,'d',0,a)
    for station in (a,b):
        station.setService(c,Exp(1)); station.setService(d,Exp(2))
    routing=m.initRoutingMatrix()
    routing.set(c,d,a,b,1); routing.set(d,c,b,a,1)
    routing.set(d,d,a,b,1); routing.set(c,c,b,a,1)
    m.link(routing); m.setReward('total',lambda x:x.at(a).total()+x.at(b).total())
    p,names=network_problem(m)
    assert sum(p.x0) == 6
    np.testing.assert_array_equal(p.nu.sum(axis=0), 0)
    e=SolverSSA(m,method='mlmc',timespan=(0,.5),lang='python').getTranReward(
        'total',times=[.5],pilotPaths=8,minPaths=8,levels=1)[0]
    assert e['estimate'][0] == 6 and e['standardError'][0] == 0


@pytest.mark.parametrize('options', [dict(absTol=0), dict(levels=-1), dict(refinementFactor=1),
                                  dict(pilotPaths=1), dict(maxPaths=2), dict(confidenceLevel=1),
                                  dict(levels=20,maxEvents=10), dict(exactCorrection=False),
                                  dict(typo=1)])
def test_invalid_controls(options):
    with pytest.raises(ValueError):
        estimate(immigration(),1,**options)


def test_exact_correction_removes_large_coarse_grid_bias():
    controls = dict(absTol=.2, pilotPaths=128, minPaths=256, levels=0, baseSteps=1, seed=28)
    corrected = estimate(immigration(), 1, **controls)
    truth = 2.5*(1-math.exp(-2))
    assert abs(corrected['estimate'][0]-truth) < 5*corrected['standardError'][0]
    assert corrected['levelMeans'][0,-1] < -2


def test_legacy_reward_and_trajectory_refusal():
    m,q,c=model_delay()
    m.setReward('legacy',lambda x,sn: x[1])
    solver=SolverSSA(m,method='mlmc',timespan=(0,1),lang='python')
    assert solver.getTranReward('legacy',times=[0])[0]['estimate'][0] == 0
    with pytest.raises(ValueError,match='getTranReward'):
        solver.sampleSys(1)
    with pytest.raises(ValueError,match='getTranReward'):
        solver.sample(q,1)
