"""LAL admits only Markovian specifications (LINE:unsupported:NonMarkovian)."""
import numpy as np
import pytest

from line_solver import (APH, Coxian, Det, Disabled, Erlang, Exp, Gamma, HyperExp, Immediate, Lognormal,
                         MAP, Network, OpenClass, PH, Pareto, Queue, SchedStrategy, Sink, Source, Uniform,
                         Weibull)
from line_solver.api.io.errors import LineUnsupportedError
from line_solver.distributions.markovian import ME, RAP
from line_solver.lal import Composition
from line_solver.lal.markov import check_markovian, classify


ACCEPTED = [Exp(1.0), Erlang(2.0, 3), HyperExp(0.3, 1.0, 4.0), APH([1.0, 0.0], [[-2.0, 2.0], [0.0, -3.0]]),
            PH([1.0, 0.0], [[-2.0, 1.0], [0.0, -3.0]]), MAP(np.array([[-2.0, 1.0], [1.0, -3.0]]),
                                                             np.array([[1.0, 0.0], [1.0, 1.0]]))]
REFUSED = [Det(1.0), Uniform(0.5, 1.5), Gamma(2.0, 1.0), Pareto(3.0, 1.0), Weibull(1.5, 1.0),
           Lognormal(0.0, 0.5)]


@pytest.mark.parametrize('dist', ACCEPTED, ids=lambda d: type(d).__name__)
def test_accepted_laws(dist):
    assert classify(dist) == 'timed'


def test_zero_time_and_disabled():
    assert classify(Immediate()) == 'immediate'
    assert classify(Disabled()) == 'disabled'


@pytest.mark.parametrize('dist', REFUSED, ids=lambda d: type(d).__name__)
def test_refused_laws(dist):
    with pytest.raises(LineUnsupportedError) as info:
        check_markovian(dist, 'Q.Jobs.service')
    assert info.value.identifier == 'LINE:unsupported:NonMarkovian'
    assert 'Q.Jobs.service' in str(info.value)


def test_matrix_exponential_laws_are_refused():
    me = ME([1.0, 0.0], [[-2.0, 1.0], [0.0, -3.0]])
    with pytest.raises(LineUnsupportedError, match='not Markovian'):
        classify(me)
    rap = RAP(np.array([[-2.0, 1.0], [1.0, -3.0]]), np.array([[1.0, 0.0], [1.0, 1.0]]))
    with pytest.raises(LineUnsupportedError, match='not Markovian'):
        classify(rap)


def test_embedding_refuses_a_non_markovian_network():
    net = Network('nm')
    source, queue, sink = Source(net, 'Src'), Queue(net, 'Q', SchedStrategy.FCFS), Sink(net, 'Snk')
    jobs = OpenClass(net, 'Jobs')
    source.set_arrival(jobs, Exp(1.0))
    queue.set_service(jobs, Det(0.5))
    net.link(Network.serial_routing(source, queue, sink))
    with pytest.raises(LineUnsupportedError) as info:
        Composition(net)
    assert info.value.identifier == 'LINE:unsupported:NonMarkovian'
    assert 'Det' in str(info.value)
