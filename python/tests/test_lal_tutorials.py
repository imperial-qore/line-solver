from pathlib import Path
import numpy as np
import pytest
from line_solver.lal.network import parse_network, build_network

EXAMPLES = Path(__file__).parents[1] / 'examples/advanced/lal'

@pytest.mark.parametrize('name', ['tut01_mm1', 'tut03_repairmen', 'tut04_lb_random', 'tut05_completes', 'tut06_cache', 'tut07_delayed_hit', 'tut08_respt', 'tut09_load_balance', 'tut10_departure', 'tut14_cluster', 'tut15_loss', 'tut15_bounds', 'tut16_queueing_petri', 'tut17_colored_gspn'])
def test_tutorial_builds_network(name):
    model = build_network(parse_network((EXAMPLES / (name + '.lal')).read_text()))
    sn = model.get_struct()
    assert sn.nstations > 0


@pytest.mark.parametrize('name,law', [('tut02_multiclass', 'Replayer'), ('tut13_posterior', 'Prior')])
def test_non_markovian_tutorial_is_refused(name, law):
    # LAL admits Markovian specifications only: a trace or a prior is refused by name
    from line_solver.api.io.errors import LineUnsupportedError
    with pytest.raises(LineUnsupportedError, match=law) as info:
        build_network(parse_network((EXAMPLES / (name + '.lal')).read_text()))
    assert info.value.identifier == 'LINE:unsupported:NonMarkovian'


def test_mm1_ag_matches_queueing_theory():
    from line_solver import AG
    model = build_network(parse_network((EXAMPLES / 'tut01_mm1.lal').read_text()))
    table = AG(model).avg_table()
    row = table[(table['Station'] == 'Queue') & (table['JobClass'] == 'Class1')].iloc[0]
    assert np.isclose(row['QLen'], 1.0, rtol=1e-4)
    assert np.isclose(row['Tput'], 1.0, rtol=1e-4)


def test_layered_tutorial_builds():
    from line_solver.lal.layered import build_layered
    model = build_layered((EXAMPLES / 'tut11_layered.lal').read_text())
    assert model.name == 'ClientDBSystem'


def test_environment_tutorial_builds():
    from line_solver.lal.environment import build_environment
    env = build_environment((EXAMPLES / 'tut12_random_env.lal').read_text(),
                            (EXAMPLES / 'tut12_env_base.lal').read_text())
    assert env.num_stages == 2


def test_mm1_matches_direct_model_structure():
    from line_solver import Network, Source, Sink, Queue, OpenClass, SchedStrategy, Exp
    direct = Network('direct')
    src = Source(direct, 'Source'); queue = Queue(direct, 'Queue', SchedStrategy.FCFS)
    sink = Sink(direct, 'Sink'); cls = OpenClass(direct, 'Class1')
    src.set_arrival(cls, Exp(1)); queue.set_service(cls, Exp(2))
    direct.link(Network.serial_routing(src, queue, sink))
    expected = direct.get_struct()
    actual = build_network(parse_network((EXAMPLES / 'tut01_mm1.lal').read_text())).get_struct()
    assert np.allclose(actual.rates, expected.rates, equal_nan=True)
    assert np.allclose(actual.rt, expected.rt, equal_nan=True)
    assert np.array_equal(actual.sched, expected.sched)


def _with_parameterised_routes(text, name='one'):
    """The tutorial text with a ``param`` declared first, every route probability
    of 1 spelled by that parameter, and the route lines moved to the end, so they
    are read after the ``state`` and ``cache_read_discrete`` declarations."""
    lines = text.splitlines()
    routes = [l[:-1] + name for l in lines if l.startswith('route ') and l.endswith(' 1')]
    rest = [l for l in lines if not l.startswith('route ')]
    assert routes and len(routes) == len([l for l in lines if l.startswith('route ')])
    return '\n'.join([rest[0], f'param {name} 1'] + rest[1:] + routes) + '\n'


@pytest.mark.parametrize('name', ['tut07_delayed_hit', 'tut16_queueing_petri'])
def test_param_survives_cache_read_discrete_and_state(name):
    # cache_read_discrete and state used to rebind the parameter dict to a list
    # of their numbers, so a later parameterised route (or param line) failed
    text = (EXAMPLES / (name + '.lal')).read_text()
    expected = build_network(parse_network(text)).get_struct()
    actual = build_network(parse_network(_with_parameterised_routes(text))).get_struct()
    assert np.allclose(actual.rt, expected.rt, equal_nan=True)
    # an override of the declared parameter reaches the routes as well
    half = build_network(parse_network(_with_parameterised_routes(text)), {'one': 0.5}).get_struct()
    assert not np.allclose(half.rt, expected.rt, equal_nan=True)


def test_param_after_state_and_cache_read_discrete_is_accepted():
    text = (EXAMPLES / 'tut16_queueing_petri.lal').read_text() + 'param late 2\n'
    assert build_network(parse_network(text)).get_struct().nstations > 0
    text = (EXAMPLES / 'tut07_delayed_hit.lal').read_text() + 'param late 2\n'
    assert build_network(parse_network(text)).get_struct().nstations > 0
