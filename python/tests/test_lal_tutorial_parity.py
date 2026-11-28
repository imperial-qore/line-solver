"""Compare LAL's principal tutorial models to the original constructors.

These tests cover selected structure and process fields, not full behavioral
or result equivalence, nor the later mutations in several tutorials.
"""
from pathlib import Path
import numpy as np
import pytest
from line_solver.lal.network import parse_network, build_network

ROOT = Path(__file__).parents[1] / 'examples'
CASES = [
 ('tut01_mm1_basics.py','tut01_mm1.lal','# Block 4: solution'),
 ('tut03_repairmen.py','tut03_repairmen.lal','# Block 4: solution'),
 ('tut04_lb_routing.py','tut04_lb_random.lal','ldesAvgTable ='),
 ('tut05_completes_flag.py','tut05_completes.lal','sn = model.struct()'),
 ('tut06_cache_lru_zipf.py','tut06_cache.lal','ssaAvgTablePara ='),
 ('tut07_delayed_hit_cache.py','tut07_delayed_hit.lal','NC(model).get_avg_table()'),
 ('tut08_respt_cdf.py','tut08_respt.lal','# Block 4: solution'),
 ('tut15_loss_network.py','tut15_loss.lal','print(SolverNC'),
 ('tut16_queueing_petri_net.py','tut16_queueing_petri.lal','print(SolverLDES'),
 ('tut17_colored_gspn.py','tut17_colored_gspn.lal','print(SolverCTMC'),
]
FIELDS = ['nstations','nnodes','nclasses','rates','rt','rtnodes','sched',
          'njobs','nservers','phases','procid','nodetype','classcap','cap']


def original_model(filename, stop):
    text = (ROOT / 'gettingstarted' / filename).read_text()
    assert stop in text
    # Plotting is unrelated to the constructors and can initialize a GUI.
    text = text.split(stop, 1)[0].replace('import matplotlib.pyplot as plt', '')
    ns = {'__name__': 'lal_original_tutorial'}
    exec(compile(text, filename, 'exec'), ns)
    return ns['model']


def lal_model(filename):
    return build_network(parse_network((ROOT / 'advanced/lal' / filename).read_text()))



def assert_nested_equal(a, b):
    from scipy.sparse import issparse
    if issparse(a):
        assert issparse(b)
        np.testing.assert_equal(a.toarray(), b.toarray())
    elif callable(a):
        assert callable(b)
        for point in (0.1, 1.0, 3.0):
            try:
                actual = a(point)
            except Exception as exc:
                with pytest.raises(type(exc)): b(point)
            else:
                np.testing.assert_allclose(actual, b(point), rtol=1e-12, atol=1e-12, equal_nan=True)
    elif hasattr(a, '__dataclass_fields__'):
        assert hasattr(b, '__dataclass_fields__')
        assert set(a.__dataclass_fields__) == set(b.__dataclass_fields__)
        for key in a.__dataclass_fields__: assert_nested_equal(getattr(a, key), getattr(b, key))
    elif a.__class__.__module__.startswith('line_solver.distributions'):
        assert type(a) is type(b)
        assert_nested_equal(a.get_rate(), b.get_rate())
    elif isinstance(a, (list, tuple)):
        assert isinstance(b, (list, tuple)) and len(a) == len(b)
        for x, y in zip(a, b): assert_nested_equal(x, y)
    elif isinstance(a, dict):
        assert isinstance(b, dict) and a.keys() == b.keys()
        for key in a: assert_nested_equal(a[key], b[key])
    else:
        np.testing.assert_equal(a, b)

@pytest.mark.parametrize('source,lal,stop', CASES)
def test_selected_structure_matches_original(source, lal, stop):
    original = original_model(source, stop).get_struct()
    translated = lal_model(lal).get_struct()
    for field in FIELDS:
        a, b = getattr(original, field), getattr(translated, field)
        np.testing.assert_equal(np.asarray(a), np.asarray(b), err_msg=field)
    assert_nested_equal(original.proc, translated.proc)
    assert_nested_equal(original.nodeparam, translated.nodeparam)
    assert_nested_equal(original.state, translated.state)
    np.testing.assert_equal(original.routing, translated.routing)
    assert vars(original).keys() == vars(translated).keys()
    for field in vars(original):
        try:
            assert_nested_equal(getattr(original, field), getattr(translated, field))
        except (AssertionError, TypeError) as exc:
            raise AssertionError(f'network struct field: {field}') from exc


def test_tutorial_01_ag_results_match():
    from line_solver import AG
    original = original_model('tut01_mm1_basics.py', '# Block 4: solution')
    translated = lal_model('tut01_mm1.lal')
    a = AG(original).avg_table()
    b = AG(translated).avg_table()
    for col in ('QLen', 'Util', 'RespT', 'Tput'):
        np.testing.assert_allclose(a[col].to_numpy(dtype=float), b[col].to_numpy(dtype=float), rtol=1e-9, atol=1e-10)


def assert_fields_match(original, translated):
    a, b = original.get_struct(), translated.get_struct()
    assert vars(a).keys() == vars(b).keys()
    for field in vars(a):
        try:
            assert_nested_equal(getattr(a, field), getattr(b, field))
        except (AssertionError, TypeError) as exc:
            raise AssertionError(f'network struct field: {field}') from exc


def test_tutorial_09_candidate_model():
    source = (ROOT / 'gettingstarted/tut09_opt_load_balancing.py').read_text().split('def objFun', 1)[0]
    source = source.replace('from scipy import optimize', '')
    ns = {'__name__': 'lal_original_tutorial'}
    exec(compile(source, 'tut09_opt_load_balancing.py', 'exec'), ns)
    ns['P'].set(ns['cclass'], ns['cclass'], ns['delay'], ns['queue1'], 0.5)
    ns['P'].set(ns['cclass'], ns['cclass'], ns['delay'], ns['queue2'], 0.5)
    ns['model'].relink(ns['P'])
    assert_fields_match(ns['model'], lal_model('tut09_load_balance.lal'))


def test_tutorial_10_gallery_model():
    from line_solver import gallery_merl1
    assert_fields_match(gallery_merl1()[0], lal_model('tut10_departure.lal'))


def test_tutorial_11_layered_structure():
    from line_solver.lal.layered import build_layered
    ns = {'__name__': 'lal_original_tutorial', '__file__': str(ROOT / 'gettingstarted/tut11_lqn_basics.py')}
    exec(compile((ROOT / 'gettingstarted/tut11_lqn_basics.py').read_text(), 'tut11_lqn_basics.py', 'exec'), ns)
    a = ns['tut11_lqn_basics']().get_struct()
    b = build_layered((ROOT / 'advanced/lal/tut11_layered.lal').read_text()).get_struct()
    for field in ('nhosts', 'ntasks', 'nentries', 'nacts', 'ncalls', 'mult', 'repl', 'graph', 'iscaller', 'issynccaller', 'isasynccaller', 'isref', 'callpair', 'parent', 'replygraph', 'actphase', 'actposttype', 'actpretype', 'tasksof', 'entriesof', 'actsof', 'callsof', 'hostdem', 'think', 'sched', 'fanout'):
        assert_nested_equal(getattr(a, field), getattr(b, field))


def test_tutorial_12_environment_stage_processes():
    import textwrap
    from line_solver.lal.environment import build_environment
    path = ROOT / 'gettingstarted/tut12_random_env.py'
    source = path.read_text()
    head = source.split('def main():', 1)[0]
    body = source.split('def main():', 1)[1].split('    # Block 3:', 1)[0]
    ns = {'__name__': 'lal_original_tutorial', '__file__': str(path)}
    exec(compile(head + '\n' + textwrap.dedent(body), str(path), 'exec'), ns)
    original = ns['env']
    translated = build_environment((ROOT / 'advanced/lal/tut12_random_env.lal').read_text(),
                                   (ROOT / 'advanced/lal/tut12_env_base.lal').read_text())
    a, b = original.getEnsemble(), translated.getEnsemble()
    assert len(a) == len(b) == 2
    for x, y in zip(a, b): assert_fields_match(x, y)
    assert_nested_equal(original.env, translated.env)


def test_tutorial_14_first_cluster():
    from line_solver import Network, RoutingStrategy
    original = Network.cluster_ps([0.4], [[1.0], [1.0], [1.0]], dispatching=RoutingStrategy.RAND)
    assert_fields_match(original, lal_model('tut14_cluster.lal'))


def test_tutorial_03_native_ctmc_results_match():
    from line_solver.solvers.solver_ctmc.solver_ctmc import SolverCTMC
    original = original_model('tut03_repairmen.py', '# Block 4: solution')
    translated = lal_model('tut03_repairmen.lal')
    a = SolverCTMC(original).avg_table()
    b = SolverCTMC(translated).avg_table()
    for col in ('QLen', 'Util', 'RespT', 'Tput'):
        np.testing.assert_allclose(a[col].to_numpy(dtype=float), b[col].to_numpy(dtype=float), rtol=1e-9, atol=1e-10)


def test_tutorial_04_round_robin_variant():
    from line_solver import RoutingStrategy
    original = original_model('tut04_lb_routing.py', 'ldesAvgTable =')
    original.reset()
    original.getNodeByName('LB').set_routing(original.classes[0], RoutingStrategy.RROBIN)
    assert_fields_match(original, lal_model('tut04_lb_roundrobin.lal'))
    a, b = original.get_struct(), lal_model('tut04_lb_roundrobin.lal').get_struct()
    np.testing.assert_equal(a.routing, b.routing)


def test_tutorial_05_completion_flags_variant():
    original = original_model('tut05_completes_flag.py', 'sn = model.struct()')
    original.classes[0].completes = False
    original.classes[1].completes = False
    translated = lal_model('tut05_completes_disabled.lal')
    assert [c.completes for c in original.classes] == [c.completes for c in translated.classes]


def test_tutorial_02_fitted_variant():
    from line_solver import Replayer
    original = original_model('tut02_mg1_multiclass_solvers.py', 'ldesAvgTable =')
    original.getNodeByName('Queue').set_service(original.classes[1], Replayer(str((ROOT / 'gettingstarted/example_trace.txt').resolve())).fit_aph())
    translated = lal_model('tut02_multiclass_aph.lal')
    assert_fields_match(original, translated)
    assert_nested_equal(original.get_struct().proc, translated.get_struct().proc)


def test_tutorial_08_mva_results_match():
    from line_solver.solvers.solver_mva.solver_mva import SolverMVA
    a = SolverMVA(original_model('tut08_respt_cdf.py', '# Block 4: solution')).avg_table()
    b = SolverMVA(lal_model('tut08_respt.lal')).avg_table()
    for col in ('QLen', 'Util', 'RespT', 'Tput'):
        np.testing.assert_allclose(a[col].to_numpy(dtype=float), b[col].to_numpy(dtype=float), rtol=1e-9, atol=1e-10)


@pytest.mark.parametrize('lal,disabled', [('tut05_completes.lal', False), ('tut05_completes_disabled.lal', True)])
def test_tutorial_05_nc_results_match(lal, disabled):
    from line_solver.solvers.solver_nc.solver_nc import SolverNC
    original = original_model('tut05_completes_flag.py', 'sn = model.struct()')
    if disabled:
        original.classes[0].completes = False
        original.classes[1].completes = False
    a = SolverNC(original).avg_table()
    b = SolverNC(lal_model(lal)).avg_table()
    for col in ('QLen', 'Util', 'RespT', 'Tput'):
        np.testing.assert_allclose(a[col].to_numpy(dtype=float), b[col].to_numpy(dtype=float), rtol=1e-9, atol=1e-10)


def test_tutorial_15_loss_nc_results_match():
    from line_solver.solvers.solver_nc.solver_nc import SolverNC
    a = SolverNC(original_model('tut15_loss_network.py', 'print(SolverNC')).avg_table()
    b = SolverNC(lal_model('tut15_loss.lal')).avg_table()
    for col in ('QLen', 'Util', 'RespT', 'Tput'):
        np.testing.assert_allclose(a[col].to_numpy(dtype=float), b[col].to_numpy(dtype=float), rtol=1e-9, atol=1e-10)


def test_tutorial_17_ctmc_results_match():
    from line_solver.solvers.solver_ctmc.solver_ctmc import SolverCTMC
    a = SolverCTMC(original_model('tut17_colored_gspn.py', 'print(SolverCTMC'), cutoff=4).avg_table()
    b = SolverCTMC(lal_model('tut17_colored_gspn.lal'), cutoff=4).avg_table()
    for col in ('QLen', 'Util', 'RespT', 'Tput'):
        np.testing.assert_allclose(a[col].to_numpy(dtype=float), b[col].to_numpy(dtype=float), rtol=1e-9, atol=1e-10)


def test_tutorial_07_cache_nc_results_match():
    from line_solver.solvers.solver_nc.solver_nc import SolverNC
    original = original_model('tut07_delayed_hit_cache.py', 'NC(model).get_avg_table()')
    translated = lal_model('tut07_delayed_hit.lal')
    a = SolverNC(original).avg_table()
    b = SolverNC(translated).avg_table()
    for col in ('QLen', 'Util', 'RespT', 'Tput'):
        np.testing.assert_allclose(a[col].to_numpy(dtype=float), b[col].to_numpy(dtype=float), rtol=1e-9, atol=1e-10)
    for method in ('get_hit_ratio', 'get_miss_ratio'):
        np.testing.assert_allclose(getattr(original.getNodeByName('Cache'), method)(),
                                   getattr(translated.getNodeByName('Cache'), method)(), equal_nan=True)


def test_tutorial_14_fcfs_cluster_variant():
    from line_solver import Cluster, SchedStrategy
    original = (Cluster().set_num_stations(3).set_arrival_rate(0.4).set_service_rate(1.0)
                .set_scheduling(SchedStrategy.FCFS).set_station_servers([2, 1, 1]).build())
    assert_fields_match(original, lal_model('tut14_cluster_fcfs.lal'))


def assert_average_tables_match(a, b):
    assert list(a['Station']) == list(b['Station'])
    assert list(a['JobClass']) == list(b['JobClass'])
    for col in ('QLen', 'Util', 'RespT', 'ResidT', 'ArvR', 'Tput'):
        if col in a.columns or col in b.columns:
            assert col in a.columns and col in b.columns
            np.testing.assert_allclose(a[col].to_numpy(dtype=float), b[col].to_numpy(dtype=float), rtol=1e-9, atol=1e-10, equal_nan=True)


def test_tutorial_02_fitted_mam_results_match():
    from line_solver import Replayer
    from line_solver.solvers.solver_mam import SolverMAM
    original = original_model('tut02_mg1_multiclass_solvers.py', 'ldesAvgTable =')
    trace = str((ROOT / 'gettingstarted/example_trace.txt').resolve())
    original.getNodeByName('Queue').set_service(original.classes[1], Replayer(trace).fit_aph())
    a = SolverMAM(original, config={'nonmkv': 'none'}).avg_table()
    b = SolverMAM(lal_model('tut02_multiclass_aph.lal'), config={'nonmkv': 'none'}).avg_table()
    assert_average_tables_match(a, b)


@pytest.mark.parametrize('lal,variant', [('tut14_cluster.lal', 'ps'), ('tut14_cluster_fcfs.lal', 'fcfs')])
def test_tutorial_14_mva_results_match(lal, variant):
    from line_solver import Network, RoutingStrategy, Cluster, SchedStrategy
    from line_solver.solvers.solver_mva.solver_mva import SolverMVA
    if variant == 'ps':
        original = Network.cluster_ps([0.4], [[1.0], [1.0], [1.0]], dispatching=RoutingStrategy.RAND)
    else:
        original = (Cluster().set_num_stations(3).set_arrival_rate(0.4).set_service_rate(1.0)
                    .set_scheduling(SchedStrategy.FCFS).set_station_servers([2, 1, 1]).build())
    assert_average_tables_match(SolverMVA(original).avg_table(), SolverMVA(lal_model(lal)).avg_table())


@pytest.mark.parametrize('p', [0.1, 0.3, 0.5, 0.9])
def test_tutorial_09_objective_matches(p):
    from line_solver.solvers.solver_mva.solver_mva import SolverMVA
    source = (ROOT / 'gettingstarted/tut09_opt_load_balancing.py').read_text().split('def objFun', 1)[0]
    source = source.replace('from scipy import optimize', '')
    ns = {'__name__': 'lal_original_tutorial'}
    exec(compile(source, 'tut09_opt_load_balancing.py', 'exec'), ns)
    ns['P'].set(ns['cclass'], ns['cclass'], ns['delay'], ns['queue1'], p)
    ns['P'].set(ns['cclass'], ns['cclass'], ns['delay'], ns['queue2'], 1-p)
    ns['model'].relink(ns['P'])
    spec = parse_network((ROOT / 'advanced/lal/tut09_load_balance.lal').read_text())
    translated = build_network(spec, {'p': p})
    assert_fields_match(ns['model'], translated)
    assert_average_tables_match(SolverMVA(ns['model'], method='exact').avg_table(),
                                SolverMVA(translated, method='exact').avg_table())


def test_tutorial_11_ln_results_match():
    from line_solver.lal.layered import build_layered
    from line_solver.solvers.solver_ln.solver_ln import SolverLN
    from line_solver.solvers.solver_mva.solver_mva import SolverMVA
    path = ROOT / 'gettingstarted/tut11_lqn_basics.py'
    ns = {'__name__': 'lal_original_tutorial', '__file__': str(path)}
    exec(compile(path.read_text(), str(path), 'exec'), ns)
    original = ns['tut11_lqn_basics']()
    translated = build_layered((ROOT / 'advanced/lal/tut11_layered.lal').read_text())
    a = SolverLN(original, lambda m: SolverMVA(m), verbose=False).avg_table()
    b = SolverLN(translated, lambda m: SolverMVA(m), verbose=False).avg_table()
    for col in ('QLen', 'Util', 'RespT', 'Tput'):
        np.testing.assert_allclose(a[col].to_numpy(dtype=float), b[col].to_numpy(dtype=float), rtol=1e-9, atol=1e-10, equal_nan=True)


def test_tutorial_13_posterior_is_refused_as_non_markovian():
    # the posterior tutorial declares a Prior service law, which LAL refuses
    from line_solver.api.io.errors import LineUnsupportedError
    with pytest.raises(LineUnsupportedError, match='Prior') as info:
        lal_model('tut13_posterior.lal')
    assert info.value.identifier == 'LINE:unsupported:NonMarkovian'


def test_tutorial_12_env_results_match():
    import textwrap
    from line_solver.lal.environment import build_environment
    from line_solver.environment import SolverENV
    from line_solver.solvers.solver_fld import SolverFLD
    path = ROOT / 'gettingstarted/tut12_random_env.py'
    source = path.read_text()
    head = source.split('def main():', 1)[0]
    body = source.split('def main():', 1)[1].split('    # Block 3:', 1)[0]
    ns = {'__name__': 'lal_original_tutorial', '__file__': str(path)}
    exec(compile(head + '\n' + textwrap.dedent(body), str(path), 'exec'), ns)
    translated = build_environment((ROOT / 'advanced/lal/tut12_random_env.lal').read_text(),
                                   (ROOT / 'advanced/lal/tut12_env_base.lal').read_text())
    a = SolverENV(ns['env'], lambda m: SolverFLD(m)).getAvgTable()
    b = SolverENV(translated, lambda m: SolverFLD(m)).getAvgTable()
    assert_average_tables_match(a, b)
    from line_solver.solvers.solver_mva.solver_mva import SolverMVA
    for original_stage, translated_stage in zip(ns['env'].getEnsemble(), translated.getEnsemble()):
        assert_average_tables_match(SolverMVA(original_stage).avg_table(), SolverMVA(translated_stage).avg_table())


def test_tutorial_09_optimization_matches():
    from scipy.optimize import fminbound
    from line_solver.solvers.solver_mva.solver_mva import SolverMVA
    source = (ROOT / 'gettingstarted/tut09_opt_load_balancing.py').read_text().split('def objFun', 1)[0]
    ns = {'__name__': 'lal_original_tutorial'}
    exec(compile(source, 'tut09_opt_load_balancing.py', 'exec'), ns)
    spec = parse_network((ROOT / 'advanced/lal/tut09_load_balance.lal').read_text())
    def original_objective(p):
        ns['P'].set(ns['cclass'], ns['cclass'], ns['delay'], ns['queue1'], p)
        ns['P'].set(ns['cclass'], ns['cclass'], ns['delay'], ns['queue2'], 1 - p)
        ns['model'].relink(ns['P'])
        return SolverMVA(ns['model'], method='exact').avg_sys_resp_t()[0]
    def lal_objective(p):
        return SolverMVA(build_network(spec, {'p': p}), method='exact').avg_sys_resp_t()[0]
    np.testing.assert_allclose(fminbound(original_objective, 0, 1),
                               fminbound(lal_objective, 0, 1), rtol=1e-8, atol=1e-9)


@pytest.mark.parametrize('cutoff', [2, 4])
def test_tutorial_02_fitted_ctmc_results_match(cutoff):
    from line_solver import Replayer
    from line_solver.solvers.solver_ctmc.solver_ctmc import SolverCTMC
    original = original_model('tut02_mg1_multiclass_solvers.py', 'ldesAvgTable =')
    trace = str((ROOT / 'gettingstarted/example_trace.txt').resolve())
    original.getNodeByName('Queue').set_service(original.classes[1], Replayer(trace).fit_aph())
    a = SolverCTMC(original, cutoff=cutoff, config={'nonmkv': 'none'}).avg_table()
    b = SolverCTMC(lal_model('tut02_multiclass_aph.lal'), cutoff=cutoff, config={'nonmkv': 'none'}).avg_table()
    assert_average_tables_match(a, b)


def test_tutorial_06_cache_seeded_ssa_matches():
    from line_solver.solvers.solver_ssa.solver_ssa import SolverSSA
    original = original_model('tut06_cache_lru_zipf.py', 'ssaAvgTablePara =')
    translated = lal_model('tut06_cache.lal')
    a = SolverSSA(original, samples=100, seed=1, method='serial').avg_table()
    b = SolverSSA(translated, samples=100, seed=1, method='serial').avg_table()
    assert_average_tables_match(a, b)


@pytest.mark.parametrize('lal,policy', [('tut04_lb_random.lal', 'RAND'), ('tut04_lb_roundrobin.lal', 'RROBIN')])
def test_tutorial_04_seeded_ssa_matches(lal, policy):
    from line_solver import RoutingStrategy
    from line_solver.solvers.solver_ssa.solver_ssa import SolverSSA
    original = original_model('tut04_lb_routing.py', 'ldesAvgTable =')
    if policy == 'RROBIN':
        original.reset()
        original.getNodeByName('LB').set_routing(original.classes[0], RoutingStrategy.RROBIN)
    a = SolverSSA(original, samples=500, seed=23000, method='serial').avg_table()
    b = SolverSSA(lal_model(lal), samples=500, seed=23000, method='serial').avg_table()
    assert_average_tables_match(a, b)


def test_tutorial_02_trace_is_refused_as_non_markovian():
    # the trace-driven variant declares a Replayer service law, which LAL refuses;
    # the APH-fitted variant (tut02_multiclass_aph.lal) is Markovian and still builds
    from line_solver.api.io.errors import LineUnsupportedError
    with pytest.raises(LineUnsupportedError, match='Replayer') as info:
        lal_model('tut02_multiclass.lal')
    assert info.value.identifier == 'LINE:unsupported:NonMarkovian'
    assert lal_model('tut02_multiclass_aph.lal').get_struct().nstations > 0


@pytest.mark.parametrize('lal,policy', [('tut04_lb_random.lal', 'RAND'), ('tut04_lb_roundrobin.lal', 'RROBIN')])
def test_tutorial_04_seeded_ldes_matches(lal, policy):
    from line_solver import LDES, RoutingStrategy
    original = original_model('tut04_lb_routing.py', 'ldesAvgTable =')
    if policy == 'RROBIN':
        original.reset()
        original.getNodeByName('LB').set_routing(original.classes[0], RoutingStrategy.RROBIN)
    assert_average_tables_match(LDES(original, samples=200, seed=23000).avg_table(),
                                LDES(lal_model(lal), samples=200, seed=23000).avg_table())


def test_tutorial_16_seeded_ldes_matches():
    from line_solver import LDES
    original = original_model('tut16_queueing_petri_net.py', 'print(SolverLDES')
    assert_average_tables_match(LDES(original, samples=200, seed=23000).avg_table(),
                                LDES(lal_model('tut16_queueing_petri.lal'), samples=200, seed=23000).avg_table())


def test_tutorial_08_fluid_response_distributions_match():
    from line_solver.solvers.solver_fld import SolverFLD
    a = SolverFLD(original_model('tut08_respt_cdf.py', '# Block 4: solution')).cdf_resp_t()
    b = SolverFLD(lal_model('tut08_respt.lal')).cdf_resp_t()
    assert_nested_equal(a, b)


def test_tutorial_10_departure_samples_match():
    from line_solver import gallery_merl1
    from line_solver.solvers.solver_ctmc.solver_ctmc import SolverCTMC
    original = gallery_merl1()[0]
    a = SolverCTMC(original, cutoff=150, seed=23000).sample_sys_aggr(1000)
    b = SolverCTMC(lal_model('tut10_departure.lal'), cutoff=150, seed=23000).sample_sys_aggr(1000)
    def events(sample):
        return [(e.event, e.node, e.class_idx if hasattr(e, 'class_idx') else getattr(e, 'jobclass', None), e.t) for e in sample.event]
    ea, eb = events(a), events(b)
    assert len(ea) == len(eb)
    for x, y in zip(ea, eb):
        assert x[:3] == y[:3]
        assert x[3] == pytest.approx(y[3], rel=1e-12, abs=1e-12)


def test_tutorial_17_seeded_ssa_matches():
    from line_solver.solvers.solver_ssa.solver_ssa import SolverSSA
    original = original_model('tut17_colored_gspn.py', 'print(SolverCTMC')
    a = SolverSSA(original, samples=500, seed=23000).avg_table()
    b = SolverSSA(lal_model('tut17_colored_gspn.lal'), samples=500, seed=23000).avg_table()
    assert_average_tables_match(a, b)


def test_tutorial_01_seeded_ldes_matches():
    from line_solver import LDES
    original = original_model('tut01_mm1_basics.py', '# Block 4: solution')
    assert_average_tables_match(LDES(original, samples=1000, seed=23000).avg_table(),
                                LDES(lal_model('tut01_mm1.lal'), samples=1000, seed=23000).avg_table())


def test_tutorial_14_roundrobin_structure():
    from line_solver import Cluster, SchedStrategy, RoutingStrategy
    original = (Cluster().set_num_stations(3).set_arrival_rate(0.4).set_service_rate(1.0)
                .set_scheduling(SchedStrategy.PS).set_dispatching(RoutingStrategy.RROBIN).build())
    translated = lal_model('tut14_cluster_roundrobin.lal')
    assert_fields_match(original, translated)
    np.testing.assert_equal(original.get_struct().routing, translated.get_struct().routing)


def test_tutorial_07_cache_mva_results_match():
    from line_solver.solvers.solver_mva.solver_mva import SolverMVA
    original = original_model('tut07_delayed_hit_cache.py', 'NC(model).get_avg_table()')
    translated = lal_model('tut07_delayed_hit.lal')
    assert_average_tables_match(SolverMVA(original).avg_table(), SolverMVA(translated).avg_table())
    for method in ('get_hit_ratio', 'get_miss_ratio', 'get_residt'):
        np.testing.assert_allclose(getattr(original.getNodeByName('Cache'), method)(),
                                   getattr(translated.getNodeByName('Cache'), method)(), equal_nan=True)


@pytest.mark.parametrize('lal,disabled', [('tut05_completes.lal', False), ('tut05_completes_disabled.lal', True)])
def test_tutorial_05_system_nc_results_match(lal, disabled):
    from line_solver.solvers.solver_nc.solver_nc import SolverNC
    original = original_model('tut05_completes_flag.py', 'sn = model.struct()')
    if disabled:
        original.classes[0].completes = False
        original.classes[1].completes = False
    a = SolverNC(original).avg_sys_table()
    b = SolverNC(lal_model(lal)).avg_sys_table()
    for column in ('SysRespT', 'SysTput'):
        np.testing.assert_allclose(np.asarray(a[column], dtype=float), np.asarray(b[column], dtype=float), rtol=1e-10, atol=1e-12)


def test_supplementary_bounds_tutorial_results_match():
    from line_solver.solvers.solver_mva.solver_mva import SolverMVA
    from line_solver import SolverBA
    original = original_model('tut15_bound_analysis.py', '# Block 2: the exact reference')
    translated = lal_model('tut15_bounds.lal')
    assert_fields_match(original, translated)
    assert_average_tables_match(SolverMVA(original, 'exact').avg_table(), SolverMVA(translated, 'exact').avg_table())
    for method in ('aba.upper', 'bjb.upper', 'gb.upper'):
        a = SolverBA(original, method).get_bounds()
        b = SolverBA(translated, method).get_bounds()
        for key in ('Tlower', 'Tupper'):
            np.testing.assert_allclose(a[key], b[key], rtol=1e-10, atol=1e-12, equal_nan=True)


def test_tutorial_03_state_space_and_generator_match():
    from line_solver.solvers.solver_ctmc.solver_ctmc import SolverCTMC
    a = SolverCTMC(original_model('tut03_repairmen.py', '# Block 4: solution'))
    b = SolverCTMC(lal_model('tut03_repairmen.lal'))
    assert_nested_equal(a.getStateSpace(), b.getStateSpace())
    assert_nested_equal(a.getGenerator(), b.getGenerator())


def test_tutorial_16_reference_network():
    from line_solver import Network, Delay, Queue, ClosedClass, SchedStrategy, Exp
    from line_solver.solvers.solver_mva.solver_mva import SolverMVA
    original = Network('Reference')
    think = Delay(original, 'Think'); cpu = Queue(original, 'CPU', SchedStrategy.FCFS)
    jobs = ClosedClass(original, 'Jobs', 4, think, 0)
    think.set_service(jobs, Exp(0.5)); cpu.set_service(jobs, Exp(1.5))
    original.link(Network.serial_routing(think, cpu))
    translated = lal_model('tut16_reference.lal')
    assert_fields_match(original, translated)
    assert_average_tables_match(SolverMVA(original).avg_table(), SolverMVA(translated).avg_table())


def test_supplementary_scb_bounds_tutorial():
    from line_solver import Network, Queue, ClosedClass, Exp, SchedStrategy, SolverBA
    original = Network('ScbDemo')
    s1 = Queue(original, 'S1', SchedStrategy.PS)
    s2 = Queue(original, 'S2', SchedStrategy.PS)
    s3 = Queue(original, 'S3', SchedStrategy.PS)
    cls = ClosedClass(original, 'C', 4, s1)
    s1.setService(cls, Exp(1 / 0.114)); s2.setService(cls, Exp(1 / 0.040)); s3.setService(cls, Exp(1 / 0.062))
    original.link(Network.serialRouting(s1, s2, s3))
    translated = lal_model('tut15_scb_bounds.lal')
    assert_fields_match(original, translated)
    a, b = SolverBA(original, 'scb.upper').get_bounds(), SolverBA(translated, 'scb.upper').get_bounds()
    for key in ('Tlower', 'Tupper'):
        np.testing.assert_allclose(a[key], b[key], rtol=1e-10, atol=1e-12)


def test_tutorial_09_complete_plot_curve():
    from line_solver.solvers.solver_mva.solver_mva import SolverMVA
    source = (ROOT / 'gettingstarted/tut09_opt_load_balancing.py').read_text().split('def objFun', 1)[0]
    ns = {'__name__': 'lal_original_tutorial'}
    exec(compile(source, 'tut09_opt_load_balancing.py', 'exec'), ns)
    spec = parse_network((ROOT / 'advanced/lal/tut09_load_balance.lal').read_text())
    for p in np.arange(0.01, 1, 0.01):
        ns['P'].set(ns['cclass'], ns['cclass'], ns['delay'], ns['queue1'], p)
        ns['P'].set(ns['cclass'], ns['cclass'], ns['delay'], ns['queue2'], 1 - p)
        ns['model'].relink(ns['P'])
        a = SolverMVA(ns['model'], method='exact').avg_sys_resp_t()[0]
        b = SolverMVA(build_network(spec, {'p': p}), method='exact').avg_sys_resp_t()[0]
        np.testing.assert_allclose(a, b, rtol=1e-9, atol=1e-10)


def test_tutorial_10_queue_measures_match():
    from line_solver import gallery_merl1
    from line_solver.solvers.solver_ctmc.solver_ctmc import SolverCTMC
    original = gallery_merl1()[0]
    translated = lal_model('tut10_departure.lal')
    a = SolverCTMC(original, cutoff=150, seed=23000)
    b = SolverCTMC(translated, cutoff=150, seed=23000)
    assert_average_tables_match(a.avg_table(), b.avg_table())
    assert_nested_equal(a.avg_wait_t(), b.avg_wait_t())


def test_tutorial_11_lqns_results_match():
    from line_solver import LQNS
    from line_solver.lal.layered import build_layered
    if not LQNS.isAvailable():
        pytest.skip('LQNS executable is unavailable')
    path = ROOT / 'gettingstarted/tut11_lqn_basics.py'
    ns = {'__name__': 'lal_original_tutorial', '__file__': str(path)}
    exec(compile(path.read_text(), str(path), 'exec'), ns)
    original = ns['tut11_lqn_basics']()
    translated = build_layered((ROOT / 'advanced/lal/tut11_layered.lal').read_text())
    a, b = LQNS(original).avg_table(), LQNS(translated).avg_table()
    assert list(a['Node']) == list(b['Node'])
    assert list(a['NodeType']) == list(b['NodeType'])
    for col in ('QLen', 'Util', 'RespT', 'ResidT', 'ArvR', 'Tput'):
        np.testing.assert_allclose(a[col].to_numpy(dtype=float), b[col].to_numpy(dtype=float), rtol=1e-9, atol=1e-10, equal_nan=True)
