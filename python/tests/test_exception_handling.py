"""Failures must retain their meaning through solver selection and public entry points."""
import json
import subprocess
import traceback
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from line_solver import (
    ClosedClass, Delay, Exp, LineExternalError, LineInputError, LineInternalError, LineNumericalError,
    LineUnsupportedError, Network, OpenClass, Queue, SchedStrategy, Sink, SolverAUTO,
    SolverMAM, SolverMVA, Source,
)
from line_solver import _timeutil, cli
from line_solver.api.io.error_bridge import foreign_line_error
from line_solver.solvers import cpp_dispatch, jar_dispatch


@pytest.fixture
def model():
    network = Network('single queue')
    source = Source(network, 'source')
    queue = Queue(network, 'queue', SchedStrategy.FCFS)
    sink = Sink(network, 'sink')
    jobs = OpenClass(network, 'jobs')
    source.setArrival(jobs, Exp(1))
    queue.setService(jobs, Exp(4))
    network.link(network.serialRouting(source, queue, sink))
    return network


@pytest.mark.parametrize(('intent', 'expected'), [
    ('exact', ['MVA']),
    ('sim', ['LDES', 'SSA']),
])
def test_auto_retries_only_eligible_candidates(model, monkeypatch, intent, expected):
    auto = SolverAUTO(model, intent, verbose=False)
    attempted = []

    def create(name, method=None):
        def run():
            attempted.append(name)
            if name == expected[-1]:
                raise LineExternalError('last backend failed', error_id='LINE:external:Java')
            raise LineUnsupportedError('first refusal', error_id='LINE:unsupported:Method')
        return SimpleNamespace(supportsModelMethod=lambda method: True, runAnalyzer=run)

    monkeypatch.setattr(auto, '_create_solver', create)
    with pytest.raises(LineExternalError, match='Last error: last backend failed') as failure:
        auto.getAvgTable()
    assert attempted == expected
    assert failure.value.__cause__.identifier == failure.value.identifier == 'LINE:external:Java'


@pytest.mark.parametrize('method', ['default', 'exact'])
def test_auto_propagates_terminal_probe_errors(model, monkeypatch, method):
    auto = SolverAUTO(model, method, verbose=False)
    failure = LineInputError('invalid model', error_id='LINE:input:Model')

    def gate(self, candidate_method):
        if candidate_method == method:
            raise failure
        return True, ''

    monkeypatch.setattr(SolverMVA, 'supportsModelMethod', gate)
    with pytest.raises(LineInputError) as caught:
        auto.getAvgTable()
    assert caught.value is failure


def test_failed_method_probe_does_not_claim_support(model, monkeypatch):
    auto = SolverAUTO(model, 'exact', verbose=False)
    def gate(self, method):
        if method == 'exact':
            raise LineUnsupportedError('cannot run exact')
        return True, ''
    monkeypatch.setattr(SolverMVA, 'supportsModelMethod', gate)
    with pytest.raises(LineUnsupportedError, match='no exact solver'):
        auto.getAvgTable()


def test_sim_getter_fallback_stays_with_simulators(model, monkeypatch):
    auto = SolverAUTO(model, 'sim', verbose=False)
    attempted = []
    def create(name, method=None):
        def measure():
            attempted.append(name)
            if name == 'LDES':
                raise LineUnsupportedError('measure unavailable')
            return 4
        return SimpleNamespace(supportsModelMethod=lambda method: True,
                               runAnalyzer=lambda: None, getAvgQLen=measure)
    monkeypatch.setattr(auto, '_create_solver', create)
    assert auto.getAvgQLen() == 4
    assert attempted == ['LDES', 'SSA']
    assert auto.getSelectedSolverName() == 'SSA'


def test_percentiles_only_substitute_for_an_absent_law(model, monkeypatch):
    solver = SolverMAM(model, verbose=False)
    failure = LineNumericalError('time budget expired', error_id='LINE:numerical:Timeout')
    cdf = Mock(side_effect=failure)
    monkeypatch.setattr(solver, 'getCdfRespT', cdf)
    with pytest.raises(LineNumericalError) as caught:
        solver.getPerctRespT([95])
    assert caught.value is failure
    cdf.side_effect = None
    cdf.return_value = []
    _, table = solver.getPerctRespT([95])
    assert table['P95'].iloc[0] == pytest.approx(0.9985774245)


def test_cli_mixed_batch_keeps_the_result_and_returns_failure(model, monkeypatch, capsys):
    failure = LineInputError('invalid model', error_id='LINE:input:Model')
    solver = SimpleNamespace(avg_table=lambda: [1], avg_sys_table=Mock(side_effect=failure))
    monkeypatch.setattr(cli, 'load_model', lambda *args: model)
    monkeypatch.setattr(cli, 'solve_model', lambda *args: solver)
    with pytest.raises(SystemExit) as caught:
        cli.run_cli(['-f', 'model.json', '-a', 'avg,sys', '-o', 'json', '-v', 'silent'])
    assert caught.value.code == 1
    captured = capsys.readouterr()
    assert json.loads(captured.out) == {
        'avg': [1], 'errors': {'sys': {'error': 'invalid model', 'errorId': failure.identifier}},
    }
    assert failure.identifier in captured.err


@pytest.mark.parametrize('solver', [SimpleNamespace(), SimpleNamespace(avg_sys_table=lambda: None)])
def test_cli_missing_analysis_returns_failure(model, solver, monkeypatch, capsys):
    monkeypatch.setattr(cli, 'load_model', lambda *args: model)
    monkeypatch.setattr(cli, 'solve_model', lambda *args: solver)
    with pytest.raises(SystemExit) as caught:
        cli.run_cli(['-f', 'model.json', '-a', 'sys', '-o', 'json', '-v', 'silent'])
    assert caught.value.code == 1
    captured = capsys.readouterr()
    assert json.loads(captured.out)['errorId'] == 'LINE:unsupported:Analysis'
    assert 'sys' in captured.err


def test_request_parser_keeps_exits_local(capsys):
    with pytest.raises(LineInputError) as caught:
        cli._parse_request_args(['--unknown-option'])
    assert caught.value.identifier == 'LINE:input:Argument'
    assert '--unknown-option' in str(caught.value)
    assert 'usage:' in cli._parse_request_args(['--help'])[1]
    parsed, reply = cli._parse_request_args(['-a', 'avg'])
    assert parsed.analysis == 'avg' and reply is None
    assert capsys.readouterr() == ('', '')


@pytest.mark.parametrize('engine', ['java', 'cpp'])
@pytest.mark.parametrize('local_limit', [0.05, None])
def test_bridge_timeout_preserves_whichever_deadline_fired(monkeypatch, engine, local_limit):
    def time_out(cmd, *, timeout, **kwargs):
        raise subprocess.TimeoutExpired(cmd, timeout)
    monkeypatch.setattr(subprocess, 'run', time_out)
    with _timeutil.arm(120) as scope:
        with pytest.raises(LineNumericalError if local_limit is None else subprocess.TimeoutExpired) as caught:
            if engine == 'java':
                jar_dispatch._run_budgeted(['java'], local_limit, None, 'java')
            else:
                cpp_dispatch._run_line_cli('line-cli', ['line-cli'], local_limit)
        assert scope.tripped == (local_limit is None)
        if scope.tripped:
            assert caught.value.identifier == 'LINE:numerical:Timeout'


def test_error_class_agrees_with_the_identifier():
    opts = SimpleNamespace(config={'layering': 'unknown'})
    with pytest.raises(LineInputError) as caught:
        cpp_dispatch._ln_knobs(SimpleNamespace(options=opts))
    assert caught.value.identifier == 'LINE:input:Option'
    with pytest.raises(LineInternalError) as mismatch:
        LineUnsupportedError('invalid construction', error_id='LINE:input:Option')
    assert mismatch.value.identifier == 'LINE:internal:BadErrorId'


def test_ddpp_missing_reference_service_is_bad_input():
    from line_solver.solvers.solver_fld.methods.ddpp import solver_fluid_ddpp
    network = Network('closed')
    delay = Delay(network, 'reference')
    queue = Queue(network, 'queue', SchedStrategy.PS)
    jobs = ClosedClass(network, 'jobs', 2, delay)
    delay.setService(jobs, Exp(1))
    queue.setService(jobs, Exp(4))
    network.link(network.serialRouting(delay, queue))
    struct = network.getStruct()
    struct.proc[0][0] = None
    with pytest.raises(LineInputError, match='reference station') as caught:
        solver_fluid_ddpp(struct, SimpleNamespace())
    assert caught.value.identifier == 'LINE:input:Model'


@pytest.mark.parametrize('payload', [None, {'errorId': 'LINE:internal:BadErrorId'}])
def test_foreign_bad_error_id_is_a_valid_internal_diagnostic(payload):
    exc = foreign_line_error('foreign failure', '[LINE:internal:BadErrorId]', 'Cpp', payload)
    assert isinstance(exc, LineInternalError)
    assert exc.identifier == 'LINE:internal:BadErrorId'
    malformed = foreign_line_error('bad identifier', '', 'Cpp', {'errorId': 'LINE:bogus:Option'})
    assert isinstance(malformed, LineExternalError)


def test_mcp_json_error_has_machine_readable_id():
    from line_solver.mcp_server import solve_model_file
    reply = json.loads(solve_model_file(content='inline', input_format='mat', output='json'))
    assert reply['errorId'] == 'LINE:input:Argument'


def test_mcp_analysis_failure_carries_the_solver_id(model, monkeypatch):
    from line_solver import mcp_server
    failure = LineNumericalError('integration failed', error_id='LINE:numerical:Integration')
    solver = SimpleNamespace(avg_table=Mock(side_effect=failure))
    monkeypatch.setattr(cli, 'load_model', lambda *args: model)
    monkeypatch.setattr(cli, 'solve_model', lambda *args: solver)
    reply = json.loads(mcp_server.solve_model_file(file='model.json', analysis='avg', output='json'))
    assert reply['errorId'] == failure.identifier
    assert 'integration failed' in reply['error']


@pytest.mark.parametrize('category', [LineUnsupportedError, LineExternalError, LineInternalError])
def test_getter_retains_cause(model, monkeypatch, category):
    solver = SolverMVA(model, verbose=False)
    cause = OSError('originating failure')

    def failing_analyzer():
        try:
            raise cause
        except OSError as exc:
            raise category('analysis failed') from exc

    monkeypatch.setattr(solver, 'runAnalyzer', failing_analyzer)
    with pytest.raises(category) as caught:
        solver.getAvgTable()
    assert caught.value.__cause__ is cause
    frames = [entry.name for entry in traceback.extract_tb(caught.value.__traceback__)]
    assert ('failing_analyzer' in frames) == (category is not LineUnsupportedError)
