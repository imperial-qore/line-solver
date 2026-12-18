"""
LINE Solver for Python - Queueing Network Analysis

LINE (Library for INteractive Evaluation) is a library for analyzing queueing
networks via analytical methods and simulation. This Python package provides
native Python implementations of the LINE solver algorithms.

Key Features:
- Analytical solvers (MVA, Fluid, NC, CTMC, SSA)
- Support for open, closed, and mixed networks
- Layered queueing networks (LQN) for software models
- Rich set of probability distributions
- Performance metrics and statistical analysis

Basic Usage:
    >>> from line_solver import *
    >>> model = Network('MyModel')
    >>> source = Source(model, 'Source')
    >>> queue = Queue(model, 'Queue', SchedStrategy.FCFS)
    >>> sink = Sink(model, 'Sink')
    >>>
    >>> jobclass = OpenClass(model, 'Class1')
    >>> source.setArrival(jobclass, Exp(1.0))
    >>> queue.setService(jobclass, Exp(2.0))
    >>>
    >>> model.link(Network.serial_routing([source, queue, sink]))
    >>> solver = SolverMVA(model)
    >>> results = solver.avg_table()
    >>> print(results)

For more information, see https://line-solver.sf.net
"""

import pandas as pd
import numpy as np
import os
import sys

pd.set_option('display.max_rows', None)
pd.set_option('display.max_columns', None)
pd.set_option('display.precision', 5)


class GlobalImport:
    def __enter__(self):
        return self

    def __call__(self):
        import inspect
        self.collector = inspect.getargvalues(inspect.getouterframes(inspect.currentframe())[1].frame).locals

    def __exit__(self, *args):
        try:
            globals().update(self.collector)
        except AttributeError:  # __call__ never ran, so there is nothing to export
            pass


def lineRootFolder():
    """
    Get the root folder path of the LINE solver installation.

    Returns:
        str: Absolute path to the LINE solver root directory.
    """
    return os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))


def lineDefaults():
    """
    Get default solver options.

    MATLAB-style function to return default solver configuration options.

    Returns:
        OptionsDict: Dictionary-like object with default solver options.
    """
    from .solvers import Solver
    return Solver.default_options()


def is_interactive():
    import __main__ as main
    return not hasattr(main, '__file__')


def native_to_array(data):
    """
    Convert input data to a numpy array.

    Args:
        data: Input data (numpy array, list, or matrix-like object)

    Returns:
        numpy array representation
    """
    return np.asarray(data)


def jlineMatrixFromArray(data):
    """
    Convert input data to a numpy array (Native compatibility alias).
    
    In the wrapper version, this converts to a Java Matrix.
    In the native version, this ensures we have a numpy array.
    """
    return np.asarray(data)


def jlineMatrixToArray(data):
    """
    Convert input data to a numpy array (Native compatibility alias).
    
    In the wrapper version, this converts from a Java Matrix.
    In the native version, this ensures we have a numpy array.
    """
    return np.asarray(data)


# Import from standard modules
from . import api
from .api import __all__ as _API_ALL
from .constants import *
__version__ = GlobalConstants.Version
from .utils import *
from .solvers import Solver, SolverOptions, _LAZY_SOLVER_EXPORTS

# Import native Python implementations
from .lang import *
from .distributions import *

# Import from layered
from .layered import *

# Import workflow classes
from .lang import Workflow

# Import reward classes
from .lang import Reward, RewardState, RewardStateView

# Import environment (random environment models)
from .environment import Environment, SolverENV, SolverEnv, ENV

# The exception every deliberate LINE refusal raises, so a caller can
# `except LineError` instead of catching every RuntimeError in sight. It is
# re-homed onto the package the way numpy re-homes its own public exceptions:
# a traceback then ends in `line_solver.LineError`, not in the private
# `line_solver.api.io.logging.LineError` the reader has no business knowing.
# Unpickling still resolves, because the name is bound right here.
from .api.io.logging import LineError
LineError.__module__ = __name__
from .api.io.errors import (LineUnsupportedError, LineNumericalError, LineInputError,
                            LineExternalError, LineInternalError,
                            LineUnsupportedValueError, LineNumericalValueError)
for _cls in (LineUnsupportedError, LineNumericalError, LineInputError,
             LineExternalError, LineInternalError,
             LineUnsupportedValueError, LineNumericalValueError):
    _cls.__module__ = __name__
del _cls
# Ensure `line_solver.io` points to `line_solver.io` (not `line_solver.api.io`)
from . import io

# Import gallery after lang and distributions to avoid circular import
from .gallery import *

# Native implementations
from . import distributions

import importlib as _importlib

# Lazily loaded top-level symbols (keeps `import line_solver` and `from line_solver import *` fast)
_LAZY_TOPLEVEL_EXPORTS = {
    **{k: '.api' for k in _API_ALL if k != 'io'},
    **{k: '.solvers' for k in _LAZY_SOLVER_EXPORTS},
    'line_install': '.install',
    'qn2jsimg': '.api.io.jmt_io',
    'lqn2qn': '.api.io.converters',
    'lqn2pn': '.api.io.converters',
    'LQN2PN': '.io.lqn2pn',
    'ModelAdapter': '.io.model_adapter',
    'save_model': '.io.linemodel_io',
    'load_model': '.io.linemodel_io',
    'model_to_dict': '.io.linemodel_io',
    'model_from_dict': '.io.linemodel_io',
    'fes_map_aggregate': '.api.fes.map_fes',
    'fes_map_solve': '.api.fes.map_fes',
    'fes_map_interdeparture': '.api.fes.map_fes',
    'fes_map_moments': '.api.fes.map_fes',
    'fes_map_deaggregate': '.api.fes.map_fes',
    'map_exponential': '.api.mam.map_analysis',
    'save_pnml': '.io.pnml_io',
    'load_pnml': '.io.pnml_io',
    'WorkflowNet': '.api.wfn',
    'WFNPlace': '.api.wfn',
    'WFNTransition': '.api.wfn',
    'WFNArc': '.api.wfn',
    'WFNResource': '.api.wfn',
    'pnml_save': '.io.pnml_io',
    'pnml_load': '.io.pnml_io',
    'WfCommonsLoader': '.io.wfcommons_loader',
    'WfCommonsOptions': '.io.wfcommons_loader',
    'Cluster': '.gen',
    'NetworkGenerator': '.gen',
    'LayeredNetworkGenerator': '.gen',
    'cyclic_graph': '.gen',

    # see _kb/05-solvers-overview.md (LineOpt) / _kb/11-conventions-and-gotchas.md (long-tail gotchas) for rationale
    'OptimizationProblem': '.opt',
    'DecisionVariable': '.opt',
    'ServerAllocation': '.opt',
    'StationReplicas': '.opt',
    'RoutingProbabilities': '.opt',
    'ClassServiceMapping': '.opt',
    'ServiceRate': '.opt',
    'JobPopulation': '.opt',
    'ClassPriority': '.opt',
    'HostDemand': '.opt',
    'ActivityThinkTime': '.opt',
    'TaskThinkTime': '.opt',
    'TaskMultiplicity': '.opt',
    'TaskReplication': '.opt',
    'ProcessorMultiplicity': '.opt',
    'Objective': '.opt',
    'MinimizeCost': '.opt',
    'MaximizePerformance': '.opt',
    'MinimizeSystemResponseTime': '.opt',
    'Constraint': '.opt',
    'ResponseTimeConstraint': '.opt',
    'SystemResponseTimeConstraint': '.opt',
    'ThroughputConstraint': '.opt',
    'UtilizationConstraint': '.opt',
    'BudgetConstraint': '.opt',
    'LineOptSolver': '.opt',
    'LineOptSolverOptions': '.opt',
    'BisectionSolver': '.opt',
    'ParetoPoint': '.opt',
    'ParetoSweep': '.opt',
    'SubProblem': '.opt',
    'DecompositionWorkflow': '.opt',
    'EvaluationResult': '.opt',
    'OptimizationResult': '.opt',
    'SubProblemResult': '.opt',
    'WorkflowResult': '.opt',
    'LineEvaluator': '.opt',
}


def __getattr__(name):
    submod_name = _LAZY_TOPLEVEL_EXPORTS.get(name)
    if submod_name is not None:
        mod = _importlib.import_module(submod_name, __name__)
        val = getattr(mod, name)
        globals()[name] = val
        return val
    raise AttributeError(f"module '{__name__}' has no attribute '{name}'")


# see _kb/11-conventions-and-gotchas.md (Python long-tail low-hit gotchas) for rationale
import types as _types
__all__ = sorted((set([
    _name for _name in dir()
    if not _name.startswith('_')
    and not isinstance(globals().get(_name), _types.ModuleType)
]) | set(_LAZY_TOPLEVEL_EXPORTS.keys())) - set(_API_ALL))
del _types


def lineStart(verbose=True):
    """Print the LINE startup banner, as MATLAB's lineStart does.

    Importing line_solver stays silent, so this is the explicit entry point for
    a session banner. It also names where to obtain the algorithm attribution:
    LINE follows a pull-based model (as in Sage's sage.misc.citation), so
    nothing is printed during a solve.

    Args:
        verbose: print the banner when True

    Returns:
        the LINE version string
    """
    from .constants import GlobalConstants
    if verbose:
        print('Starting LINE version %s: StdOut=console, VerboseLevel=STD, '
              'DoChecks=true, CoarseTol=%.1e, FineTol=%.1e, Zero=%.1e, MaxInt=%d'
              % (GlobalConstants.Version, GlobalConstants.CoarseTol,
                 GlobalConstants.FineTol, GlobalConstants.Zero, GlobalConstants.MaxInt))
        print('Type model.help() for the solvers that support a model, '
              'solver.libraries() for third-party dependencies, '
              'solver.citations() for references.')
    return GlobalConstants.Version


line_start = lineStart


# RESULT RECORDING, off unless asked for. `LINE_RECORD_RESULTS=1` makes every
# result-table getter append what it returns to a process-wide buffer, together
# with the solver and method that produced it, so a consumer reads the values a
# script COMPUTED rather than the text it printed. That is how the parity suites
# assert against the shared goldens (see line_solver/result_recorder.py and
# python/tests/parity/). Imported last, because installing the hooks touches
# every solver module and they must already be defined; and imported at all only
# under the flag, so an ordinary run pays nothing.
if os.environ.get('LINE_RECORD_RESULTS'):
    from . import result_recorder as _result_recorder  # noqa: F401,E402
