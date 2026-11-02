"""
Native Python implementations of LINE API algorithms.

This module provides pure Python/NumPy/SciPy implementations of the
queueing network analysis algorithms.

Implemented Modules:
    sn: Service network utilities (predicates, transforms, 69+ functions)
    qsys: Single-queue analysis (M/M/1, M/M/k, M/G/1, G/G/1 approx, 17 functions)
    dqsys: Discrete-time (slotted) single-queue analysis
    dpfqn: Discrete-time product-form queueing networks
    sim: Simulation output analysis (FQUEST/FIRQUEST quantile confidence intervals)
    mc: Markov chain analysis (CTMC, DTMC solvers, 21 functions)
    pfqn: Product-form queueing network algorithms (MVA family, 64 functions)
    mam: Matrix-analytic methods (QBD, MAP, PH, APH fitting)
    cache: Cache system analysis (TTL, LRU, FIFO, 34 functions)
    aoi: Age of Information analysis (FCFS, LCFS, LST, 23 functions)
    polling: Polling system analysis (gated, exhaustive, k-limited)
    moment: Moment conversions for discrete distributions (raw, central, factorial,
        binomial, upward-factorial, negative-binomial; 20 functions)
    lossn: Loss network analysis (Manjunath-Sikdar, Erlang fixed point, MCI)
    map: MAP-driven queue analysis (MAP/M/1-PS)
    trace: Trace analysis functions (statistics, correlation, IDI/IDC)
    mmdp: Markov-Modulated Deterministic Process (fluid queue modeling)
    npfqn: Non-product-form approximations (traffic merge/split, nonexp approx)
    mdd: Decision-diagram state-space storage and Miner-Ciardo-Donatelli
        level aggregation (MDD, reachset, mcd, descriptor, ps)
    spn: Stochastic Petri net analysis (descriptor, invariants, measures)
    lsn: Layered stochastic network utilities (max multiplicity)
    snc: Stochastic network calculus (MGF envelopes, delay/backlog quantiles)
    mapqn: MAP queueing network bounds (LP-based)
    me: Maximum Entropy methods (open queueing networks)
    io: I/O utilities (logging, XML I/O, code generation, model adapters)

Usage:
    from line_solver.api import qsys
    result = qsys.qsys_mm1(0.5, 1.0)

    from line_solver.api import mc
    pi = mc.ctmc_solve(Q)
"""

# Fully implemented modules
__all__ = [
    'sn',        # Service network utilities (69 functions)
    'qsys',      # Single-queue analysis (17 functions)
    'dqsys',     # Discrete-time single-queue analysis
    'dpfqn',     # Discrete-time product-form networks
    'sim',       # Simulation output analysis (steady-state quantile intervals)
    'mc',        # Markov chain analysis (21 functions)
    'pfqn',      # Product-form queueing networks (64 functions)
    'mam',       # Matrix-analytic methods (14 functions)
    'cache',     # Cache system analysis (34 functions)
    'da',        # Decomposition-aggregation toolkit (fixed-point driver)
    'polling',   # Polling system analysis (3 functions)
    'lossn',     # Loss network analysis (4 functions)
    'map',       # MAP-driven queue analysis (1 function)
    'trace',     # Trace analysis (16 functions)
    'perm',      # Matrix permanent computation
    'lti',       # Laplace Transform Inversion (Euler, Talbot, Gaver-Stehfest)
    'moment',    # Moment conversions for discrete distributions (20 functions)
    'mmdp',      # Markov-Modulated Deterministic Process (fluid queues)
    'fes',       # Flow-Equivalent Server analysis (3 functions)
    'npfqn',     # Non-product-form approximations (5 functions)
    'sum',       # Summation method SUM/ESUM and closing method (2 functions)
    'mdd',       # Decision-diagram state storage and level aggregation (8 entries)
    'spn',       # Stochastic Petri net analysis (5 functions)
    'lsn',       # Layered stochastic network utilities (1 function)
    'snc',       # Stochastic network calculus (16 functions)
    'mapqn',     # MAP queueing network bounds (2 algorithms)
    'me',        # Maximum Entropy methods (1 function)
    'io',        # I/O and model transformation utilities
    'wf',        # Workflow analysis (pattern detection, AUTO integration)
]

import importlib as _importlib
import importlib.abc as _importlib_abc
import importlib.machinery as _importlib_machinery
import sys as _sys

_THIRDPARTY_ALIASES = {
    'aoi': 'line_solver.lib.thirdparty.aoi',
    'butools': 'line_solver.lib.thirdparty.butools',
    'fj': 'line_solver.lib.thirdparty.fj',
    'qmam': 'line_solver.lib.thirdparty.qmam',
    'smc': 'line_solver.lib.thirdparty.smc',
    'm3a': 'line_solver.lib.m3a',
    'kpctoolbox': 'line_solver.lib.kpctoolbox',
}

_API_PREFIX_ALIASES = {
    'line_solver.api.' + _k: _v for _k, _v in _THIRDPARTY_ALIASES.items()
}


class _ApiAliasFinder(_importlib_abc.MetaPathFinder):
    """Redirect deep imports like `from line_solver.api.butools.ph import ...` to `line_solver.lib.*` on demand."""

    def find_spec(self, fullname, path, target=None):
        for prefix, real_prefix in _API_PREFIX_ALIASES.items():
            if fullname == prefix or fullname.startswith(prefix + '.'):
                real_name = real_prefix + fullname[len(prefix):]
                real_mod = _importlib.import_module(real_name)
                _sys.modules[fullname] = real_mod
                return _importlib_machinery.ModuleSpec(fullname, None)
        return None


if not any(type(f).__name__ == '_ApiAliasFinder' for f in _sys.meta_path):
    _sys.meta_path.insert(0, _ApiAliasFinder())


def __getattr__(name):
    if name in __all__:
        mod = _importlib.import_module('.' + name, __name__)
        globals()[name] = mod
        return mod
    if name in _THIRDPARTY_ALIASES:
        target = _THIRDPARTY_ALIASES[name]
        mod = _importlib.import_module(target)
        _sys.modules[__name__ + '.' + name] = mod
        globals()[name] = mod
        return mod
    raise AttributeError(f"module '{__name__}' has no attribute '{name}'")
