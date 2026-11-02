"""
Third-party solver wrappers (client side).

These solvers do not implement analysis in native Python; they serialize the
model to an external artifact and shell out to a separate tool, exchanging data
across a serialized (JSON/XML) boundary rather than an in-process object:

- ``solver_jmt``  -> Java Modelling Tools (JMT.jar) via .jsimg
- ``solver_lqns`` -> the ``lqns``/``lqsim`` binaries, and ``qnsolver`` on a flat Network
- ``solver_ldes`` -> the LDES simulation engine (ldes.jar / native
  binary) via ``model.json`` in and ``result.json`` out (fully JSON-mediated)

Kept here to separate results that depend on an external installation from the
native analytical/simulation engines. Public import paths are unchanged: the
``Solver*`` classes are re-exported from ``line_solver.solvers`` and
``line_solver``.
"""

import importlib as _importlib

_LAZY_SUBMODULES = {
    'SolverJMT': '.solver_jmt',
    'SolverJMTOptions': '.solver_jmt',
    'SolverLQNS': '.solver_lqns',
    'LQNSOptions': '.solver_lqns',
    'LQNSResult': '.solver_lqns',
    'LDESOptions': '.solver_ldes.ldes_options',
    'LDESResult': '.solver_ldes.ldes_options',
    'SolverLDES': '.solver_ldes.solver_ldes',
}


def __getattr__(name):
    submod_name = _LAZY_SUBMODULES.get(name)
    if submod_name is not None:
        if name == 'SolverLDES':
            try:
                mod = _importlib.import_module(submod_name, __name__)
                val = getattr(mod, name)
            except ImportError:
                val = None
        else:
            mod = _importlib.import_module(submod_name, __name__)
            val = getattr(mod, name)
        globals()[name] = val
        return val
    raise AttributeError(f"module '{__name__}' has no attribute '{name}'")


__all__ = [
    'SolverJMT', 'SolverJMTOptions',
    'SolverLQNS', 'LQNSOptions', 'LQNSResult',
    'SolverLDES', 'LDESOptions', 'LDESResult',
]
