"""
Native Python implementations of LINE solvers.

These implementations use pure Python/NumPy algorithms.
"""

from ._solver_base import Solver, SolverOptions

import importlib as _importlib

_LAZY_SOLVER_EXPORTS = {
    'SolverMVA': ('.solver_mva', 'SolverMVA'),
    'MVA': ('.solver_mva', 'SolverMVA'),
    'SolverBA': ('.solver_ba', 'SolverBA'),
    'BA': ('.solver_ba', 'SolverBA'),
    'SolverLN': ('.solver_ln', 'SolverLN'),
    'LN': ('.solver_ln', 'SolverLN'),
    'SolverLNOptions': ('.solver_ln', 'SolverLNOptions'),
    'SolverAUTO': ('.solver_auto', 'SolverAUTO'),
    'SolverAuto': ('.solver_auto', 'SolverAUTO'),
    'AUTO': ('.solver_auto', 'SolverAUTO'),
    'LINE': ('.solver_auto', 'SolverAUTO'),
    'SolverAUTOOptions': ('.solver_auto', 'SolverAUTOOptions'),
    'SolverAutoOptions': ('.solver_auto', 'SolverAUTOOptions'),
    'ModelAnalyzer': ('.solver_auto', 'ModelAnalyzer'),
    'SolverLQNS': ('.wrappers.solver_lqns', 'SolverLQNS'),
    'LQNS': ('.wrappers.solver_lqns', 'SolverLQNS'),
    'LQNSOptions': ('.wrappers.solver_lqns', 'LQNSOptions'),
    'LQNSResult': ('.wrappers.solver_lqns', 'LQNSResult'),
    'SolverLDES': ('.wrappers.solver_ldes.solver_ldes', 'SolverLDES'),
    'LDES': ('.wrappers.solver_ldes.solver_ldes', 'SolverLDES'),
    'LDESOptions': ('.wrappers.solver_ldes.ldes_options', 'LDESOptions'),
    'LDESResult': ('.wrappers.solver_ldes.ldes_options', 'LDESResult'),
    'SolverMAM': ('.solver_mam', 'SolverMAM'),
    'MAM': ('.solver_mam', 'SolverMAM'),
    'SolverMAMOptions': ('.solver_mam', 'SolverMAMOptions'),
    'SolverAG': ('.solver_ag', 'SolverAG'),
    'AG': ('.solver_ag', 'SolverAG'),
    'SolverAGOptions': ('.solver_ag', 'SolverAGOptions'),
    'SolverFLD': ('.solver_fld', 'SolverFLD'),
    'SolverFluid': ('.solver_fld', 'SolverFLD'),
    'Fluid': ('.solver_fld', 'SolverFLD'),
    'FLD': ('.solver_fld', 'SolverFLD'),
    'SolverFLDOptions': ('.solver_fld.options', 'SolverFLDOptions'),
    'FLDResult': ('.solver_fld.options', 'FLDResult'),
    'SolverCTMC': ('.solver_ctmc', 'SolverCTMC'),
    'CTMC': ('.solver_ctmc', 'SolverCTMC'),
    'SolverCTMCOptions': ('.solver_ctmc', 'SolverCTMCOptions'),
    'SolverSSA': ('.solver_ssa', 'SolverSSA'),
    'SSA': ('.solver_ssa', 'SolverSSA'),
    'SolverSSAOptions': ('.solver_ssa', 'SolverSSAOptions'),
    'SamplePath': ('.solver_ssa', 'SamplePath'),
    'SampleEvent': ('.solver_ssa', 'SampleEvent'),
    'SolverNC': ('.solver_nc', 'SolverNC'),
    'NC': ('.solver_nc', 'SolverNC'),
    'SolverNCOptions': ('.solver_nc', 'SolverNCOptions'),
    'SolverJMT': ('.wrappers.solver_jmt', 'SolverJMT'),
    'JMT': ('.wrappers.solver_jmt', 'SolverJMT'),
    'SolverJMTOptions': ('.wrappers.solver_jmt', 'SolverJMTOptions'),
    'SolverUQ': ('.solver_uq', 'SolverUQ'),
    'UQ': ('.solver_uq', 'SolverUQ'),
    'UQOptions': ('.solver_uq', 'UQOptions'),
    'UQResult': ('.solver_uq', 'UQResult'),
    'EmpiricalCDF': ('.solver_uq', 'EmpiricalCDF'),
}


def __getattr__(name):
    target = _LAZY_SOLVER_EXPORTS.get(name)
    if target is not None:
        submod_name, attr_name = target
        try:
            mod = _importlib.import_module(submod_name, __name__)
            val = getattr(mod, attr_name)
        except ImportError:
            if name in ('SolverLDES', 'LDES'):
                val = None
            else:
                raise
        globals()[name] = val
        return val
    raise AttributeError(f"module '{__name__}' has no attribute '{name}'")

__all__ = [
    'Solver',
    'SolverOptions',
    'SolverMVA',
    'SolverBA',
    'BA',
    'SolverLN',
    'SolverLNOptions',
    'SolverAUTO',
    'SolverAuto',
    'SolverAUTOOptions',
    'SolverAutoOptions',
    'ModelAnalyzer',
    'SolverLQNS',
    'LQNSOptions',
    'LQNSResult',
    'SolverLDES',
    'LDESOptions',
    'LDESResult',
    'SolverMAM',
    'SolverMAMOptions',
    'SolverAG',
    'SolverAGOptions',
    'AG',
    'SolverFLD',
    'SolverFluid',
    'Fluid',
    'SolverFLDOptions',
    'FLDResult',
    'SolverCTMC',
    'SolverCTMCOptions',
    'SolverSSA',
    'SolverSSAOptions',
    'SolverNC',
    'SolverNCOptions',
    'SolverJMT',
    'SolverJMTOptions',
    'SolverUQ',
    'UQOptions',
    'UQResult',
    'EmpiricalCDF',
    # Short aliases
    'MVA',
    'NC',
    'CTMC',
    'SSA',
    'FLD',
    'MAM',
    'JMT',
    'LDES',
    'AUTO',
    'LINE',
    'LN',
    'LQNS',
    'UQ',
]
