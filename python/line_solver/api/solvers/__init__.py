"""
Native Python solver implementations.

Provides solver handlers for various queueing network analysis methods.

Available solvers:
    nc: Normalizing Constant solver for product-form networks
    mva: Mean Value Analysis solver for product-form networks
    fld: Fluid/Mean-Field Approximation solver
    mam: Matrix-Analytic Methods solver
    env: Environment/Ensemble solver for CTMC-modulated systems
    ctmc: Continuous-Time Markov Chain solver for exact analysis
    ssa: Stochastic Simulation Algorithm solver
"""

import importlib as _importlib

_LAZY_SUBMODULES = {
    # nc
    'solver_nc': '.nc',
    'solver_ncld': '.nc',
    'SolverNCReturn': '.nc',
    'SolverNCLDReturn': '.nc',
    'SolverOptions': '.nc',
    'solver_nc_margaggr': '.nc',
    'solver_nc_jointaggr': '.nc',
    'solver_nc_jointmarg': '.nc',
    'to_marginal_aggr': '.nc',
    'StateMarginalStatistics': '.nc',
    'SolverNCMargReturn': '.nc',
    'SolverNCJointReturn': '.nc',
    'solver_nc_analyzer': '.nc',
    'solver_ncld_analyzer': '.nc',
    'NCResult': '.nc',
    'NCResultProb': '.nc',
    # mva
    'solver_mva': '.mva',
    'SolverMVAReturn': '.mva',
    'SolverMVAOptions': '.mva',
    'solver_mva_analyzer': '.mva',
    'solver_amva': '.mva',
    'solver_qna': '.mva',
    'MVAResult': '.mva',
    # fld
    'solver_fld': '.fld',
    'SolverFLDReturn': '.fld',
    'SolverFLDOptions': '.fld',
    'solver_fld_analyzer': '.fld',
    'FLDResult': '.fld',
    'matrix_method_analyzer': '.fld',
    # mam
    'solver_mam': '.mam',
    'solver_mam_basic': '.mam',
    'SolverMAMReturn': '.mam',
    'SolverMAMOptions': '.mam',
    'solver_mam_analyzer': '.mam',
    'MAMResult': '.mam',
    # env
    'solver_env': '.env',
    'solver_env_basic': '.env',
    'SolverENVReturn': '.env',
    'SolverENVOptions': '.env',
    'solver_env_analyzer': '.env',
    'ENVResult': '.env',
    # ctmc
    'solver_ctmc': '.ctmc',
    'solver_ctmc_basic': '.ctmc',
    'SolverCTMCReturn': '.ctmc',
    'SolverCTMCOptions': '.ctmc',
    'solver_ctmc_analyzer': '.ctmc',
    'CTMCResult': '.ctmc',
    # ssa
    'solver_ssa': '.ssa',
    'solver_ssa_basic': '.ssa',
    'SolverSSAReturn': '.ssa',
    'SolverSSAOptions': '.ssa',
    'solver_ssa_analyzer': '.ssa',
    'SSAResult': '.ssa',
    # jmt
    'solver_jmt': '.jmt',
    'SolverJMTOptions': '.jmt',
    'SolverJMTReturn': '.jmt',
    'is_jmt_available': '.jmt',
    # lqns
    'solver_lqns': '.lqns',
    'solver_lqns_from_model': '.lqns',
    'SolverLQNSOptions': '.lqns',
    'SolverLQNSReturn': '.lqns',
    'is_lqns_available': '.lqns',
}


def __getattr__(name):
    submod_name = _LAZY_SUBMODULES.get(name)
    if submod_name is not None:
        mod = _importlib.import_module(submod_name, __name__)
        val = getattr(mod, name)
        globals()[name] = val
        return val
    raise AttributeError(f"module '{__name__}' has no attribute '{name}'")


__all__ = [
    # NC solver
    'solver_nc',
    'solver_ncld',
    'SolverNCReturn',
    'SolverNCLDReturn',
    'SolverOptions',
    'solver_nc_margaggr',
    'solver_nc_jointaggr',
    'solver_nc_jointmarg',
    'to_marginal_aggr',
    'StateMarginalStatistics',
    'SolverNCMargReturn',
    'SolverNCJointReturn',
    'solver_nc_analyzer',
    'solver_ncld_analyzer',
    'NCResult',
    'NCResultProb',
    # MVA solver
    'solver_mva',
    'SolverMVAReturn',
    'SolverMVAOptions',
    'solver_mva_analyzer',
    'solver_amva',
    'solver_qna',
    'MVAResult',
    # FLD solver
    'solver_fld',
    'SolverFLDReturn',
    'SolverFLDOptions',
    'solver_fld_analyzer',
    'FLDResult',
    'matrix_method_analyzer',
    # MAM solver
    'solver_mam',
    'solver_mam_basic',
    'SolverMAMReturn',
    'SolverMAMOptions',
    'solver_mam_analyzer',
    'MAMResult',
    # ENV solver
    'solver_env',
    'solver_env_basic',
    'SolverENVReturn',
    'SolverENVOptions',
    'solver_env_analyzer',
    'ENVResult',
    # CTMC solver
    'solver_ctmc',
    'solver_ctmc_basic',
    'SolverCTMCReturn',
    'SolverCTMCOptions',
    'solver_ctmc_analyzer',
    'CTMCResult',
    # SSA solver
    'solver_ssa',
    'solver_ssa_basic',
    'SolverSSAReturn',
    'SolverSSAOptions',
    'solver_ssa_analyzer',
    'SSAResult',
    # JMT solver (external tool)
    'solver_jmt',
    'SolverJMTOptions',
    'SolverJMTReturn',
    'is_jmt_available',
    # LQNS solver (external tool)
    'solver_lqns',
    'solver_lqns_from_model',
    'SolverLQNSOptions',
    'SolverLQNSReturn',
    'is_lqns_available',
]
