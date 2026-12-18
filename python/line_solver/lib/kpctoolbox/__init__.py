"""
KPC-Toolbox: Markov Chain and Phase-Type Distribution Analysis.

Native Python implementations of the KPC-Toolbox functions for analyzing
Markov chains, phase-type distributions, and Markovian arrival processes.

Key modules:
    basic: Basic utility functions (minpos, maxpos, logspacei, spectd)
    mc: CTMC and DTMC analysis (ctmc_solve, dtmc_solve, etc.)
    aph: Acyclic Phase-Type distributions
    mmpp: Markov Modulated Poisson Processes
"""

import importlib as _importlib

_LAZY_SUBMODULES = {
    # basic
    'minpos': '.basic',
    'maxpos': '.basic',
    'logspacei': '.basic',
    'spectd': '.basic',
    'ones': '.basic',
    'e': '.basic',
    'eye': '.basic',
    'zeros': '.basic',
    # mc
    'ctmc_makeinfgen': '.mc',
    'ctmc_solve': '.mc',
    'ctmc_solve_full': '.mc',
    'ctmc_rand': '.mc',
    'ctmc_timereverse': '.mc',
    'ctmc_randomization': '.mc',
    'ctmc_uniformization': '.mc',
    'ctmc_transient': '.mc',
    'ctmc_relsolve': '.mc',
    'ctmc_simulate': '.mc',
    'ctmc_stochcomp': '.mc',
    'ctmc_courtois': '.mc',
    'ctmc_kms': '.mc',
    'ctmc_takahashi': '.mc',
    'ctmc_multigrid': '.mc',
    'ctmc_solve_reducible': '.mc',
    'ctmc_solve_reducible_blkdecomp': '.mc',
    'weaklyconncomp': '.mc',
    'stronglyconncomp': '.mc',
    'dtmc_makestochastic': '.mc',
    'dtmc_isfeasible': '.mc',
    'dtmc_solve': '.mc',
    'dtmc_rand': '.mc',
    'dtmc_simulate': '.mc',
    'dtmc_stochcomp': '.mc',
    'dtmc_timereverse': '.mc',
    'dtmc_uniformization': '.mc',
    'dtmc_solve_reducible': '.mc',
    # aph
    'aph_simplify': '.aph',
    'aph_convpara': '.aph',
    'aph_convseq': '.aph',
    'aph_rand': '.aph',
    'aph_fit': '.aph',
    'ph2hyper': '.aph',
    'hyper_rand': '.aph',
    'ConvolutionPattern': '.aph',
    # mmpp
    'mmpp2_fit': '.mmpp',
    'mmpp2_fit1': '.mmpp',
    'mmpp2_fit2': '.mmpp',
    'mmpp2_fit3': '.mmpp',
    'mmpp2_fit4': '.mmpp',
    'mmpp2_fitc': '.mmpp',
    'mmpp2_fitc_approx': '.mmpp',
    'mmpp2_fitc_theoretical': '.mmpp',
    'mmpp_rand': '.mmpp',
    # kpcfit
    'KPCFIT_TOL': '.kpcfit',
    'KpcfitTraceData': '.kpcfit',
    'KpcfitPhOptions': '.kpcfit',
    'KpcfitResult': '.kpcfit',
    'kpcfit_tol': '.kpcfit',
    'kpcfit_init': '.kpcfit',
    'kpcfit_sub_eval_acfit': '.kpcfit',
    'kpcfit_sub_bic': '.kpcfit',
    'kpcfit_sub_compose': '.kpcfit',
    'kpcfit_hyper_charpoly': '.kpcfit',
    'kpcfit_ph_prony': '.kpcfit',
    'kpcfit_ph_options': '.kpcfit',
    'kpcfit_ph_exact': '.kpcfit',
    'kpcfit_ph_auto': '.kpcfit',
    # mvph
    'mvph_joint': '.mvph',
    'mvph_mean_x': '.mvph',
    'mvph_mean_y': '.mvph',
    'mvph_cov': '.mvph',
    'mvph_corr': '.mvph',
    # erchmm
    'erchmm_emfit': '.erchmm',
    # trace
    'trace_mean': '.trace',
    'trace_var': '.trace',
    'trace_scv': '.trace',
    'trace_acf': '.trace',
    'trace_skew': '.trace',
    'trace_joint': '.trace',
    'trace_bicov': '.trace',
    'trace_idi': '.trace',
    'trace_idc': '.trace',
    'trace_gamma': '.trace',
    'trace_shuffle': '.trace',
    'trace_iat2counts': '.trace',
    'trace_iat2bins': '.trace',
    'trace_pmf': '.trace',
    'trace_summary': '.trace',
    'mtrace_mean': '.trace',
    'autocov': '.trace',
    # det
    'det_embedded': '.det',
    'det_moment': '.det',
    'det_scv': '.det',
    'det_acf': '.det',
    'det_sample': '.det',
    'det_sum': '.det',
    # map
    'map2ph': '.map',
    'map_mmpp2': '.map',
    'map_bernstein': '.map',
    'me_sample': '.map',
    'rap_sample': '.map',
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
    # Basic utilities
    'minpos',
    'maxpos',
    'logspacei',
    'spectd',
    'ones',
    'e',
    'eye',
    'zeros',
    # CTMC functions
    'ctmc_makeinfgen',
    'ctmc_solve',
    'ctmc_solve_full',
    'ctmc_rand',
    'ctmc_timereverse',
    'ctmc_randomization',
    'ctmc_uniformization',
    'ctmc_transient',
    'ctmc_relsolve',
    'ctmc_simulate',
    'ctmc_stochcomp',
    'ctmc_courtois',
    'ctmc_kms',
    'ctmc_takahashi',
    'ctmc_multigrid',
    'ctmc_solve_reducible',
    'ctmc_solve_reducible_blkdecomp',
    'weaklyconncomp',
    'stronglyconncomp',
    # DTMC functions
    'dtmc_makestochastic',
    'dtmc_isfeasible',
    'dtmc_solve',
    'dtmc_rand',
    'dtmc_simulate',
    'dtmc_stochcomp',
    'dtmc_timereverse',
    'dtmc_uniformization',
    'dtmc_solve_reducible',
    # APH functions
    'aph_simplify',
    'aph_convpara',
    'aph_convseq',
    'aph_rand',
    'aph_fit',
    'ph2hyper',
    'hyper_rand',
    'ConvolutionPattern',
    # MMPP functions
    'mmpp2_fit',
    'mmpp2_fit1',
    'mmpp2_fit2',
    'mmpp2_fit3',
    'mmpp2_fit4',
    'mmpp2_fitc',
    'mmpp2_fitc_approx',
    'mmpp2_fitc_theoretical',
    'mmpp_rand',
    # KPC fitting functions
    'KPCFIT_TOL',
    'KpcfitTraceData',
    'KpcfitPhOptions',
    'KpcfitResult',
    'kpcfit_tol',
    'kpcfit_init',
    'kpcfit_sub_eval_acfit',
    'kpcfit_sub_bic',
    'kpcfit_sub_compose',
    'kpcfit_hyper_charpoly',
    'kpcfit_ph_prony',
    'kpcfit_ph_options',
    'kpcfit_ph_exact',
    'kpcfit_ph_auto',
    # Trace analysis functions
    'trace_mean',
    'trace_var',
    'trace_scv',
    'trace_acf',
    'trace_skew',
    'trace_joint',
    'trace_bicov',
    'trace_idi',
    'trace_idc',
    'trace_gamma',
    'trace_shuffle',
    'trace_iat2counts',
    'trace_iat2bins',
    'trace_pmf',
    'trace_summary',
    'mtrace_mean',
    'autocov',
    # MVPH (Multivariate Phase-Type) functions
    'mvph_joint',
    'mvph_mean_x',
    'mvph_mean_y',
    'mvph_cov',
    'mvph_corr',
    # ER-CHMM functions
    'erchmm_emfit',
    # DET (deterministic process) functions
    'det_embedded',
    'det_moment',
    'det_scv',
    'det_acf',
    'det_sample',
    'det_sum',
    # MAP functions
    'map2ph',
    'map_mmpp2',
    'map_bernstein',
    'me_sample',
    'rap_sample',
]
