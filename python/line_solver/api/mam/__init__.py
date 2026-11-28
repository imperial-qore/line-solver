"""
Matrix-Analytic Methods (MAM) for MAP/PH distributions.

Native Python implementations for analyzing Markovian Arrival Processes (MAPs),
Phase-Type (PH) distributions, and related matrix-analytic methods.

Key algorithms:
    map_piq: CTMC steady-state of MAP
    map_pie: Embedded DTMC steady-state
    map_lambda: Arrival rate computation
    map_mean, map_var, map_scv: Moment computations
    solver_mam_map_bmap_1: MAP/BMAP/1 queue solver using GI/M/1-type ETAQA
    solver_mam_bmap_map_1: BMAP/MAP/1 queue solver using M/G/1-type ETAQA
"""

import importlib as _importlib

_LAZY_SUBMODULES = {
    # map_analysis
    'map_infgen': '.map_analysis',
    'map_piq': '.map_analysis',
    'map_prob': '.map_analysis',
    'map_pie': '.map_analysis',
    'map_lambda': '.map_analysis',
    'map_mean': '.map_analysis',
    'map_var': '.map_analysis',
    'map_scv': '.map_analysis',
    'map_moment': '.map_analysis',
    'map_scale': '.map_analysis',
    'map_normalize': '.map_analysis',
    'map_isfeasible': '.map_analysis',
    'exp_map': '.map_analysis',
    'erlang_map': '.map_analysis',
    'hyperexp_map': '.map_analysis',
    'map_exponential': '.map_analysis',
    'map_erlang': '.map_analysis',
    'map_hyperexp': '.map_analysis',
    'map_gamma': '.map_analysis',
    'map_sumind': '.map_analysis',
    'map_cdf': '.map_analysis',
    'map_pdf': '.map_analysis',
    'map_sample': '.map_analysis',
    'map_skew': '.map_analysis',
    'map_kurt': '.map_analysis',
    'map_acf': '.map_analysis',
    'map_acfc': '.map_analysis',
    'map_idc': '.map_analysis',
    'map_count_mean': '.map_analysis',
    'map_count_var': '.map_analysis',
    'map_count_idc': '.map_analysis',
    'map_varcount': '.map_analysis',
    'map_count_moment': '.map_analysis',
    'map_mmpp2': '.map_analysis',
    'map_gamma2': '.map_analysis',
    'map_rand': '.map_analysis',
    'map_randn': '.map_analysis',
    'map_renewal': '.map_analysis',
    'map_embedded': '.map_analysis',
    'map_sum': '.map_analysis',
    'map_super': '.map_analysis',
    'map_mixture': '.map_analysis',
    'map_max': '.map_analysis',
    'map_timereverse': '.map_analysis',
    'map_mark': '.map_analysis',
    'map_stochcomp': '.map_analysis',
    'map_kpc': '.map_analysis',
    'map_bernstein': '.map_analysis',
    'map_pntiter': '.map_analysis',
    'map_pntquad': '.map_analysis',
    'map2_fit': '.map_analysis',
    'map2_fit_idc': '.map_analysis',
    'map_joint': '.map_analysis',
    'map_issym': '.map_analysis',
    'map_feastol': '.map_analysis',
    'map_feasblock': '.map_analysis',
    'map_block': '.map_analysis',
    'map_largemap': '.map_analysis',
    # aph2_fitting
    'aph2_assemble': '.aph2_fitting',
    'aph2_fitall': '.aph2_fitting',
    'aph2_adjust': '.aph2_fitting',
    'aph2_fit': '.aph2_fitting',
    'aph2_fit_map': '.aph2_fitting',
    'aph2_fit_trace': '.aph2_fitting',
    # mmap_ops
    'mmap_infgen': '.mmap_ops',
    'mmap_normalize': '.mmap_ops',
    'mmap_super_safe': '.mmap_ops',
    'mmap_mark': '.mmap_ops',
    'mmap_scale': '.mmap_ops',
    'mmap_hide': '.mmap_ops',
    'mmap_compress': '.mmap_ops',
    'mmap_exponential': '.mmap_ops',
    'mmap_issym': '.mmap_ops',
    'mmap_isfeasible': '.mmap_ops',
    'mmap_lambda': '.mmap_ops',
    'mmap_count_lambda': '.mmap_ops',
    'mmap_pie': '.mmap_ops',
    'mmap_pc': '.mmap_ops',
    'mmap_embedded': '.mmap_ops',
    'mmap_sample': '.mmap_ops',
    'mmap_rand': '.mmap_ops',
    'mmap_timereverse': '.mmap_ops',
    'mmap_sum': '.mmap_ops',
    'mmap_super': '.mmap_ops',
    'mmap_mixture': '.mmap_ops',
    'mmap_max': '.mmap_ops',
    'mmap_maps': '.mmap_ops',
    'mmap_count_mean': '.mmap_ops',
    'mmap_count_var': '.mmap_ops',
    'mmap_count_moment': '.mmap_ops',
    'mmap_count_idc': '.mmap_ops',
    'mmap_count_mcov': '.mmap_ops',
    'mmap_idc': '.mmap_ops',
    'mmap_sigma': '.mmap_ops',
    'mmap_sigma2': '.mmap_ops',
    'mmap_forward_moment': '.mmap_ops',
    'mmap_backward_moment': '.mmap_ops',
    'mmap_cross_moment': '.mmap_ops',
    'mmap_modulate': '.mmap_ops',
    # ldqbd
    'ldqbd': '.ldqbd',
    'LdqbdResult': '.ldqbd',
    'LdqbdOptions': '.ldqbd',
    # ldqbd_censor (Baer et al. 2022 successive censoring)
    'ldqbd_censor': '.ldqbd_censor',
    'LdqbdCensorResult': '.ldqbd_censor',
    # ldqbd_mphc
    'ldqbd_mphc': '.ldqbd_mphc',
    'ph_multisets': '.ldqbd_mphc',
    # map_bmap_1
    'MAPBMAP1Result': '.map_bmap_1',
    'solver_mam_map_bmap_1': '.map_bmap_1',
    # bmap_map_1
    'BMAPMAP1Result': '.bmap_map_1',
    'solver_mam_bmap_map_1': '.bmap_map_1',
    # qbd
    'QBDResult': '.qbd',
    'QbdRapResult': '.qbd',
    'qbd_R': '.qbd',
    'qbd_R_logred': '.qbd',
    'qbd_rg': '.qbd',
    'qbd_blocks_mapmap1': '.qbd',
    'qbd_bmapbmap1': '.qbd',
    'qbd_mapmap1': '.qbd',
    'qbd_rap': '.qbd',
    'qbd_rap_g': '.qbd',
    'qbd_raprap1': '.qbd',
    'qbd_setupdelayoff': '.qbd',
    'qbd_setupdelayoff_mmk': '.qbd',
    # qbd_depproc
    'qbd_depproc_etaqa': '.qbd_depproc',
    'qbd_depproc_etaqa_ps': '.qbd_depproc',
    'qbd_depproc_jointmom': '.qbd_depproc',
    # map_derivatives
    'map_ccdf_derivative': '.map_derivatives',
    'map_jointpdf_derivative': '.map_derivatives',
    'map_factorial_moment': '.map_derivatives',
    'map_joint_moment': '.map_derivatives',
    # mapm1ps
    'map_m1ps_cdf_respt': '.mapm1ps',
    'map_compute_R': '.mapm1ps',
    'map_m1ps_h_recursive': '.mapm1ps',
    'map_m1ps_sojourn': '.mapm1ps',
    # mmdp
    'mmdp_isfeasible': '..mmdp',
    # mfq
    'mfq_prio_queue': '.mfq',
    'mfq_ld_solve': '.mfq',
    'mfq_ld_distr': '.mfq',
    'mfq_ld_mean': '.mfq',
    'mfq_multiregime': '.mfq',
    'mfq_sojourn': '.mfq',
    'mfq_fluflu_sojourn': '.mfq',
    # hyperexp_longtail
    'hyperexp_fit_longtail': '.hyperexp_longtail',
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
    # MAP analysis
    'map_infgen',
    'map_piq',
    'map_prob',
    'map_pie',
    'map_lambda',
    'map_mean',
    'map_var',
    'map_scv',
    'map_moment',
    'map_scale',
    'map_normalize',
    'map_isfeasible',
    # MAP constructors (rate-based)
    'exp_map',
    'erlang_map',
    'hyperexp_map',
    # MAP constructors (MATLAB-style mean-based)
    'map_exponential',
    'map_erlang',
    'map_hyperexp',
    'map_gamma',
    # MAP operations
    'map_sumind',
    'map_cdf',
    'map_pdf',
    'map_sample',
    # Statistics functions
    'map_skew',
    'map_kurt',
    'map_acf',
    'map_acfc',
    'map_idc',
    # Count process functions
    'map_count_mean',
    'map_count_var',
    'map_count_idc',
    'map_varcount',
    'map_count_moment',
    # Constructor functions
    'map_mmpp2',
    'map_gamma2',
    'map_rand',
    'map_randn',
    'map_renewal',
    # Operation functions
    'map_embedded',
    'map_sum',
    'map_super',
    'map_mixture',
    'map_max',
    'map_timereverse',
    'map_mark',
    'map_stochcomp',
    # Fitting functions
    'map_kpc',
    'map_bernstein',
    'map_pntiter',
    'map_pntquad',
    'map2_fit',
    'map2_fit_idc',
    # Utility functions
    'map_joint',
    'map_issym',
    'map_feastol',
    'map_feasblock',
    'map_block',
    'map_largemap',
    # MMAP operations (marked arrivals)
    'mmap_infgen',
    'mmap_normalize',
    'mmap_super_safe',
    'mmap_mark',
    'mmap_scale',
    'mmap_hide',
    'aph2_assemble',
    'aph2_fitall',
    'aph2_adjust',
    'aph2_fit',
    'aph2_fit_map',
    'aph2_fit_trace',
    'mmap_compress',
    'mmap_exponential',
    # New MMAP functions
    'mmap_issym',
    'mmap_isfeasible',
    'mmap_lambda',
    'mmap_count_lambda',
    'mmap_pie',
    'mmap_pc',
    'mmap_embedded',
    'mmap_sample',
    'mmap_rand',
    'mmap_timereverse',
    'mmap_sum',
    'mmap_super',
    'mmap_mixture',
    'mmap_max',
    'mmap_maps',
    'mmap_count_mean',
    'mmap_count_var',
    'mmap_count_moment',
    'mmap_count_idc',
    'mmap_count_mcov',
    'mmap_idc',
    'mmap_sigma',
    'mmap_sigma2',
    'mmap_forward_moment',
    'mmap_backward_moment',
    'mmap_cross_moment',
    'mmap_modulate',
    # LDQBD solver
    'ldqbd',
    'LdqbdResult',
    'LdqbdOptions',
    # Connected LDQBDs by successive censoring (Baer et al. 2022)
    'ldqbd_censor',
    'LdqbdCensorResult',
    # Exact M/PH/c LD-QBD blocks (multiset of the busy-server phases)
    'ldqbd_mphc',
    'ph_multisets',
    # MAP/BMAP/1 queue solver (GI/M/1-type)
    'MAPBMAP1Result',
    'solver_mam_map_bmap_1',
    # BMAP/MAP/1 queue solver (M/G/1-type)
    'BMAPMAP1Result',
    'solver_mam_bmap_map_1',
    # QBD utilities
    'QBDResult',
    'QbdRapResult',
    'qbd_R',
    'qbd_R_logred',
    'qbd_rg',
    'qbd_blocks_mapmap1',
    'qbd_bmapbmap1',
    'qbd_mapmap1',
    'qbd_rap',
    'qbd_rap_g',
    'qbd_raprap1',
    'qbd_setupdelayoff',
    'qbd_setupdelayoff_mmk',
    # QBD departure process
    'qbd_depproc_etaqa',
    'qbd_depproc_etaqa_ps',
    'qbd_depproc_jointmom',
    # MAP derivatives
    'map_ccdf_derivative',
    'map_jointpdf_derivative',
    'map_factorial_moment',
    'map_joint_moment',
    # MAP/M/1-PS sojourn time functions
    'map_m1ps_cdf_respt',
    'map_compute_R',
    'map_m1ps_h_recursive',
    'map_m1ps_sojourn',
    # MMDP
    'mmdp_isfeasible',
    'hyperexp_fit_longtail',
]
