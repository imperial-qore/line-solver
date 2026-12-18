"""
Native Python implementations for queueing system analysis.

This module provides pure Python/NumPy implementations for analyzing
single queueing systems, including basic queues (M/M/1, M/M/k, M/G/1),
G/G/1 approximations, MAP-based queues, and scheduling disciplines.

Key algorithms:
    Basic queues: qsys_mm1, qsys_mmk, qsys_mg1, qsys_gm1, qsys_mminf, qsys_mginf
    G/G/1 approximations: Allen-Cunneen, Kingman, Marchal, Whitt, Heyman, etc.
    G/G/k approximations: qsys_gigk_approx
    MAP/D queues: qsys_mapdc, qsys_mapd1
    MAP/PH queues: qsys_phph1, qsys_mapph1, qsys_mapm1, qsys_mapmc, qsys_mapmap1
    Scheduling: qsys_mg1_prio, qsys_mg1_srpt, qsys_mg1_fb, etc.
    Loss systems: qsys_mm1k_loss, qsys_mg1k_loss, qsys_mxm1, qsys_oi_loss
    FCFM stochastic matching (Comte 2022): qsys_match_fcfm
    Skill-based FCFS-ALIS pool: qsys_fcfs_alis
    Transient M/M/1 and M/M/1/K: qsys_mm1_transient, qsys_mm1k_transient
    M/G/1 variants: qsys_mxg1, qsys_mg1_vacation, qsys_mg1_breakdown
    Exact finite buffer: qsys_mapg1k, qsys_mmapg1k, qsys_mapg1k_perflow, qsys_svclaw_coeffs
    Synchronous M/G/c/K bounds: qsys_mgck_sync
    Exact classical queues: qsys_mmckk, qsys_mg1kk, qsys_ddckk, qsys_engset,
    qsys_mmcc, qsys_mgc_ps, qsys_gimc, qsys_md1, qsys_mer1, qsys_mh21,
    qsys_mg1_setup, qsys_mg1_exceptional, qsys_mg1_busy, qsys_mg1_conservation,
    qsys_mg1_prio_pr, qsys_mmc_prio, qsys_mg1_sjf
    Priority M/M/c tardiness: qsys_mmc_prio_tardiness, qsys_mmc_prio_eta
    Conditional Lindley: qsys_mm1_lindley, qsys_hh1_lindley, qsys_tandem_lindley
    Tandem tail bounds: qsys_tandem_ub_ciucu
    Abandonment: qsys_mgisrgi_whitt (M/GI/s/r+GI), qsys_erlanga (M/M/s/r+M),
    qsys_ggisgi_fluid (G/GI/s+GI fluid limit)
    QED regime: qsys_mmk_qed, qsys_mmk_qed_alpha, qsys_mmk_qed_staffing
    Time-varying: qsys_mtginf (Mt/G/inf, exact)
    Extremal bounds: qsys_gig1_bnds_extremal
    Time-varying fluid: qsys_gtmtst_fluid (Gt/Mt/st+GI)
    Time-varying staffing waiting-time law: qsys_mtmstm_dets (Mt/M/st+M, DETS)
    Diffusion: qsys_ggnm_diffusion (G/GI/n/m), qsys_ggingi_tga (G/GI/n+GI)
"""

import importlib as _importlib

_LAZY_SUBMODULES = {
    'qsys_mapdc': '.mapdc',
    'qsys_mapd1': '.mapdc',
    'qsys_mapphc': '.mapphc',
    'MapPhcResult': '.mapphc',
    'qsys_mapmapc': '.mapmapc',
    'MapMapcResult': '.mapmapc',
    'qsys_mmapmap1': '.mmapmap1',
    'MmapMap1Result': '.mmapmap1',
    'qsys_mmapgk1': '.mmapgk1',
    'MmapGk1Result': '.mmapgk1',
    'qsys_mmapgk1_lcfspr': '.mmapgk1_lcfspr',
    'MmapGk1LcfsprResult': '.mmapgk1_lcfspr',
    'qsys_mdc_crommelin': '.mdc_crommelin',
    'qsys_dmc': '.dmc',
    'qsys_phm1': '.phm1',
    'qsys_bmapm1': '.bmapm1',
    'qsys_phmc': '.phmc',
    'qsys_mm1_ps': '.ps',
    'qsys_mg1_ps': '.mg1ps',
    'qsys_lindley_moment': '.lindley',
    'qsys_mm1_lindley': '.lindley',
    'qsys_hh1_lindley': '.lindley',
    'qsys_mm1_tandem_lindley': '.lindley',
    'qsys_tandem_lindley': '.lindley',
    'qsys_tandem_ub_ciucu': '.tandem_bounds',
    'qsys_mgisrgi_whitt': '.abandonment',
    'qsys_erlanga': '.abandonment',
    'qsys_ggisgi_fluid': '.fluid_abandonment',
    'qsys_mtginf': '.mtginf',
    'qsys_gig1_bnds_extremal': '.extremal',
    'qsys_gtmtst_fluid': '.tvfluid',
    'qsys_mtmstm_dets': '.dets',
    'qsys_ggnm_diffusion': '.diffusion',
    'qsys_ggingi_tga': '.gaussian_ed',
    'qsys_mtgs0_mol': '.mol',
    'erlang_b': '.mol',
    'erlang_c': '.mol',
    'qsys_maxima_twomoment': '.maxima',
    'qsys_mmk_qed': '.qed',
    'qsys_mmk_qed_alpha': '.qed',
    'qsys_mmk_qed_staffing': '.qed',
    'qsys_gigk_rqt': '.rqt',
    'qsys_gig1_rqt': '.rqt',
    'qsys_gigk_rqt_gamma': '.rqt',
    'qsys_mm1': '.basic',
    'qsys_mmk': '.basic',
    'qsys_mmck': '.basic',
    'qsys_mg1': '.basic',
    'qsys_gm1': '.basic',
    'qsys_mminf': '.basic',
    'qsys_mginf': '.basic',
    'qsys_mmcc_retrial_fp': '.basic',
    'qsys_retrial_isstable': '.basic',
    'qsys_mg11_retrial': '.basic',
    'qsys_mm11_retrial': '.basic',
    'qsys_mg11_retrial_ht': '.basic',
    'qsys_gig1_rq': '.basic',
    'qsys_gig1_approx_allencunneen': '.approximations',
    'qsys_gig1_approx_kingman': '.approximations',
    'qsys_gig1_approx_marchal': '.approximations',
    'qsys_gig1_approx_whitt': '.approximations',
    'qsys_gig1_approx_heyman': '.approximations',
    'qsys_gig1_approx_kobayashi': '.approximations',
    'qsys_gig1_approx_klb': '.approximations',
    'qsys_gig1_approx_gelenbe': '.approximations',
    'qsys_gig1_approx_kimura': '.approximations',
    'qsys_gig1_approx_myskja': '.approximations',
    'qsys_gig1_approx_myskja2': '.approximations',
    'qsys_gigk_approx': '.approximations',
    'qsys_gig1_ubnd_kingman': '.approximations',
    'qsys_gigk_approx_kingman': '.approximations',
    'qsys_gg1': '.approximations',
    'qsys_gig1_lbnd': '.approximations',
    'qsys_gigk_approx_cosmetatos': '.approximations',
    'qsys_gigk_approx_whitt': '.approximations',
    'qsys_mg1_prio': '.scheduling',
    'qsys_mm1_dps': '.scheduling',
    'qsys_mg1_srpt': '.scheduling',
    'qsys_mg1_fb': '.scheduling',
    'qsys_mg1_lrpt': '.scheduling',
    'qsys_mg1_psjf': '.scheduling',
    'qsys_mg1_setf': '.scheduling',
    'qsys_mm1k_loss': '.loss',
    'qsys_oi_loss': '.loss',
    'qsys_match_fcfm': '.matching',
    'qsys_fcfs_alis': '.fcfs_alis',
    'qsys_mm1_transient': '.transient',
    'qsys_mm1k_transient': '.transient',
    'qsys_mg1k_loss': '.loss',
    'qsys_mg1k_loss_mgs': '.loss',
    'qsys_mxm1': '.loss',
    'qsys_mxg1': '.mg1_variants',
    'qsys_mg1_vacation': '.mg1_variants',
    'qsys_mg1_breakdown': '.mg1_variants',
    'qsys_ldps_workload': '.workload',
    'qsys_mapg1k': '.mapg1k',
    'qsys_mmapg1k': '.mapg1k',
    'qsys_mapg1k_perflow': '.mapg1k',
    'qsys_svclaw_coeffs': '.mapg1k',
    'qsys_mgck_sync': '.mgck_sync',
    'qsys_mmckk': '.exact_models',
    'qsys_engset': '.exact_models',
    'qsys_mg1kk': '.exact_models',
    'qsys_ddckk': '.exact_models',
    'qsys_mg1_setup': '.exact_models',
    'qsys_mg1_exceptional': '.exact_models',
    'qsys_mmcc': '.exact_models',
    'qsys_mgc_ps': '.exact_models',
    'qsys_mg1_prio_pr': '.exact_models',
    'qsys_mmc_prio': '.exact_models',
    'qsys_mmc_prio_tardiness': '.prio_tardiness',
    'qsys_mmc_prio_eta': '.prio_tardiness',
    'qsys_mg1_conservation': '.exact_models',
    'qsys_mg1_sjf': '.exact_models',
    'qsys_mg1_busy': '.exact_models',
    'qsys_gimc': '.exact_models',
    'qsys_md1': '.exact_models',
    'qsys_mer1': '.exact_models',
    'qsys_mh21': '.exact_models',
    'QueueResult': '.map_queues',
    'ph_to_map': '.map_queues',
    'qsys_phph1': '.map_queues',
    'qsys_mapph1': '.map_queues',
    'qsys_mapm1': '.map_queues',
    'qsys_mapmc': '.map_queues',
    'qsys_mapmap1': '.map_queues',
    'qsys_mapg1': '.map_queues',
    'QueueType': '.retrial',
    'BmapMatrix': '.retrial',
    'PhDistribution': '.retrial',
    'QbdStatespace': '.retrial',
    'RetrialQueueResult': '.retrial',
    'RetrialQueueAnalyzer': '.retrial',
    'qsys_bmapphnn_retrial': '.retrial',
    'qsys_is_retrial': '.retrial',
    'RetrialInfo': '.retrial',
    'RenegingInfo': '.retrial',
    'detect_reneging_topology': '.retrial',
    'has_reneging_patience': '.retrial',
    'declares_reneging': '.retrial',
    'extract_bmap_matrices': '.retrial',
    'extract_ph_params': '.retrial',
    'convert_patience_to_regimes': '.retrial',
    'solver_mam_retrial': '.retrial',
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
    # MAP/D queues
    'qsys_mapdc',
    'qsys_mapphc',
    'qsys_mapmapc',
    'qsys_mmapmap1',
    'qsys_mmapgk1',
    'MmapGk1Result',
    'qsys_mmapgk1_lcfspr',
    'MmapGk1LcfsprResult',
    'MapPhcResult',
    'qsys_mapd1',
    'qsys_mdc_crommelin',
    'qsys_dmc',
    'qsys_phm1',
    'qsys_phmc',
    'qsys_bmapm1',
    # Discrete-time (slotted) queues
    # Multiclass processor sharing
    'qsys_mm1_ps',
    'qsys_mg1_ps',
    # Basic queues
    'qsys_mm1',
    'qsys_mmk',
    'qsys_mmck',
    'qsys_mg1',
    'qsys_gm1',
    'qsys_mminf',
    'qsys_mginf',
    'qsys_mmcc_retrial_fp',
    'qsys_retrial_isstable',
    'qsys_mg11_retrial',
    'qsys_mm11_retrial',
    'qsys_mg11_retrial_ht',
    # G/G/1 approximations
    'qsys_gig1_rq',
    'qsys_gigk_rqt',
    'qsys_gig1_rqt',
    'qsys_gigk_rqt_gamma',
    'qsys_gig1_approx_allencunneen',
    'qsys_gig1_approx_kingman',
    'qsys_gig1_approx_marchal',
    'qsys_gig1_approx_whitt',
    'qsys_gig1_approx_heyman',
    'qsys_gig1_approx_kobayashi',
    'qsys_gig1_approx_klb',
    'qsys_gig1_approx_gelenbe',
    'qsys_gig1_approx_kimura',
    'qsys_gig1_approx_myskja',
    'qsys_gig1_approx_myskja2',
    # G/G/1 analysis
    'qsys_gg1',
    # G/G/1 lower bound
    'qsys_gig1_lbnd',
    # G/G/k approximations
    'qsys_gigk_approx',
    'qsys_gigk_approx_cosmetatos',
    'qsys_gigk_approx_whitt',
    # Upper bounds and Kingman multi-server
    'qsys_gig1_ubnd_kingman',
    'qsys_gigk_approx_kingman',
    # Scheduling disciplines
    'qsys_mg1_prio',
    'qsys_mm1_dps',
    'qsys_mg1_srpt',
    'qsys_mg1_fb',
    'qsys_mg1_lrpt',
    'qsys_mg1_psjf',
    'qsys_mg1_setf',
    # Loss systems
    'qsys_mm1k_loss',
    'qsys_oi_loss',
    'qsys_match_fcfm',
    'qsys_fcfs_alis',
    # Closed-form transient M/M/1 and M/M/1/K
    'qsys_mm1_transient',
    'qsys_mm1k_transient',
    'qsys_mg1k_loss',
    'qsys_mg1k_loss_mgs',
    'qsys_mxm1',
    # M/G/1 variants (batch arrivals, vacations, breakdowns)
    'qsys_mxg1',
    'qsys_mg1_vacation',
    'qsys_mg1_breakdown',
    # Exact MAP/G/1/K finite-buffer family
    'qsys_mapg1k',
    'qsys_mmapg1k',
    'qsys_mapg1k_perflow',
    'qsys_svclaw_coeffs',
    # Synchronous M/G/c/K approximation with dual bounds
    'qsys_mgck_sync',
    # Exact classical queues (finite source, loss, priorities, SJF, GI/M/c, M/D/1, M/E_r/1, M/H2/1)
    'qsys_mmckk',
    'qsys_engset',
    'qsys_mg1kk',
    'qsys_ddckk',
    'qsys_mg1_setup',
    'qsys_mg1_exceptional',
    'qsys_mmcc',
    'qsys_mgc_ps',
    'qsys_mg1_prio_pr',
    'qsys_mmc_prio',
    'qsys_mmc_prio_tardiness',
    'qsys_mmc_prio_eta',
    'qsys_mg1_conservation',
    'qsys_mg1_sjf',
    'qsys_mg1_busy',
    'qsys_gimc',
    'qsys_md1',
    'qsys_mer1',
    'qsys_mh21',
    # MAP/PH queues
    'QueueResult',
    'ph_to_map',
    'qsys_phph1',
    'qsys_mapph1',
    'qsys_mapm1',
    'qsys_mapmc',
    'qsys_mapmap1',
    'qsys_mapg1',
    # Retrial queueing framework
    'QueueType',
    'BmapMatrix',
    'PhDistribution',
    'QbdStatespace',
    'RetrialQueueResult',
    'RetrialQueueAnalyzer',
    'qsys_bmapphnn_retrial',
    'qsys_is_retrial',
    'RetrialInfo',
    'RenegingInfo',
    'detect_reneging_topology',
    'has_reneging_patience',
    'declares_reneging',
    'extract_bmap_matrices',
    'extract_ph_params',
    'convert_patience_to_regimes',
    'solver_mam_retrial',
    # Workload distribution
    'qsys_ldps_workload',
    # Conditional Lindley recursion
    'qsys_lindley_moment',
    'qsys_mm1_lindley',
    'qsys_hh1_lindley',
    'qsys_mm1_tandem_lindley',
    'qsys_tandem_lindley',
    'qsys_tandem_ub_ciucu',
    # Multiserver queues with customer abandonment
    'qsys_mgisrgi_whitt',
    'qsys_erlanga',
    'qsys_ggisgi_fluid',
    # Halfin-Whitt QED regime and square-root staffing
    'qsys_mmk_qed',
    'qsys_mmk_qed_alpha',
    'qsys_mmk_qed_staffing',
    # Time-varying infinite-server queue
    'qsys_mtginf',
    # Extremal two-moment bounds
    'qsys_gig1_bnds_extremal',
    # Time-varying many-server fluid queue
    'qsys_gtmtst_fluid',
    'qsys_mtmstm_dets',
    # G/GI/n/m diffusion approximation
    'qsys_ggnm_diffusion',
    # Heavily-loaded G/GI/n+GI Gaussian approximation
    'qsys_ggingi_tga',
    # Modified offered load for time-varying systems
    'qsys_mtgs0_mol',
    'erlang_b',
    'erlang_c',
    # Two-moment approximation for maxima
    'qsys_maxima_twomoment',
]
