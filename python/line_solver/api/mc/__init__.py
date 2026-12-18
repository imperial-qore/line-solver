"""
Markov Chain analysis algorithms.

Native Python implementations for continuous-time and discrete-time
Markov chain analysis.

Key algorithms:
    ctmc_solve: CTMC steady-state distribution
    ctmc_sens: Steady-state sensitivity to a scalar parameter
    ctmc_transient_sens: Transient sensitivity to a scalar parameter
    ctmc_transient: CTMC transient analysis
    ctmc_uniformization: Transient distribution by Jensen uniformization
    ctmc_randomization: Randomized (uniformized) DTMC P = I + Q/q
    ctmc_foxglynn: Fox-Glynn uniformization for transient analysis
    ctmc_fau: Fast adaptive uniformization for transient analysis
    ctmc_gmres: Restarted GMRES with ILUT preconditioning
    ctmc_bicgstab: BiCGSTAB with the same ILUT preconditioner
    ctmc_power / ctmc_jacobi / ctmc_gaussseidel / ctmc_sor: classical stationary iterations
    ctmc_gth / dtmc_gth: stationary vector by GTH elimination (high relative accuracy)
    ctmc_cesaro / dtmc_cesaro: limit matrix of any finite chain (reducible, periodic)
    ctmc_ssd / dtmc_ssd: stochastically stable distribution of a perturbed chain
    ctmc_accumulated: accumulated occupancy, the integral of pi(s) over [0,t], by uniformisation
    ctmc_saddlepoint: Pr{N(t)=k} of a MAP counting process by saddlepoint
    ctmc_stochcomp: Stochastic complementation
    dtmc_solve: DTMC steady-state distribution
    ctmc_hitting_dist: regenerative-simulation estimators of the hitting-time distribution to a rare set
    ctmc_cosimla / dtmc_cosimla: stationary expectations of large or infinite chains by COSIMLA (simulation + linear algebra)
    smp_stage_cif / smp_stage_quad: cumulative incidence, jump chain and mean holding time of a semi-Markov stage
    ctmc_stmonotone / dtmc_stmonotone: st-monotone upper bound of a chain (Abu-Amsha and Vincent 1998)
"""

import importlib as _importlib

_LAZY_SUBMODULES = {
    'ctmc_solve': '.ctmc',
    'ctmc_solve_reducible': '.ctmc',
    'ctmc_solve_reducible_blkdecomp': '.ctmc',
    'ctmc_sens': '.ctmc',
    'ctmc_transient_sens': '.ctmc',
    'ctmc_makeinfgen': '.ctmc',
    'ctmc_transient': '.ctmc',
    'ctmc_timeaverage': '.ctmc',
    'ctmc_accumulated': '.ctmc',
    'ctmc_uniformization': '.ctmc',
    'ctmc_randomization': '.ctmc',
    'ctmc_stochcomp': '.ctmc',
    'ctmc_timereverse': '.ctmc',
    'ctmc_rand': '.ctmc',
    'ctmc_simulate': '.ctmc',
    'ctmc_isfeasible': '.ctmc',
    'ctmc_ssg': '.ctmc',
    'ctmc_ssg_reachability': '.ctmc',
    'ctmc_memory_gate': '.ctmc',
    'CtmcSsgResult': '.ctmc',
    'ctmc_foxglynn': '.foxglynn',
    'ctmc_foxglynn_weights': '.foxglynn',
    'ctmc_fau': '.fau',
    'CtmcFauInfo': '.fau',
    'ctmc_gmres': '.gmres',
    'ctmc_gmres_multi': '.gmres',
    'ctmc_bicgstab': '.bicgstab',
    'ctmc_bicgstab_multi': '.bicgstab',
    'ctmc_power': '.classical',
    'ctmc_jacobi': '.classical',
    'ctmc_gaussseidel': '.classical',
    'ctmc_sor': '.classical',
    'ctmc_gth': '.gth',
    'dtmc_gth': '.gth',
    'ctmc_cesaro': '.gth',
    'dtmc_cesaro': '.gth',
    'ctmc_ssd': '.gth',
    'dtmc_ssd': '.gth',
    'dtmc_solve': '.dtmc',
    'dtmc_solve_reducible': '.dtmc',
    'dtmc_makestochastic': '.dtmc',
    'dtmc_isfeasible': '.dtmc',
    'dtmc_simulate': '.dtmc',
    'dtmc_rand': '.dtmc',
    'dtmc_timereverse': '.dtmc',
    'dtmc_stochcomp': '.dtmc',
    'dtmc_stochcomp_full': '.dtmc',
    'dtmc_transient': '.dtmc',
    'dtmc_hitting_time': '.dtmc',
    'CourtoisResult': '.aggregation',
    'KMSResult': '.aggregation',
    'TakahashiResult': '.aggregation',
    'ctmc_courtois': '.aggregation',
    'ctmc_kms': '.aggregation',
    'ctmc_takahashi': '.aggregation',
    'ctmc_multigrid': '.aggregation',
    'ctmc_passage_ph': '.passage',
    'ctmc_passage_lst': '.passage',
    'ctmc_passage_moments': '.passage',
    'ctmc_passage_time': '.passage',
    'ctmc_passage_taboo': '.passage',
    'ctmc_passage_taboo_moments': '.passage',
    'ctmc_hitting_time': '.passage',
    'ctmc_hitting_dist': '.hitting_dist',
    'smp_passage_lst': '.passage',
    'smp_passage_moments': '.passage',
    'smp_passage_time': '.passage',
    'ctmc_saddlepoint': '.saddlepoint',
    'K2_MIN': '.saddlepoint',
    'smp_stage_cif': '.smp_stage',
    'smp_stage_quad': '.smp_stage',
    'ctmc_cosimla': '.cosimla',
    'dtmc_cosimla': '.cosimla',
    'ctmc_stmonotone': '.stmonotone',
    'dtmc_stmonotone': '.stmonotone',
    'ctmc_pseudostochcomp': '.pseudostochcomp',
    'ctmc_testpf_kolmogorov': '.pseudostochcomp',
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
    # CTMC functions
    'ctmc_solve',
    'ctmc_solve_reducible',
    'ctmc_solve_reducible_blkdecomp',
    'ctmc_sens',
    'ctmc_transient_sens',
    'ctmc_makeinfgen',
    'ctmc_transient',
    'ctmc_timeaverage',
    'ctmc_accumulated',
    'ctmc_uniformization',
    'ctmc_foxglynn',
    'ctmc_foxglynn_weights',
    'ctmc_fau',
    'CtmcFauInfo',
    'ctmc_gmres',
    'ctmc_gmres_multi',
    'ctmc_bicgstab',
    'ctmc_bicgstab_multi',
    'ctmc_power',
    'ctmc_jacobi',
    'ctmc_gaussseidel',
    'ctmc_sor',
    'ctmc_gth',
    'dtmc_gth',
    'ctmc_cesaro',
    'dtmc_cesaro',
    'ctmc_ssd',
    'dtmc_ssd',
    'ctmc_randomization',
    'ctmc_stochcomp',
    'ctmc_timereverse',
    'ctmc_rand',
    'ctmc_simulate',
    'ctmc_isfeasible',
    'ctmc_ssg',
    'ctmc_ssg_reachability',
    'ctmc_memory_gate',
    'CtmcSsgResult',
    # DTMC functions
    'dtmc_solve',
    'dtmc_solve_reducible',
    'dtmc_makestochastic',
    'dtmc_isfeasible',
    'dtmc_simulate',
    'dtmc_rand',
    'dtmc_timereverse',
    'dtmc_stochcomp',
    'dtmc_stochcomp_full',
    'dtmc_transient',
    'dtmc_hitting_time',
    # First passage times (Harrison and Knottenbelt 2002)
    'ctmc_passage_ph',
    'ctmc_passage_lst',
    'ctmc_passage_moments',
    'ctmc_passage_time',
    'ctmc_passage_taboo',
    'ctmc_passage_taboo_moments',
    'ctmc_hitting_time',
    'ctmc_hitting_dist',
    'smp_passage_lst',
    'smp_passage_moments',
    'smp_passage_time',
    # Aggregation methods
    'CourtoisResult',
    'KMSResult',
    'TakahashiResult',
    'ctmc_courtois',
    'ctmc_kms',
    'ctmc_takahashi',
    'ctmc_multigrid',
    # Saddlepoint approximation of the MAP counting process (Daniels 1954)
    'ctmc_saddlepoint',
    'K2_MIN',
    # Semi-Markov stage laws (Asanjarani, Liquet, Nazarathy 2020)
    'smp_stage_cif',
    'smp_stage_quad',
    # COSIMLA with a general regeneration set (Glynn and Zheng 2023)
    'ctmc_cosimla',
    'dtmc_cosimla',
    # St-monotone upper bounds (Abu-Amsha and Vincent 1998)
    'ctmc_stmonotone',
    'dtmc_stmonotone',
    # Pseudo stochastic complement and Kolmogorov product-form test
    'ctmc_pseudostochcomp',
    'ctmc_testpf_kolmogorov',
]
