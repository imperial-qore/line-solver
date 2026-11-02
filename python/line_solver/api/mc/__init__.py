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
    ctmc_saddlepoint: Pr{N(t)=k} of a MAP counting process by saddlepoint
    ctmc_stochcomp: Stochastic complementation
    dtmc_solve: DTMC steady-state distribution
    smp_stage_cif / smp_stage_quad: cumulative incidence, jump chain and mean holding time of a semi-Markov stage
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
    'ctmc_multi': '.aggregation',
    'ctmc_passage_ph': '.passage',
    'ctmc_passage_lst': '.passage',
    'ctmc_passage_moments': '.passage',
    'ctmc_passage_time': '.passage',
    'ctmc_passage_taboo': '.passage',
    'ctmc_passage_taboo_moments': '.passage',
    'ctmc_hitting_time': '.passage',
    'smp_passage_lst': '.passage',
    'smp_passage_moments': '.passage',
    'smp_passage_time': '.passage',
    'ctmc_saddlepoint': '.saddlepoint',
    'K2_MIN': '.saddlepoint',
    'smp_stage_cif': '.smp_stage',
    'smp_stage_quad': '.smp_stage',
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
    'ctmc_uniformization',
    'ctmc_foxglynn',
    'ctmc_foxglynn_weights',
    'ctmc_fau',
    'CtmcFauInfo',
    'ctmc_gmres',
    'ctmc_gmres_multi',
    'ctmc_bicgstab',
    'ctmc_bicgstab_multi',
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
    'ctmc_multi',
    # Saddlepoint approximation of the MAP counting process (Daniels 1954)
    'ctmc_saddlepoint',
    'K2_MIN',
    # Semi-Markov stage laws (Asanjarani, Liquet, Nazarathy 2020)
    'smp_stage_cif',
    'smp_stage_quad',
]
