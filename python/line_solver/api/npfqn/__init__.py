"""
Non-Product-Form Queueing Network (NPFQN) algorithms.

Native Python implementations for approximating performance
of non-product-form queueing networks.

Key algorithms:
    npfqn_nonexp_approx: Non-exponential distribution approximation
    npfqn_traffic_merge: Merge multiple MMAP traffic flows
    npfqn_traffic_merge_cs: Merge traffic flows with class switching
    npfqn_traffic_split_cs: Split traffic flows with class switching
"""

import importlib as _importlib

_LAZY_SUBMODULES = {
    'npfqn_nonexp_approx': '.nonexp',
    'NpfqnNonexpApproxResult': '.nonexp',
    'npfqn_traffic_merge': '.traffic',
    'npfqn_traffic_merge_cs': '.traffic',
    'npfqn_traffic_split_cs': '.traffic',
    'npfqn_sqd': '.sqd',
    'NpfqnSqdResult': '.sqd',
    'npfqn_traffic_rqt': '.rqt',
    'npfqn_bnd_bpt': '.bpt',
    'NpfqnBndBptResult': '.bpt',
    'npfqn_bnd_bgt': '.bgt',
    'NpfqnBndBgtResult': '.bgt',
    'npfqn_rqna_weight': '.rqna',
    'npfqn_traffic_idc': '.rqna',
    'npfqn_traffic_split_rr': '.split_rr',
    'npfqn_gtmtst_fluid': '..qsys.tvfluid',
    'npfqn_feedback_elim': '.feedback_elim',
    'npfqn_dps_morrison': '.dps_morrison',
    'NpfqnDpsMorrisonResult': '.dps_morrison',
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
    # Non-exponential approximation
    'npfqn_nonexp_approx',
    'NpfqnNonexpApproxResult',
    # Traffic operations
    'npfqn_traffic_merge',
    'npfqn_traffic_merge_cs',
    'npfqn_traffic_split_cs',
    # Blocking-after-service approximation
    'npfqn_sqd',
    'NpfqnSqdResult',
    # Robust queueing network analyzer (RQNA) traffic equations
    'npfqn_rqna_weight',
    'npfqn_traffic_rqt',
    # Achievable-region LP relaxation (Bertsimas-Paschalidis-Tsitsiklis 1994)
    'npfqn_bnd_bpt',
    'NpfqnBndBptResult',
    # Piecewise-linear Lyapunov bound (Bertsimas-Gamarnik-Tsitsiklis 2001)
    'npfqn_bnd_bgt',
    'NpfqnBndBgtResult',
    'npfqn_traffic_idc',
    # Deterministic (round-robin) traffic split degrees
    'npfqn_traffic_split_rr',
    # Time-varying network of many-server fluid queues
    'npfqn_gtmtst_fluid',
    # Near-immediate feedback elimination for RQNA
    'npfqn_feedback_elim',
    # Morrison's heavy-usage expansion for a closed think+DPS network
    'npfqn_dps_morrison',
    'NpfqnDpsMorrisonResult',
]
