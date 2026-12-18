"""
Batch-means confidence half-widths of the SSA steady-state metrics.

Port of matlab/src/solvers/SSA/ssa_batch_ci.m and ssa_batch_count.m (JAR:
Solver_ssa_analyzer.batchCI and SSABatchStats).

Each engine cuts its post-warmup path into :func:`ssa_batch_count` batches of equal
length and applies its OWN point estimator to each batch, so every metric gets the
interval of the estimator it is reported with. The half-width is
``t_{1-a/2,B-1} * s / sqrt(B)``, with ``s`` the sample standard deviation of the B
batch means (Schmeiser, Oper. Res. 30(3), 1982).
"""

import numpy as np


# Fewest events (firings or steps) a batch may hold before no interval is formed.
MIN_BATCH_EVENTS = 10


def ssa_batch_count() -> int:
    """Number of batches of the SSA batch-means confidence intervals (20, as in every codebase).

    Twenty non-overlapping batches of equal length, cut from the post-warmup path: few
    enough that each batch mean is close to independent of its neighbours on a run of the
    default length, many enough that the Student t quantile with B-1 degrees of freedom is
    not inflated by a tiny sample. Schmeiser recommends 10 to 30.
    """
    return 20


def ssa_batch_ci(batch_stats, confint_level, sn):
    """Half-widths ``(QNCI, UNCI, RNCI, TNCI, ANCI, WNCI)`` of the two-sided intervals.

    Args:
        batch_stats: dict with keys 'Q', 'U', 'T', 'R', each a (B, M, K) array: the metric as
            the engine estimates it, restricted to one batch of the path. None or fewer than
            two batches give no interval.
        confint_level: confidence level in (0, 1), e.g. 0.95.
        sn: network structure.

    Returns:
        Six (M, K) arrays, or six Nones when fewer than two batches were kept (which a
        caller reports as "no interval" rather than as a width of zero).

    RespT is the per-batch ratio QLen/Tput (a ratio estimator, consistent as the batch
    length grows). An Immediate station takes its per-batch Tput from flow balance, as the
    point value does (ssa_imm_tput_balance), and ArvR and ResidT are derived per batch by the
    same maps getAvg applies to the point values (sn_get_arvr_from_tput,
    sn_get_residt_from_respt).
    """
    none6 = (None, None, None, None, None, None)
    if not batch_stats or np.asarray(batch_stats['Q']).shape[0] < 2:
        return none6
    from ...sim.dist import tinv
    from ...sn import sn_get_arvr_from_tput
    from ...sn.transforms import sn_get_residt_from_respt
    from .imm_tput_balance import ssa_imm_tput_balance

    Q = np.array(batch_stats['Q'], dtype=float)
    U = np.array(batch_stats['U'], dtype=float)
    T = np.array(batch_stats['T'], dtype=float)
    R = np.array(batch_stats['R'], dtype=float)
    B = Q.shape[0]
    M = int(sn.nstations)
    K = int(sn.nclasses)
    Ab = np.zeros((B, M, K))
    Wb = np.zeros((B, M, K))
    for b in range(B):
        Tb = T[b].copy()
        Rb = R[b].copy()
        ssa_imm_tput_balance(sn, Q[b], Rb, Tb, np.zeros(K), np.zeros(K))
        T[b] = Tb
        R[b] = Rb
        An = sn_get_arvr_from_tput(sn, Tb, Tb)
        if An is not None and np.size(An) > 0:
            Ab[b] = np.asarray(An, dtype=float).reshape(M, K)
        Wn = np.asarray(sn_get_residt_from_respt(sn, Rb, None), dtype=float).reshape(M, K)
        Wn[np.isnan(Wn)] = 0.0
        Wb[b] = Wn
    tq = tinv(1.0 - (1.0 - confint_level) / 2.0, B - 1)

    def hw(X):
        return tq * np.std(X, axis=0, ddof=1) / np.sqrt(B)

    return hw(Q), hw(U), hw(R), hw(T), hw(Ab), hw(Wb)


__all__ = ['ssa_batch_count', 'ssa_batch_ci', 'MIN_BATCH_EVENTS']
