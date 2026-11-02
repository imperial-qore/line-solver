"""
Fork-join section metrics (FJQLen, FJRespT, FJTput) of every Fork/Join pair.

Port of the local function fjSectionMetrics of
matlab/src/solvers/@NetworkSolver/fjFixedPoint.m, plus the pair ordering and
the empty result shared by every solver that publishes these metrics
(the fork-join fixed point driver, SolverJMT and SolverLDES).

A pair p is a nonzero (f, j) of sn.fj, ordered by fork node and then join node.
The result is a dict with keys 'forks', 'joins' (0-based node indices, one per
pair) and 'QLen', 'RespT', 'Tput' (P x R arrays). It is not exported from the
package: it is an internal helper, as in MATLAB.
"""

import numpy as np


def fj_pairs(sn):
    """(forks, joins) node indices of every Fork/Join pair, fork-major order."""
    fj = getattr(sn, 'fj', None)
    if fj is None:
        return np.zeros(0, dtype=int), np.zeros(0, dtype=int)
    fj = np.asarray(fj)
    if fj.size == 0 or fj.ndim != 2:
        return np.zeros(0, dtype=int), np.zeros(0, dtype=int)
    idx = np.argwhere(fj != 0)  # row-major, i.e. sorted by fork then join
    return idx[:, 0].astype(int), idx[:, 1].astype(int)


def fj_zero_result(sn, nclasses=None):
    """A result over every pair of sn.fj with all three metrics zero."""
    forks, joins = fj_pairs(sn)
    R = int(sn.nclasses if nclasses is None else nclasses)
    P = len(forks)
    return {'forks': forks, 'joins': joins,
            'QLen': np.zeros((P, R)), 'RespT': np.zeros((P, R)), 'Tput': np.zeros((P, R))}


def fj_section_metrics(sn, TN, fjR):
    """Section metrics of the fork-join fixed point.

    FJRespT is the order-statistic sojourn d0 the fixed point charges the
    section (fjR, nnodes x nclasses, NaN where never set), FJTput the class
    throughput the solver reports at the Join station (TN, the final merged
    station x class table of the ORIGINAL model), and FJQLen = FJTput * FJRespT.
    A class that does not cross the pair reports zero in all three.
    """
    out = fj_zero_result(sn)
    TN = np.atleast_2d(np.asarray(TN, dtype=float))
    fjR = np.asarray(fjR, dtype=float)
    n2s = np.asarray(sn.nodeToStation).ravel()
    for p, (f, j) in enumerate(zip(out['forks'], out['joins'])):
        jst = n2s[j] if j < n2s.size else np.nan
        for r in range(out['Tput'].shape[1]):
            tput = 0.0
            if np.isfinite(jst) and 0 <= int(jst) < TN.shape[0] and r < TN.shape[1]:
                tput = float(TN[int(jst), r])
            d0 = fjR[f, r] if f < fjR.shape[0] and r < fjR.shape[1] else np.nan
            if tput > 0 and np.isfinite(d0):
                out['Tput'][p, r] = tput
                out['RespT'][p, r] = float(d0)
    out['QLen'] = out['Tput'] * out['RespT']
    return out
