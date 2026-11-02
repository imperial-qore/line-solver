"""
Throughput of the Immediate station-class pairs of an SSA run, from flow balance.

Port of matlab/src/solvers/SSA/ssa_imm_tput_balance.m.
"""

import numpy as np

from ....constants import GlobalConstants


def ssa_imm_tput_balance(sn, QN, RN, TN, CN, XN, AN=None):
    """Replace TN at Immediate (station, class) pairs by the arrival rate flow balance implies.

    Such a station holds a job for zero time, so its departure rate IS its arrival rate.
    Both SSA engines estimate TN as the time integral of the departure rate (NRM: the
    propensity; serial: the empirical state distribution times the departure rates),
    which at an Immediate station is pure noise: Immediate is simulated as an exponential
    of rate GlobalConstants.Immediate, so each visit contributes rate*dt ~ Exp(1) instead
    of one departure. TN is therefore replaced by the arrival rate given by the same flow
    balance that reports ArvR (sn_get_arvr_from_tput: the timed stations' integrals, the
    measured cache hit/miss split, routing through stateless nodes), sweeping until a
    chain of Immediate stations settles. XN, the RN of the replaced pairs and CN follow.
    Sources are excluded, and the step is skipped under JSQ/SQ routing, whose split is
    state dependent and is not in sn.rt.

    The arrays are updated in place (XN and CN may be 1-D of length R or 1 x R) and
    also returned as (TN, RN, CN, XN). When an engine's arrival rates AN are passed and
    the balance applies, AN is recomputed from the balanced TN by the same flow balance,
    which is how MATLAB derives ArvR from TN after the analyzer: the serial engine's own
    arrival integrals downstream of an Immediate station carry the same encoding noise.
    """
    from ...sn import NodeType
    from ...sn.getters import sn_get_arvr_from_tput
    from ....constants import ProcessType, RoutingStrategy

    if TN is None or np.size(TN) == 0:
        return TN, RN, CN, XN
    M = int(sn.nstations)
    R = int(sn.nclasses)
    pid = getattr(sn, 'procid', None)
    if pid is None or np.size(pid) == 0:
        return TN, RN, CN, XN
    pid = np.atleast_2d(np.asarray(pid, dtype=object))
    imm_id = int(ProcessType.IMMEDIATE.value)
    is_imm = np.zeros((M, R), dtype=bool)
    for ist in range(M):
        if sn.nodetype[int(sn.stationToNode[ist])] == NodeType.SOURCE:
            continue
        for r in range(R):
            v = pid[ist, r]
            if v is None or (isinstance(v, float) and np.isnan(v)):
                continue
            # by NAME for an enum member: line_solver.constants and line_solver.lang.base carry
            # separate enum classes, and their integers differ from MATLAB's
            is_imm[ist, r] = v.name == 'IMMEDIATE' if hasattr(v, 'name') else int(v) == imm_id
    if not is_imm.any():
        return TN, RN, CN, XN
    routing = getattr(sn, 'routing', None)
    if routing is not None:
        jsq_ids = (int(RoutingStrategy.JSQ.value), int(RoutingStrategy.SQ.value))
        for v in np.asarray(routing, dtype=object).ravel():
            if v is None:
                continue
            if hasattr(v, 'name'):
                if v.name in ('JSQ', 'SQ'):
                    return TN, RN, CN, XN
            elif int(v) in jsq_ids:
                return TN, RN, CN, XN

    for _sweep in range(M):
        AN_bal = sn_get_arvr_from_tput(sn, TN, TN)
        if AN_bal is None or np.size(AN_bal) == 0:
            break
        if np.max(np.abs(AN_bal[is_imm] - TN[is_imm])) <= GlobalConstants.FineTol:
            break
        TN[is_imm] = AN_bal[is_imm]

    Xv = np.array(XN, dtype=float).reshape(-1)
    Cv = np.array(CN, dtype=float).reshape(-1) if CN is not None and np.size(CN) > 0 else None
    njobs = np.asarray(sn.njobs, dtype=float).reshape(-1)
    for r in range(R):
        ref = int(sn.refstat[r]) if sn.refstat is not None else -1
        if ref >= 0:
            Xv[r] = TN[ref, r]
        for ist in range(M):
            if is_imm[ist, r]:
                RN[ist, r] = QN[ist, r] / TN[ist, r] if TN[ist, r] > 0 else 0.0
        # CN is reported for closed classes only, as everywhere else in the Python SSA
        if Cv is not None and Xv[r] > 0 and r < njobs.size and np.isfinite(njobs[r]):
            Cv[r] = njobs[r] / Xv[r]
    if AN is not None and np.size(AN) > 0:
        AN[...] = sn_get_arvr_from_tput(sn, TN, TN)
    XN[...] = Xv.reshape(np.shape(XN))
    if Cv is not None:
        CN[...] = Cv.reshape(np.shape(CN))
    return TN, RN, CN, XN


__all__ = ['ssa_imm_tput_balance']
