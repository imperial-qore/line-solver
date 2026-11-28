"""
Per-visit response-time distributions of an OPEN network of order-independent
(OI) and BCMP stations, the getCdfRespT route of SolverNC for the models
solver_oi_open_analyzer solves (native Python port of
matlab/src/solvers/NC/solver_oi_open_cdfrespt.m).

Every station is quasi-reversible, so in an open network it sees Poisson
traffic of rate lambda_ir and its sojourn-time law is that of the isolated
station:
  - OI station whose rate is a NESTED collaborative pool: the phase-type law
    of pfqn_oi_respt (Gardner, Righter 2020, Thm 4.5);
  - INF: the service law;
  - c-server FCFS with a class-independent exponential rate mu: the M/M/c
    sojourn, Exp(mu) plus an Erlang-C-weighted Exp(c*mu - lambda).
Anything else is refused by name: no response-time theorem is known for a
general OI rate, PS, LCFS-PR or SIRO companions have no phase-type sojourn law
of this form, and the OI loss queue and unstable stations have no stationary
Poisson-fed sojourn.

RD[ist][r] is an (100, 2) array [F(t), t] on a common logarithmic grid
spanning two decades below to one above the largest mean sojourn, the layout of
SolverNC.getCdfRespT on closed FCFS networks; Source rows and classes with no
traffic at a station are None.
"""

from math import lgamma, log, exp

import numpy as np

from line_solver.api.io.errors import LineUnsupportedError

_TAIL = ' Use SolverCTMC, SolverSSA or SolverLDES for this model.'


def solver_oi_open_cdfrespt(sn, options=None):
    """Return RD, an M x K list of lists of (n, 2) [F, t] arrays or None."""
    from ...api.pfqn import pfqn_oi_respt
    from ...api.mam import map_cdf, map_mean
    from ...api.sn.network_struct import NodeType
    from ...api.sn.predicates import sn_is_oi_loss
    from .solver_nc_oi_analyzer import nc_oi_refusal
    from .solver_oi_open_analyzer import _oi_microstate_rate, _sched_name
    from .oi_open_traffic import oi_open_traffic
    from .solver_nc import SolverNC

    M = sn.nstations
    K = sn.nclasses
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    if not np.all(np.isinf(njobs)):
        raise LineUnsupportedError('solver_oi_open_cdfrespt serves open networks only.',
                                   error_id='LINE:unsupported:Analysis')
    oi_reason = nc_oi_refusal(sn, 'oi')
    if oi_reason:
        raise LineUnsupportedError(oi_reason, error_id='LINE:unsupported:Structure')
    if sn_is_oi_loss(sn):
        raise LineUnsupportedError(
            'getCdfRespT has no exact law for the order-independent LOSS queue; use SolverCTMC or SolverLDES.',
            error_id='LINE:unsupported:Analysis')
    L, _ = oi_open_traffic(sn)
    rates = np.asarray(sn.rates, dtype=float)
    nservers = np.asarray(sn.nservers, dtype=float).ravel()
    laws = [[None] * K for _ in range(M)]
    for ist in range(M):
        ind = int(sn.stationToNode[ist])
        if int(sn.nodetype[ind]) == int(NodeType.SOURCE):
            continue
        name = sn.nodenames[ind]
        sched = _sched_name(sn, ist)
        if sched in ('OI', 'PAS'):
            fun = sn.nodeparam[ind]['svcRateFun']
            PH, ok, why = pfqn_oi_respt(L[ist, :], _oi_microstate_rate(fun), options)
            if not ok:
                if why == 'unstable':
                    msg = "station '%s' is unstable, so it has no stationary response time." % name
                elif why == 'not support-only':
                    msg = ("the rate of OI station '%s' depends on how many jobs of a class are present; "
                           "the exact response-time law (Gardner, Righter 2020) needs a collaborative server pool, "
                           "whose rate depends only on which classes are present." % name)
                elif why == 'not nested':
                    msg = ("two classes at OI station '%s' share some but not all servers; the exact "
                           "response-time law (Gardner, Righter 2020) needs a NESTED compatibility structure." % name)
                elif why == 'not a pool':
                    msg = ("the rate of OI station '%s' is not the rate of a nested collaborative server "
                           "pool, which the exact response-time law (Gardner, Righter 2020) requires." % name)
                else:
                    msg = "OI station '%s' has more than 16 classes with traffic." % name
                raise LineUnsupportedError('getCdfRespT: ' + msg + _TAIL,
                                           error_id='LINE:unsupported:Analysis')
            for r in range(K):
                if L[ist, r] > 0:
                    laws[ist][r] = PH[r]
        elif sched == 'INF':
            for r in range(K):
                if L[ist, r] > 0:
                    D0, D1 = SolverNC._decode_proc(sn, ist, r)
                    if D0 is not None:
                        laws[ist][r] = [D0, D1]
        elif sched == 'FCFS':
            with np.errstate(divide='ignore', invalid='ignore'):
                rho = L[ist, :] / rates[ist, :]
            rho[~np.isfinite(rho) | (L[ist, :] <= 0)] = 0.0
            a = float(np.sum(rho))
            c = nservers[ist]
            if not np.isfinite(c) or c <= 0:
                c = 1
            c = int(round(c))
            if a >= c:
                raise LineUnsupportedError(
                    "getCdfRespT: station '%s' is unstable, so it has no stationary response time." % name,
                    error_id='LINE:unsupported:Analysis')
            rpos = np.flatnonzero(L[ist, :] > 0)
            if rpos.size == 0:
                continue
            mu = float(rates[ist, rpos[0]])     # class-independent, gated by nc_oi_refusal
            PC = _erlang_c(a, c)
            D0 = np.array([[-(c * mu - a * mu), c * mu - a * mu], [0.0, -mu]])
            alpha = np.array([PC, 1.0 - PC])
            law = [D0, np.outer(-np.sum(D0, axis=1), alpha)]
            for r in rpos:
                laws[ist][int(r)] = law
        else:
            raise LineUnsupportedError(
                "getCdfRespT on an open order-independent network supports OI, INF and FCFS stations; "
                "station '%s' is %s.%s" % (name, sched, _TAIL),
                error_id='LINE:unsupported:Analysis')
    # common grid around the largest mean sojourn
    Tm = 0.0
    for ist in range(M):
        for r in range(K):
            if laws[ist][r] is not None:
                Tm = max(Tm, float(map_mean(laws[ist][r][0], laws[ist][r][1])))
    RD = [[None] * K for _ in range(M)]
    if Tm <= 0:
        return RD
    tset = np.logspace(np.log10(Tm) - 2.0, np.log10(Tm) + 1.0, 100)
    for ist in range(M):
        for r in range(K):
            if laws[ist][r] is not None:
                F = np.ravel(map_cdf(laws[ist][r][0], laws[ist][r][1], tset))
                RD[ist][r] = np.column_stack([F, tset])
    return RD


def _erlang_c(a, c):
    """Erlang-C probability of waiting in an M/M/c queue with offered load a < c."""
    if a <= 0:
        return 0.0
    la = log(a)
    logterms = [k * la - lgamma(k + 1) for k in range(c)]
    lastlog = c * la - lgamma(c + 1) - log(1 - a / c)
    mx = max(logterms + [lastlog])
    return exp(lastlog - mx) / (sum(exp(t - mx) for t in logterms) + exp(lastlog - mx))
