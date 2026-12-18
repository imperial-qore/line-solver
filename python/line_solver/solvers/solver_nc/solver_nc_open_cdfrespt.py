"""
Per-visit response-time distributions of an OPEN product-form (BCMP /
Jackson) network with no order-independent station, the getCdfRespT route of
SolverNC for all-open models that nc_is_oi_model does not claim (native Python
port of matlab/src/solvers/NC/solver_nc_open_cdfrespt.m).

TWO FACTS CARRY THE LAWS. In an open product-form network an arriving job sees
the time-average state (the open arrival theorem), WITH or without feedback;
and on a route that never returns to a station, the arrivals that follow a
tagged job are a Poisson stream independent of the state it found (Burke's
output theorem applied upstream of the station), so the station is the
isolated queue fed by Poisson traffic of rate lambda_ir.
  - FCFS, c servers, one exponential rate mu for every class: the M/M/c
    sojourn, at EVERY visit, feedback included;
  - INF: the class's own (phase-type) service law, at every visit;
  - PS, one server, NO FEEDBACK: the M/PH/1-PS law of qsys_mg1_ps (Ott 1984)
    with the class's own block as tag_alpha;
  - LCFS-PR, one server, NO FEEDBACK: the per-class sojourn of the
    MMAP[K]/G[K]/1 LCFS-PR queue fed by K independent Poisson streams,
    qsys_mmapgk1_lcfspr (Takine 2002).
A fed-back PS or LCFS-PR station is refused, and so is anything outside
product form: a non-Poisson source, a finite buffer, a class-dependent or
non-exponential FCFS station, a multiserver PS or LCFS-PR station, SIRO, a
fork, a state-dependent rate.

RD[ist][r] is a (100, 2) array [F(t), t] on a common logarithmic grid from two
decades below the largest mean sojourn Tm up to the first of 10*Tm, ..., 1e4*Tm
by which every law holds 1 - FineTol; Source rows and classes with no traffic
at a station are None.
"""

from math import lgamma, log, exp

import numpy as np

from line_solver.api.io.errors import LineUnsupportedError

_USE = ' Use SolverMAM (single queue), SolverFluid, SolverLDES or SolverJMT for this model.'
_PH_FAMILIES = ('EXP', 'ERLANG', 'HYPEREXP', 'PH', 'APH', 'COXIAN', 'COX2')


def solver_nc_open_cdfrespt(sn, options=None):
    """Return RD, an M x K list of lists of (n, 2) [F, t] arrays or None."""
    from ...api.mam import map_cdf, map_mean, map_pie
    from ...api.qsys.mg1ps import qsys_mg1_ps
    from ...api.qsys.mmapgk1_lcfspr import qsys_mmapgk1_lcfspr
    from ...api.sn.network_struct import NodeType
    from .solver_oi_open_analyzer import _sched_name
    from .solver_nc import SolverNC

    M = sn.nstations
    K = sn.nclasses
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    if not np.all(np.isinf(njobs)):
        raise LineUnsupportedError('solver_nc_open_cdfrespt serves open networks only.',
                                   error_id='LINE:unsupported:Analysis')
    if any(int(t) == int(NodeType.FORK) for t in sn.nodetype):
        raise LineUnsupportedError('getCdfRespT has no exact per-visit law for an open fork-join network.' + _USE,
                                   error_id='LINE:unsupported:Structure')
    lld = getattr(sn, 'lldscaling', None)
    if (lld is not None and np.size(lld) > 0) or getattr(sn, 'cdscaling', None) \
            or getattr(sn, 'jdscaling', None):
        raise LineUnsupportedError('getCdfRespT on an open network reads no load-, class- or joint-dependent '
                                   'rate.' + _USE, error_id='LINE:unsupported:Structure')

    rates = np.asarray(sn.rates, dtype=float)
    nservers = np.asarray(sn.nservers, dtype=float).ravel()
    refstat = np.asarray(sn.refstat, dtype=int).ravel()

    def proc(ist, r):
        return SolverNC._decode_proc(sn, ist, r)

    # the exogenous streams must be Poisson for the network to be product form
    for r in range(K):
        ref = int(refstat[r])
        if int(sn.nodetype[int(sn.stationToNode[ref])]) != int(NodeType.SOURCE) or not rates[ref, r] > 0:
            continue
        D0, _ = proc(ref, r)
        if D0 is None or D0.shape[0] != 1:
            raise LineUnsupportedError(
                "getCdfRespT on an open network needs Poisson arrivals; class '%s' arrives as a "
                "non-exponential process, which breaks the product form.%s" % (sn.classnames[r], _USE),
                error_id='LINE:unsupported:Distribution')

    L = _traffic(sn)
    fb = _feedback(sn)
    cap = np.asarray(sn.cap, dtype=float).ravel()
    classcap = np.atleast_2d(np.asarray(sn.classcap, dtype=float))

    laws = [[None] * K for _ in range(M)]
    tabs = [[None] * K for _ in range(M)]
    means = np.zeros((M, K))
    for ist in range(M):
        ind = int(sn.stationToNode[ist])
        if int(sn.nodetype[ind]) == int(NodeType.SOURCE):
            continue
        name = sn.nodenames[ind]
        rpos = [int(r) for r in np.flatnonzero(L[ist, :] > 0)]
        if not rpos:
            continue
        if np.isfinite(cap[ist]) or np.any(np.isfinite(classcap[ist, rpos])):
            raise LineUnsupportedError(
                "getCdfRespT: station '%s' has a finite buffer, which drops or blocks jobs and breaks "
                "the product form.%s" % (name, _USE), error_id='LINE:unsupported:Structure')
        c = nservers[ist]
        sched = _sched_name(sn, ist)
        if sched == 'INF':
            for r in rpos:
                _need_ph(sn, ist, r, name)
                D0, D1 = proc(ist, r)
                laws[ist][r] = [D0, D1]
                means[ist, r] = float(map_mean(D0, D1))
        elif sched == 'FCFS':
            mu = []
            for r in rpos:
                D0, _ = proc(ist, r)
                if D0 is None or D0.shape[0] != 1:
                    raise LineUnsupportedError(
                        "getCdfRespT: FCFS station '%s' serves class '%s' with a non-exponential law, which "
                        "breaks the product form.%s" % (name, sn.classnames[r], _USE),
                        error_id='LINE:unsupported:Distribution')
                mu.append(float(rates[ist, r]))
            mu = np.asarray(mu)
            if mu.max() - mu.min() > 1e-9 * mu.max():
                raise LineUnsupportedError(
                    "getCdfRespT: FCFS station '%s' has class-dependent service rates, which break the "
                    "product form.%s" % (name, _USE), error_id='LINE:unsupported:Structure')
            mu = float(mu[0])
            if not np.isfinite(c) or c <= 0:
                c = 1
            c = int(round(c))
            a = float(np.sum(L[ist, rpos])) / mu
            if a >= c:
                raise LineUnsupportedError(
                    "getCdfRespT: station '%s' is unstable, so it has no stationary response time." % name,
                    error_id='LINE:unsupported:Analysis')
            PC = _erlang_c(a, c)
            D0 = np.array([[-(c * mu - a * mu), c * mu - a * mu], [0.0, -mu]])
            law = [D0, np.outer(-np.sum(D0, axis=1), np.array([PC, 1.0 - PC]))]
            for r in rpos:
                laws[ist][r] = law
                means[ist, r] = float(map_mean(law[0], law[1]))
        elif sched in ('PS', 'LCFSPR'):
            disc = sched
            if c != 1:
                raise LineUnsupportedError(
                    "getCdfRespT: %s station '%s' has %d servers; the exact sojourn law is known for a "
                    "single server only.%s" % (disc, name, int(c), _USE), error_id='LINE:unsupported:Structure')
            if fb[ist]:
                raise LineUnsupportedError(
                    "getCdfRespT: jobs can return to %s station '%s'; its sojourn depends on the arrivals "
                    "after the tagged job, which feedback makes correlated with the state it found, so no "
                    "exact law is known.%s" % (disc, name, _USE), error_id='LINE:unsupported:Structure')
            lam = float(np.sum(L[ist, rpos]))
            rho = 0.0
            for r in rpos:
                _need_ph(sn, ist, r, name)
                D0, D1 = proc(ist, r)
                rho += L[ist, r] * float(map_mean(D0, D1))
            if rho >= 1:
                raise LineUnsupportedError(
                    "getCdfRespT: station '%s' is unstable, so it has no stationary response time." % name,
                    error_id='LINE:unsupported:Analysis')
            for r in rpos:
                D0, D1 = proc(ist, r)
                means[ist, r] = float(map_mean(D0, D1)) / (1.0 - rho)
            if sched == 'PS':
                # one M/PH/1-PS queue whose requirement is the traffic mix
                parts, blocks, off = [], {}, 0
                for r in rpos:
                    D0, D1 = proc(ist, r)
                    n = D0.shape[0]
                    blocks[r] = (off, off + n)
                    parts.append((L[ist, r] / lam) * np.ravel(map_pie(D0, D1)))
                    off += n
                alpha = np.concatenate(parts)
                T = np.zeros((off, off))
                for r in rpos:
                    D0, _ = proc(ist, r)
                    a0, a1 = blocks[r]
                    T[a0:a1, a0:a1] = D0
                for r in rpos:
                    D0, D1 = proc(ist, r)
                    talpha = np.zeros(off)
                    a0, a1 = blocks[r]
                    talpha[a0:a1] = np.ravel(map_pie(D0, D1))
                    tabs[ist][r] = (lambda t, alpha=alpha, T=T, talpha=talpha, lam=lam:
                                    np.asarray(qsys_mg1_ps(lam, alpha, T, t=t, tag_alpha=talpha)['cdfUncond'],
                                               dtype=float).ravel())
            else:
                # MMAP[K]/G[K]/1 LCFS-PR with K independent Poisson streams
                D = [np.array([[-lam]]), np.array([[lam]])]
                svc = []
                for r in rpos:
                    D.append(np.array([[L[ist, r]]]))
                    D0, D1 = proc(ist, r)
                    svc.append([D0, D1])
                for j, r in enumerate(rpos):
                    tabs[ist][r] = (lambda t, D=D, svc=svc, j=j:
                                    np.asarray(qsys_mmapgk1_lcfspr(D, svc, w_points=t).respCDF[j, :],
                                               dtype=float).ravel())
        else:
            raise LineUnsupportedError(
                "getCdfRespT on an open network supports FCFS, INF, PS and LCFS-PR stations; station '%s' "
                "is %s, whose per-visit sojourn law is not known in product form.%s" % (name, sched, _USE),
                error_id='LINE:unsupported:Scheduling')

    # common grid around the largest mean sojourn
    Tm = float(np.max(means)) if means.size else 0.0
    RD = [[None] * K for _ in range(M)]
    if not Tm > 0:
        return RD
    # The top of the grid is the first decade above Tm by which EVERY law
    # holds 1 - FineTol: a slow service phase gives a PS or LCFS-PR sojourn a
    # tail far beyond ten means (a HyperExp of SCV 4 still misses 1e-2 at 10*Tm)
    from ...constants import GlobalConstants
    tend = Tm * 10.0 ** np.arange(1, 5)
    Fend = np.ones(tend.size)
    for ist in range(M):
        for r in range(K):
            if laws[ist][r] is not None:
                Fend = np.minimum(Fend, np.ravel(map_cdf(laws[ist][r][0], laws[ist][r][1], tend)))
            elif tabs[ist][r] is not None:
                Fend = np.minimum(Fend, tabs[ist][r](tend))
    hit = np.flatnonzero(1.0 - Fend <= GlobalConstants.FineTol)
    if hit.size == 0:
        iend = tend.size - 1
        import warnings
        warnings.warn('The response time CDFs hold only %.6f of their mass on the computed support.' % Fend[-1])
    else:
        iend = int(hit[0])
    tset = np.logspace(np.log10(Tm) - 2.0, np.log10(tend[iend]), 100)
    for ist in range(M):
        for r in range(K):
            if laws[ist][r] is not None:
                F = np.ravel(map_cdf(laws[ist][r][0], laws[ist][r][1], tset))
                RD[ist][r] = np.column_stack([F, tset])
            elif tabs[ist][r] is not None:
                RD[ist][r] = np.column_stack([tabs[ist][r](tset), tset])
    return RD


def _need_ph(sn, ist, r, name):
    """The sojourn laws here are phase-type computations on a RENEWAL service
    law: sn.proc holds a fitted approximation for a non-Markovian law, and a
    MAP's correlation between successive services is not a per-job law."""
    from ...constants import ProcessType
    procid = np.asarray(sn.procid, dtype=object)
    pid = procid[ist, r]
    if not hasattr(pid, 'name'):
        pid = ProcessType(int(pid))
    if pid.name not in _PH_FAMILIES:
        raise LineUnsupportedError(
            "getCdfRespT: station '%s' serves class '%s' with a %s law, which is not phase-type.%s"
            % (name, sn.classnames[r], pid.name, _USE), error_id='LINE:unsupported:Distribution')


def _traffic(sn):
    """L[i,r]: class-r traffic offered to station i, the chain's exogenous rate
    times the class visits normalized to the chain's reference station."""
    M = sn.nstations
    K = sn.nclasses
    rates = np.asarray(sn.rates, dtype=float)
    chains = np.atleast_2d(np.asarray(sn.chains))
    L = np.zeros((M, K))
    from ...api.sn.refstat_chain import sn_get_refstat_chain
    refstatchain = sn_get_refstat_chain(sn)
    for c in range(chains.shape[0]):
        inchain = np.flatnonzero(chains[c, :])
        ref = int(refstatchain[c])  # chain anchor
        lamc = float(np.nansum(rates[ref, inchain]))
        if not lamc > 0:
            continue
        vis = np.asarray(sn.visits[c], dtype=float)
        vref = float(np.sum(vis[int(sn.stationToStateful[ref]), inchain]))
        if not vref > 0:
            continue
        for ist in range(M):
            L[ist, inchain] = lamc * vis[int(sn.stationToStateful[ist]), inchain] / vref
    return L


def _feedback(sn):
    """fb[i]: some route leads from station i back to station i, in any class."""
    K = sn.nclasses
    rt = np.asarray(sn.rt, dtype=float)
    nsf = rt.shape[0] // K
    A = rt.reshape(nsf, K, nsf, K).sum(axis=(1, 3)) > 0
    # sn.rt closes an open network by sending departing jobs back to the
    # Source; that edge is a departure, not a route, so no path may pass
    # through a Source
    from ...api.sn.network_struct import NodeType
    for ist in range(sn.nstations):
        if int(sn.nodetype[int(sn.stationToNode[ist])]) == int(NodeType.SOURCE):
            A[:, int(sn.stationToStateful[ist])] = False
    R = A.copy()
    for k in range(nsf):
        R = R | (R[:, [k]] & R[[k], :])
    return [bool(R[int(sn.stationToStateful[ist]), int(sn.stationToStateful[ist])])
            for ist in range(sn.nstations)]


def _erlang_c(a, c):
    """Erlang-C probability of waiting in an M/M/c queue with offered load a < c."""
    if a <= 0:
        return 0.0
    la = log(a)
    logterms = [k * la - lgamma(k + 1) for k in range(c)]
    lastlog = c * la - lgamma(c + 1) - log(1 - a / c)
    mx = max(logterms + [lastlog])
    return exp(lastlog - mx) / (sum(exp(t - mx) for t in logterms) + exp(lastlog - mx))
