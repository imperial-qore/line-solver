"""
Load-dependent MVA analyzer on a NetworkStruct (native Python).

Port of matlab/src/solvers/MVA/solver_mvald_analyzer.m and solver_mvald.m. SolverMVA carries its own
load-dependent dispatch on the model; these functions are the struct-level entry points a decomposition
driver (e.g. da_cacheqn_retrieval) needs when it mutates sn and solves it repeatedly.
"""

import time

import numpy as np

from ...sn import (
    sn_get_demands_chain,
    sn_deaggregate_chain_results,
    sn_has_product_form,
    sn_has_fractional_populations,
)
from line_solver.api.io.errors import LineUnsupportedError

__all__ = ['solver_mvald', 'solver_mvald_analyzer']


def _nonempty(x):
    return x is not None and np.size(x) > 0


def solver_mvald(sn, options=None):
    """Exact load-dependent MVA (pfqn_mvaldmx) on chain-aggregated demands. Mirrors solver_mvald.m.

    Returns (Q, U, R, T, C, X, lG, iter), class-level.
    """
    from ...pfqn import pfqn_mvaldmx

    ch = sn_get_demands_chain(sn)
    Lchain = np.asarray(ch.Lchain, dtype=float)
    STchain = np.asarray(ch.STchain, dtype=float)
    Vchain = np.asarray(ch.Vchain, dtype=float)
    alpha = ch.alpha
    Nchain = np.asarray(ch.Nchain, dtype=float).ravel()
    refstatchain = np.asarray(ch.refstatchain).ravel().astype(int)

    with np.errstate(divide='ignore', invalid='ignore'):
        ST = 1.0 / np.asarray(sn.rates, dtype=float)
    ST[np.isnan(ST)] = 0.0

    M = STchain.shape[0]
    C = sn.nchains
    S = np.asarray(sn.nservers, dtype=float).ravel()
    lld = np.asarray(sn.lldscaling, dtype=float) if _nonempty(sn.lldscaling) else None
    lld_width = lld.shape[1] if lld is not None else 0

    # Nt is the CLOSED population; on a mixed model sum(Nchain) is inf
    Nt = int(round(np.sum(Nchain[np.isfinite(Nchain)])))

    # chain arrival rates, read at the reference station (the Source) of each open chain
    lam = np.zeros(C)
    open_chains = [c for c in range(C) if np.isinf(Nchain[c])]
    for c in open_chains:
        if STchain[refstatchain[c], c] > 0:
            lam[c] = 1.0 / STchain[refstatchain[c], c]

    if not open_chains:
        # PURELY CLOSED: every station enters the recursion, an infinite server as mu(n)=n
        mu_chain = np.ones((M, Nt))
        for ist in range(M):
            if np.isinf(S[ist]):
                mu_chain[ist, :] = np.arange(1, Nt + 1)
            elif lld is not None:
                mu_chain[ist, :] = lld[ist, :Nt]
        Xchain, Qchain, Uchain, _, _, _ = pfqn_mvaldmx(lam, Lchain, Nchain, 0 * Nchain, mu_chain, S)
        Xchain = np.asarray(Xchain, dtype=float).ravel()
        Qchain = np.asarray(Qchain, dtype=float)
        Uchain = np.asarray(Uchain, dtype=float)
    else:
        # MIXED OR PURELY OPEN: the Source is not a station, a delay enters as think time, and a queueing
        # station keeps its whole rate row (pfqn_ldmx_ec reads the limited-load-dependence level off it).
        source_stations = sorted({int(refstatchain[c]) for c in open_chains})
        delay_stations = [i for i in range(M) if np.isinf(S[i]) and i not in source_stations]
        queue_stations = [i for i in range(M) if i not in source_stations and i not in delay_stations]
        Zchain = np.zeros(C)
        for c in range(C):
            Zchain[c] = float(np.sum(Lchain[delay_stations, c])) if delay_stations else 0.0
        ncol = max(1, Nt)
        for qi in queue_stations:
            # first column of the trailing constant run, the level b of pfqn_ldmx_ec
            b = lld_width
            while b > 1 and lld[qi, b - 2] == lld[qi, b - 1]:
                b -= 1
            ncol = max(ncol, b)
        nq = len(queue_stations)
        mu_chain = np.ones((nq, ncol))
        for k, qi in enumerate(queue_stations):
            if lld_width > 0:
                avail = min(ncol, lld_width)
                mu_chain[k, :avail] = lld[qi, :avail]
                mu_chain[k, avail:] = lld[qi, lld_width - 1]  # saturated tail
        Xchain, Qqueue, Uqueue, _, _, _ = pfqn_mvaldmx(lam, Lchain[queue_stations, :], Nchain, Zchain,
                                                      mu_chain, S[queue_stations])
        Xchain = np.asarray(Xchain, dtype=float).ravel()
        Qchain = np.zeros((M, C))
        Uchain = np.zeros((M, C))
        if nq > 0:
            Qchain[queue_stations, :] = np.asarray(Qqueue, dtype=float)
            Uchain[queue_stations, :] = np.asarray(Uqueue, dtype=float)
        for di in delay_stations:
            # infinite server: X*L for a closed chain, lambda*L for an open one
            Qchain[di, :] = Lchain[di, :] * Xchain

    Tchain = np.tile(Xchain.reshape(1, -1), (M, 1)) * Vchain
    # PER-VISIT response time Qchain/Tchain: sn_deaggregate_chain_results multiplies the visit ratio back in
    with np.errstate(divide='ignore', invalid='ignore'):
        Rchain = Qchain / Tchain
    Rchain[~np.isfinite(Rchain)] = 0.0
    lG = np.nan

    d = sn_deaggregate_chain_results(sn, Lchain, None, STchain, Vchain, alpha, None, Uchain,
                                     Rchain, Tchain, None, Xchain.reshape(1, -1))
    Q, U, R, T, Cc, X = d.Q, d.U, d.R, d.T, d.C, d.X

    # busy-server FRACTION under load-dependent scaling: carried load over ceff = max(nservers, peak lld)
    if lld is not None:
        U = np.array(U, dtype=float, copy=True)
        for ist in range(M):
            if np.isfinite(S[ist]):
                ceff = max(S[ist], float(np.max(lld[ist, :])))
                for r in range(sn.nclasses):
                    if ST[ist, r] > 0:
                        U[ist, r] = T[ist, r] * ST[ist, r] / ceff
    return Q, U, R, T, Cc, X, lG, 1


def solver_mvald_analyzer(sn, options=None):
    """Load-dependent MVA analyzer. Mirrors matlab/src/solvers/MVA/solver_mvald_analyzer.m.

    'exact'/'mva' run solver_mvald; 'default' upgrades a small closed (or any open) product-form model to
    solver_mvald as MATLAB does, and otherwise, like 'amva'/'qd'/'lin'/'qdlin', runs the load-dependent AMVA.
    """
    from .analyzers import MVAResult, solver_amva
    from .handler import SolverMVAOptions
    import copy

    t0 = time.time()
    if options is None:
        options = SolverMVAOptions()
    method = str(getattr(options, 'method', 'default') or 'default').lower()
    if method.startswith('amva.'):
        method = method[5:]

    has_cd = _nonempty(getattr(sn, 'cdscaling', None)) or _nonempty(getattr(sn, 'jdscaling', None))
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    it = 0
    if method in ('exact', 'mva'):
        if has_cd:
            raise LineUnsupportedError('Exact class-/joint-dependent solver not available in MVA.',
                                       error_id='LINE:unsupported:ClassDependence')
        Q, U, R, T, C, X, lG, it = solver_mvald(sn, options)
    elif method in ('default', 'amva', 'qd', 'lin', 'qdlin'):
        if (method == 'default' and not has_cd and np.all(np.isfinite(njobs)) and sn.nchains <= 4
                and np.sum(njobs) <= 20 and sn_has_product_form(sn) and not sn_has_fractional_populations(sn)):
            Q, U, R, T, C, X, lG, it = solver_mvald(sn, options)
            method = 'exact'
        elif method == 'default' and not has_cd and np.all(np.isinf(njobs)) and sn_has_product_form(sn):
            Q, U, R, T, C, X, lG, it = solver_mvald(sn, options)
            method = 'exact'
        else:
            opts = copy.copy(options)
            opts.method = method
            ret = solver_amva(sn, opts)
            Q, U, R, T, C, X, lG, it = ret.Q, ret.U, ret.R, ret.T, ret.C, ret.X, ret.lG, ret.it
            method = getattr(ret, 'method', None) or method
    else:
        raise LineUnsupportedError('The %s method is not supported by the load-dependent MVA solver.' % method,
                                   error_id='LINE:unsupported:Method')

    res = MVAResult()
    res.QN, res.UN, res.RN, res.TN, res.CN, res.XN = Q, U, R, T, C, X
    res.AN = np.array(T, copy=True) if T is not None else None
    res.WN = np.array(R, copy=True) if R is not None else None
    res.logNormConstAggr = lG
    res.iter = it
    res.method = method
    res.runtime = time.time() - t0
    return res
