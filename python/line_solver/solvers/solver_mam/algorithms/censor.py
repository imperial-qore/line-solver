"""SolverMAM method 'censor': the network CTMC as a system of connected LDQBDs.

Native Python port of MATLAB solver_mam_censor.m. The chain is solved by the
successive censoring algorithm of Baer, Al Hanbali, Boucherie and van Ommeren
(Ann. Oper. Res. 310:389-410, 2022), ldqbd_censor.

THE CHAIN. The generator and state space are those SolverCTMC builds
(solver_ctmc, so open classes are truncated at options.cutoff exactly as
there), and the metrics are SolverCTMC's own extraction: only the stationary
solve is replaced, through the stationary_fcn argument of the CTMC handler.

THE LEVEL is the total job count at one station, the LEVEL STATION:
options.config['censor_level'] (a station name, or a 1-BASED station index as
in the MATLAB, JAR and C++ twins) or, by default, each station in decreasing
order of the range of its job count until one works. The PHASE of a state is
its local state at the level station.

THE SETS are the classes of a partition keyed by the local states of a subset
of the other stateful nodes. Every subset is a candidate, down to the empty
key, a single set, which is plain linear level reduction and applies whenever
every transition moves the level station by at most one job. Among the
candidates that admit an order the one with the least estimated work is
solved. Inside a set the levels present are renumbered by rank.

THE ORDER. Censoring a set k adds, between the remaining states i and j, the
paths i -> k -> ... -> k -> j, and this fill depends on WHICH sets have been
censored, not on the order: so the pattern each set has when its turn comes is
fixed by the sets before it, and it only grows. A set must be block
tridiagonal by level when censored (and the last one when solved), so an
elimination that breaks any remaining set is never part of a valid order. The
order is built greedily on the sparsity pattern: at each step a set is
censored whose fill keeps every remaining set block tridiagonal, the one with
the least fill. The values never cancel (the update is nonnegative), so the
structural verdict is ldqbd_censor's numeric one.

A reducible chain is solved on its recurrent class when it has exactly one;
with several the answer depends on the initial state and the method refuses.

Ties are broken exactly as in MATLAB: candidate level stations by a stable
descending sort of the job-count range, key subsets in nchoosek order, set
labels in lexicographic order of the key local states (unique 'rows'), and the
greedy order by the first set with strictly least fill.
"""

from itertools import combinations
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from line_solver.api.io.errors import LineInputError, LineUnsupportedError
from line_solver.api.io.logging import line_debug, line_warning

# Partitions into more than MAXSETS sets are skipped: the greedy order is
# quadratic in the number of sets.
MAXSETS = 64

# Default of options.config['censor_states_max']: the level blocks are dense,
# so the method solves chains of at most this many states.
CENSOR_STATES_MAX = 10000


def censor_states_max(options) -> int:
    """options.config['censor_states_max'], or the default 10000."""
    config = getattr(options, 'config', None) or {}
    if not isinstance(config, dict):
        config = dict(getattr(config, '__dict__', {}))
    v = config.get('censor_states_max')
    return CENSOR_STATES_MAX if v is None else int(v)


def censor_applicable(sn, options) -> Tuple[bool, str]:
    """Screen the censor method before its chain is built.

    Refuses when the worst-case CTMC state space (state_space_log_size, the
    estimate SolverCTMC.isStateSpaceTractable uses, after sn_nonmarkov_toph and
    at the cutoff the analyzer installs) is above censor_states_max. The
    estimate is never below the generated chain, which _mam_censor_solve checks
    against the same cap. Mirrors MATLAB mam_censor_applicable and JAR
    Solver_mam_censor.applicable.

    Returns:
        (ok, reason), reason empty when ok.
    """
    from types import SimpleNamespace
    from line_solver.api.solvers.ctmc.memory_guard import state_space_log_size
    from line_solver.api.sn import sn_nonmarkov_toph
    states_max = censor_states_max(options)
    config = getattr(options, 'config', None) or {}
    if not isinstance(config, dict):
        config = dict(getattr(config, '__dict__', {}))
    try:
        snp = sn_nonmarkov_toph(sn, {'config': config})
        log_n = state_space_log_size(snp, SimpleNamespace(cutoff=getattr(options, 'cutoff', None)))
    except Exception:  # noqa: BLE001 - an estimator failure is not a refusal
        # the analyzer checks the chain it generates and reports the real error
        return True, ''
    # a state count is an integer: half a state of slack keeps round-off in the
    # log-size from refusing a chain of exactly states_max states
    if log_n > np.log(states_max + 0.5):
        return False, ('The censor method solves chains of at most '
                       'options.config.censor_states_max = %d states, and the worst-case state '
                       'space of this model is about %.3g states. Raise the cap, lower '
                       'options.cutoff, or use SolverCTMC.' % (states_max, np.exp(log_n)))
    return True, ''


def solver_mam_censor(sn, options):
    """Solve SolverCTMC's chain of the network by successive censoring.

    Args:
        sn: NetworkStruct (after sn_nonmarkov_toph, as SolverMAM dispatches it).
        options: SolverMAMOptions. Reads tol, verbose, cutoff (open classes;
            infinite when unset, as MATLAB's SolverMAM default), force, timeout
            and config['censor_level'].

    Returns:
        (QN, UN, RN, TN, CN, XN, totiter, info). info reports the level station
        ('levelStation', 0-based station index, and 'levelStationName'), the set
        key ('keyNodes', 0-based stateful node indices), the number of sets, the
        order found (0-based set labels), the phase counts, the estimated work,
        the number of states of the recurrent class and how many candidate
        partitions were ordered.
    """
    from line_solver.api.solvers.ctmc.handler import (
        solver_ctmc, SolverCTMCOptions as CTMCHandlerOptions)

    info: Dict[str, Any] = {'levelStation': None, 'keyNodes': [], 'nsets': 0,
                            'order': [], 'nstates': 0}

    def _stationary(Q, state_space, state_space_aggr, snx):
        pi, sinfo = _mam_censor_solve(Q, state_space, state_space_aggr, snx, options)
        info.update(sinfo)
        return pi

    cutoff = getattr(options, 'cutoff', None)
    if cutoff is None:
        cutoff = float('inf')
    # An open model with an infinite cutoff (the SolverMAM default) takes
    # SolverCTMC's own fallback (@SolverCTMC/runAnalyzer), since the untruncated
    # chain cannot be generated.
    if np.any(np.isinf(np.asarray(sn.njobs, dtype=float))) and np.all(np.isinf(np.asarray(cutoff, dtype=float))):
        cutoff = int(np.ceil(6000.0 ** (1.0 / (sn.nstations * sn.nclasses))))
        line_warning('solver_mam_censor',
                     'The model has open chains and no finite cutoff, setting cutoff=%d.' % cutoff)
    hopts = CTMCHandlerOptions(
        method='default',
        tol=getattr(options, 'tol', 1e-6),
        verbose=getattr(options, 'verbose', False),
        cutoff=cutoff,
        force=getattr(options, 'force', False),
        timeout=getattr(options, 'timeout', float('inf')),
    )
    r = solver_ctmc(sn, hopts, stationary_fcn=_stationary)
    # the same post-processing SolverCTMC applies to its handler result
    from line_solver.api.sn.getters import sn_pn_avg_rates
    r.T, _, r.R = sn_pn_avg_rates(sn, r.Q, r.T, None, r.R)
    totiter = 1
    return r.Q, r.U, r.R, r.T, r.C, r.X, totiter, info


def _is_empty_spec(spec) -> bool:
    """MATLAB isempty on options.config.censor_level."""
    if spec is None:
        return True
    if isinstance(spec, str):
        return len(spec) == 0
    if isinstance(spec, (list, tuple, np.ndarray)):
        return np.size(spec) == 0
    return False


def _censor_level_station(sn, spec) -> int:
    """0-based station index named by options.config['censor_level'].

    A string is a station name; an integer is a 1-BASED station index, the
    convention the MATLAB, JAR and C++ twins share for this key.
    """
    if isinstance(spec, np.ndarray) and spec.size == 1:
        spec = spec.reshape(-1)[0]
    if isinstance(spec, (str, np.str_)):
        names = [sn.nodenames[int(n)] for n in np.asarray(sn.stationToNode).ravel()]
        for ist, name in enumerate(names):
            if name == str(spec):
                return ist
        raise LineInputError('options.config.censor_level names no station: %s' % str(spec),
                             error_id='LINE:input:Argument')
    if (isinstance(spec, (int, float, np.integer, np.floating)) and not isinstance(spec, (bool, np.bool_))
            and np.isfinite(spec) and float(spec) == round(float(spec))
            and 1 <= spec <= int(sn.nstations)):
        return int(round(float(spec))) - 1
    raise LineInputError('options.config.censor_level must be a station name or index',
                         error_id='LINE:input:Argument')


def _pattern(A) -> sp.csr_matrix:
    """0/1 float CSR with the stored nonzeros of A."""
    A = sp.csr_matrix(A, dtype=float)
    A.eliminate_zeros()
    A.data[:] = 1.0
    return A


def _mam_censor_solve(Q, SS, SSa, sn, options) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Stationary vector of Q by successive censoring (MATLAB mam_censor_solve)."""
    Q = sp.csr_matrix(Q, dtype=float)
    n = Q.shape[0]
    SS = np.asarray(SS)
    SSa = np.asarray(SSa, dtype=float)
    info: Dict[str, Any] = {'levelStation': None, 'keyNodes': [], 'nsets': 0,
                            'order': [], 'nstates': n}

    # SIZE: the level blocks are dense, so the method stops at
    # options.config['censor_states_max'] states of the generated chain, the
    # same bound in every codebase (MATLAB mam_censor_solve).
    states_max = censor_states_max(options)
    if n > states_max:
        raise LineUnsupportedError(
            'the censor method solves chains of at most options.config.censor_states_max = %d '
            'states, and this one has %d. Raise the cap, lower options.cutoff, or use '
            'SolverCTMC.' % (states_max, n),
            error_id='LINE:unsupported:StateSpace')

    # recurrent class: a strongly connected component with no arc leaving it
    A = Q.tocoo()
    off = (A.row != A.col) & (A.data > 0)
    arow, acol = A.row[off], A.col[off]
    G = sp.csr_matrix((np.ones(arow.size), (arow, acol)), shape=(n, n))
    ncomp, labels = connected_components(G, directed=True, connection='strong', return_labels=True)
    recurrent = np.ones(ncomp, dtype=bool)
    leaving = labels[arow] != labels[acol]
    recurrent[labels[arow[leaving]]] = False
    nrec = int(np.count_nonzero(recurrent))
    if nrec != 1:
        raise LineUnsupportedError(
            'the censor method needs a chain with one recurrent class; this one has %d, so its '
            'stationary distribution depends on the initial state' % nrec,
            error_id='LINE:unsupported:Structure')
    keep = np.nonzero(recurrent[labels])[0]
    Qr = Q[keep, :][:, keep].tocsr()
    SS = SS[keep, :]
    SSa = SSa[keep, :]
    nr = keep.size

    # job count of each station in each state; SSa holds per-class counts by
    # STATION here (M*K columns), where MATLAB's is by stateful node
    K = int(sn.nclasses)
    M = int(sn.nstations)
    cnt = np.zeros((nr, M))
    for ist in range(M):
        cnt[:, ist] = SSa[:, ist * K:(ist + 1) * K].sum(axis=1)
    # column span of each stateful node in a state-space row
    nstateful = int(sn.nstateful)
    w = [int(np.atleast_2d(np.asarray(sn.space[isf])).shape[1]) for isf in range(nstateful)]
    sf_shift = np.concatenate(([0], np.cumsum(w[:-1]))).astype(int) if nstateful > 0 else np.zeros(0, dtype=int)
    station_to_stateful = np.asarray(sn.stationToStateful).ravel()

    # candidate level stations
    config = getattr(options, 'config', None) or {}
    spec = config.get('censor_level') if isinstance(config, dict) else None
    if not _is_empty_spec(spec):
        cand = [_censor_level_station(sn, spec)]
    else:
        # a Source holds Inf jobs in every state: no level, range 0 (Inf-Inf is NaN)
        with np.errstate(invalid='ignore'):
            rng = cnt.max(axis=0) - cnt.min(axis=0)
        rng[~np.isfinite(rng)] = 0.0
        order = np.argsort(-rng, kind='stable')
        cand = [int(L) for L in order if rng[L] > 0]
        if not cand:
            cand = [0]

    P = Qr.tocoo()
    mask = (P.data != 0) & (P.row != P.col)
    pr, pc = P.row[mask], P.col[mask]
    P = sp.csr_matrix((np.ones(pr.size), (pr, pc)), shape=(nr, nr))

    # Every feasible (level station, key) pair is a candidate partition. The one
    # with the least estimated work is solved: the block LU of each set costs
    # sum_l p_l^3, and the update of the remaining sets n_k*|cols|*(max p + |rows|).
    # The factor term alone is a lower bound, so a candidate whose bound already
    # exceeds the best cost is not ordered at all; the single set (plain level
    # reduction) is ordered first and bounds the rest. Partitions into more than
    # MAXSETS sets, or into singletons, are skipped: the greedy order is quadratic
    # in the number of sets and a singleton partition is Gaussian elimination.
    best_cost = float('inf')
    best = None
    ncand = 0
    for L in cand:
        lev = cnt[:, L]
        # a single set needs every transition to move the level by at most one
        if np.any(np.abs(lev[pr] - lev[pc]) > 1):
            continue
        lsf = int(station_to_stateful[L])
        others = [isf for isf in range(nstateful) if isf != lsf]
        for sz in range(len(others) + 1):
            for key_nodes in combinations(others, sz):
                cols: List[int] = []
                for isf in key_nodes:
                    cols.extend(range(sf_shift[isf], sf_shift[isf] + w[isf]))
                if not cols:
                    setid = np.zeros(nr, dtype=int)
                else:
                    _, setid = np.unique(SS[:, cols], axis=0, return_inverse=True)
                    setid = np.asarray(setid).ravel().astype(int)
                S = int(setid.max()) + 1
                if S > MAXSETS or (S > 1 and S == nr):
                    continue
                lvl = np.zeros(nr, dtype=int)
                pcnt: List[np.ndarray] = []
                for s in range(S):
                    ix = np.nonzero(setid == s)[0]
                    _, rank = np.unique(lev[ix], return_inverse=True)
                    rank = np.asarray(rank).ravel().astype(int)
                    lvl[ix] = rank
                    pcnt.append(np.bincount(rank).astype(float))
                if sum(float(np.sum(p ** 3)) for p in pcnt) >= best_cost:
                    continue
                ordr, cost = _censor_order(P, setid, lvl, S, pcnt)
                ncand += 1
                if ordr is not None and cost < best_cost:
                    best_cost = cost
                    best = {'L': L, 'keyNodes': list(key_nodes), 'setid': setid,
                            'lvl': lvl, 'S': S, 'ord': ordr}
    if best is None or not np.isfinite(best_cost):
        raise LineUnsupportedError(
            'the censor method found no level station whose job count changes by at most one '
            "job per transition; the chain is not a system of connected LDQBDs in any station's "
            'queue length', error_id='LINE:unsupported:Structure')

    # permute to (set, level, phase) and solve
    from line_solver.api.mam.ldqbd_censor import ldqbd_censor
    S, setid, lvl, ordr = best['S'], best['setid'], best['lvl'], best['ord']
    perm = np.zeros(nr, dtype=int)
    phases: List[List[int]] = []
    pos = 0
    for j in range(S):
        ix = np.nonzero(setid == ordr[j])[0]
        # sortrows([lvl(ix), ix]): by level, then by state index (ix ascending)
        ix = ix[np.argsort(lvl[ix], kind='stable')]
        perm[pos:pos + ix.size] = ix
        pos += ix.size
        phases.append([int(x) for x in np.bincount(lvl[ix])])
    res = ldqbd_censor(Qr[perm, :][:, perm], phases)
    pir = np.zeros(nr)
    pir[perm] = np.asarray(res.pi, dtype=float).ravel()
    pi = np.zeros(n)
    pi[keep] = pir

    L = best['L']
    info['levelStation'] = int(L)
    info['levelStationName'] = sn.nodenames[int(np.asarray(sn.stationToNode).ravel()[L])]
    info['keyNodes'] = best['keyNodes']
    info['nsets'] = S
    info['order'] = list(ordr)
    info['phases'] = phases
    info['cost'] = best_cost
    info['ncandidates'] = ncand
    line_debug('censor: level station %d, key on %d stateful node(s), %d set(s), %d states, '
               '%d candidate partition(s) ordered', int(L), len(best['keyNodes']), S, nr, ncand,
               options=options)
    return pi, info


def _censor_order(P, setid, lvl, S, pcnt) -> Tuple[Optional[List[int]], float]:
    """Greedy structural elimination order and its estimated work; (None, inf) if none."""
    nr = setid.size
    alive = np.ones(nr, dtype=bool)
    # every set must start block tridiagonal by level
    r, c = P.nonzero()
    if np.any((setid[r] == setid[c]) & (np.abs(lvl[r] - lvl[c]) > 1)):
        return None, float('inf')
    P = P.copy()
    cost = 0.0
    remaining = list(range(S))
    ordr: List[int] = []
    for _step in range(S - 1):
        best = -1
        best_fill = float('inf')
        best_f = None
        best_work = 0.0
        for k in remaining:
            kix = np.nonzero(setid == k)[0]
            B = np.nonzero(alive & (setid != k))[0]
            F, ncols = _censor_fill(P, kix, B)
            fr, fc = F.nonzero()
            gr, gc = B[fr], B[fc]
            if np.any((setid[gr] == setid[gc]) & (np.abs(lvl[gr] - lvl[gc]) > 1)):
                continue
            PBB = P[B, :][:, B]
            nf = F.nnz - _pattern(F.multiply(PBB)).nnz
            if nf < best_fill:
                best = k
                best_fill = nf
                best_f = (gr, gc)
                rows_hit = int(np.count_nonzero(P[B, :][:, kix].getnnz(axis=1)))
                best_work = (float(np.sum(pcnt[k] ** 3))
                             + float(kix.size) * float(ncols) * (float(np.max(pcnt[k])) + float(rows_hit)))
        if best < 0:
            return None, float('inf')
        cost += best_work
        gr, gc = best_f
        P = _pattern(P + sp.csr_matrix((np.ones(gr.size), (gr, gc)), shape=(nr, nr)))
        kmask = setid == best
        D = sp.diags((~kmask).astype(float))
        P = _pattern(D @ P @ D)
        alive[kmask] = False
        ordr.append(best)
        remaining.remove(best)
    last = remaining[0]
    ordr.append(last)
    cost += float(np.sum(pcnt[last] ** 3))
    return ordr, cost


def _censor_fill(P, kix, B) -> Tuple[sp.csr_matrix, int]:
    """Pattern of P_Bk * (paths inside k) * P_kB, and the number of columns of B it touches."""
    nB = B.size
    X = P[kix, :][:, B]
    cols = np.nonzero(X.getnnz(axis=0) > 0)[0]
    ncols = int(cols.size)
    if ncols == 0:
        return sp.csr_matrix((nB, nB), dtype=float), 0
    X = _pattern(X[:, cols])
    Pkk = P[kix, :][:, kix]
    while True:
        Xn = _pattern(X + Pkk @ X)
        if Xn.nnz == X.nnz:
            break
        X = Xn
    Fs = _pattern(P[B, :][:, kix] @ X).tocoo()
    F = sp.csr_matrix((np.ones(Fs.nnz), (Fs.row, cols[Fs.col])), shape=(nB, nB))
    return F, ncols
