"""
Round-robin (SchedStrategy.RR) stations: FCFS service with a finite time slice
(quantum), Haverkort (1998), Sect. 6.4.

Port of the MATLAB ``State.rrInfo``, ``State.rrSpace`` and
``State.afterEventStationRR`` (and of the JAR ``jline.lang.state.RoundRobin``).

The job in service runs until its service completes or its quantum expires,
whichever comes first. On expiry it is preempted, keeps its service phase
(preemptive resume) and rejoins the TAIL of the queue, while the head of the
queue enters service. Every entry into service draws a fresh quantum, and there
is no context-switch overhead.

State layout: the FCFS preempt-resume row ``[buffer | server | vars]``. The
buffer holds right-aligned (class, phase) pairs, 1-based, the OLDEST waiting job
on the right and empty pairs on the left. The server columns count the class-r
jobs in service per service phase. The RR block TRAILS the local variables (it
is appended last, as the polling controller is) and holds m(r, k, q), the number
of class-r jobs in service in service phase k whose quantum is in phase q, at
block column ``off[r] + k*Q[r] + q`` (0-based).
"""

import numpy as np

from ...constants import EventType, ProcessType
from ..io.errors import LineInputError, LineUnsupportedError


_PH_PROCS = ('EXP', 'ERLANG', 'HYPEREXP', 'PH', 'APH', 'COXIAN', 'COX2')


def _is_rr(sn, ind):
    if sn.isstation is None or not sn.isstation[ind]:
        return False
    ist = int(sn.nodeToStation[ind])
    if ist < 0:
        return False
    return getattr(sn.sched[ist], 'name', None) == 'RR'


def _class_param(np_ind, r):
    if not isinstance(np_ind, dict):
        return None
    entry = np_ind.get(r)
    return entry if isinstance(entry, dict) else None


def rr_info(sn, ind):
    """Derived description of the RR block at node ``ind`` (0-based), or None
    when the node is not an RR station. Memoized on ``sn.nodeparam[ind]``.

    Fields: K, Q (service and quantum phases per class), off (block offset of
    each class), width (sum K*Q), qT (quantum sub-generator D0), qt (exit rate
    column -D0*1), qa (quantum initial probability vector) and markovian (False
    for a quantum with no renewal phase-type form, which only simulation solves).
    """
    if not _is_rr(sn, ind):
        return None
    nodeparam = getattr(sn, 'nodeparam', None)
    np_ind = nodeparam.get(ind) if isinstance(nodeparam, dict) else None
    if isinstance(np_ind, dict) and isinstance(np_ind.get('rrinfo'), dict):
        return np_ind['rrinfo']
    ist = int(sn.nodeToStation[ind])
    R = int(sn.nclasses)
    phasessz = np.atleast_2d(np.asarray(sn.phasessz, dtype=int))
    info = {'K': np.ones(R, dtype=int), 'Q': np.ones(R, dtype=int),
            'qT': [None] * R, 'qt': [None] * R, 'qa': [None] * R,
            'markovian': np.ones(R, dtype=bool)}
    for r in range(R):
        info['K'][r] = max(int(phasessz[ist, r]), 1)
        cp = _class_param(np_ind, r)
        if cp is None or 'rrQuantumDist' not in cp:
            raise LineInputError(
                'Round-robin station %s has no quantum for class %s.'
                % (sn.nodenames[ind], sn.classnames[r]),
                error_id='LINE:input:Model')
        rep = cp.get('rrQuantum')
        procid = cp.get('rrQuantumProcId')
        pname = getattr(procid, 'name', None)
        if pname is None:
            try:
                pname = ProcessType(int(procid)).name
            except (TypeError, ValueError):
                pname = ''
        if rep is None or pname not in _PH_PROCS:
            info['markovian'][r] = False
            info['qT'][r] = np.array([[-1.0]])
            info['qt'][r] = np.array([1.0])
            info['qa'][r] = np.array([1.0])
            continue
        D0 = np.atleast_2d(np.asarray(rep[0], dtype=float))
        D1 = np.atleast_2d(np.asarray(rep[1], dtype=float))
        from ..mam.map_analysis import map_pie
        info['Q'][r] = D0.shape[0]
        info['qT'][r] = D0
        info['qt'][r] = -np.sum(D0, axis=1)
        info['qa'][r] = np.ravel(np.asarray(map_pie(D0, D1), dtype=float))
    KQ = info['K'] * info['Q']
    info['off'] = np.concatenate([[0], np.cumsum(KQ[:-1])]).astype(int)
    info['width'] = int(np.sum(KQ))
    if isinstance(nodeparam, dict):
        if not isinstance(np_ind, dict):
            nodeparam[ind] = np_ind = {}
        np_ind['rrinfo'] = info
    return info


def rr_width(sn, ind):
    """Number of local-variable columns of the RR block at node ``ind``; 0 when
    the node is not an RR station."""
    info = rr_info(sn, ind)
    return 0 if info is None else int(info['width'])


def _compositions(n, parts):
    """All ways of putting n identical jobs into ``parts`` ordered bins."""
    if parts == 1:
        return [[n]]
    out = []
    for first in range(n, -1, -1):
        for rest in _compositions(n - first, parts - 1):
            out.append([first] + rest)
    return out


def rr_space(sn, ind, space, nvar_before, init_only=False):
    """Append the RR block to the rows of ``space``, which hold the
    ``[buffer | server | other vars]`` layout of an RR station with
    ``nvar_before`` local-variable columns already present.

    Each row is expanded into one row per way of splitting the server count of
    every (class, service phase) pair over the quantum phases. With
    ``init_only`` a row gets one block instead, with every job in service in
    the first quantum phase the quantum can start in.
    """
    info = rr_info(sn, ind)
    space = np.atleast_2d(np.asarray(space, dtype=float))
    if info is None:
        return space
    if space.size == 0 or space.shape[0] == 0:
        return np.zeros((0, space.shape[1] + info['width']))
    R = int(sn.nclasses)
    K = info['K']
    sumK = int(np.sum(K))
    w = space.shape[1]
    srv0 = w - int(nvar_before) - sumK
    out = []
    for row in range(space.shape[0]):
        blocks = [[]]
        kk = 0
        for r in range(R):
            Q = int(info['Q'][r])
            for k in range(int(K[r])):
                nrk = int(round(space[row, srv0 + kk]))
                kk += 1
                if init_only:
                    b = [0] * Q
                    q0 = int(np.flatnonzero(info['qa'][r] > 0)[0])
                    b[q0] = nrk
                    opts = [b]
                else:
                    opts = _compositions(nrk, Q)
                blocks = [x + y for x in blocks for y in opts]
        for b in blocks:
            out.append(np.concatenate([space[row, :], np.asarray(b, dtype=float)]))
    return np.array(out, dtype=float)


def _bufpush(buf, r1, k1):
    """Put a (class r1, phase k1) job (1-based) at the TAIL of the right-aligned
    pair buffer, the rightmost empty pair. Returns None when the buffer is
    full."""
    buf = buf.copy()
    cls = buf[0::2]
    empty = np.flatnonzero(cls == 0)
    if empty.size == 0:
        return None
    e = int(empty[-1])
    buf[2 * e] = r1
    buf[2 * e + 1] = k1
    return buf


def _bufpush_grow(buf, r1, k1):
    """As _bufpush, prepending an empty pair when the buffer is full (simulation)."""
    out = _bufpush(buf, r1, k1)
    if out is None:
        out = _bufpush(np.concatenate([[0.0, 0.0], buf]), r1, k1)
    return out


def _promote(y, bufw, srv0, Ks, info, blk0, R):
    """Move the HEAD of the buffer (the rightmost non-empty pair) into service
    with its stored service phase and a fresh quantum. Returns a list of
    (row, probability, start-tag) tuples, one per initial quantum phase; a row
    with an empty buffer is returned unchanged."""
    buf = y[:bufw]
    cls = buf[0::2]
    nz = np.flatnonzero(cls > 0)
    if nz.size == 0:
        return [(y, 1.0, np.zeros(R))]
    h = int(nz[-1])
    c = int(buf[2 * h]) - 1
    kc = int(buf[2 * h + 1]) - 1
    newbuf = np.concatenate([[0.0, 0.0], buf[:2 * h], buf[2 * h + 2:]])
    z0 = y.copy()
    z0[:bufw] = newbuf
    z0[srv0 + Ks[c] + kc] += 1
    out = []
    qa = info['qa'][c]
    for q in range(int(info['Q'][c])):
        if qa[q] <= 0:
            continue
        z = z0.copy()
        z[blk0 + info['off'][c] + kc * info['Q'][c] + q] += 1
        st = np.zeros(R)
        st[c] = 1
        out.append((z, float(qa[q]), st))
    return out


def after_event_station_rr(sn, ind, ist, inspace, event, job_class, R, S, K, Ks,
                           mu, phi, pie, proc, lldscaling, lldlimit, cdscaling,
                           capacity, classcap, V, is_simulation=False):
    """Event handler for an RR station. Returns (outspace, outrate, outprob,
    outstart, outpreempt) as the other station handlers do.

    - ARV (passive): the job enters an idle server in service phase k ~ pie and
      quantum phase q ~ alpha_r, or else joins the buffer tail.
    - DEP (active): a job completes from (k, q) at rate m(r,k,q) t_k; the head
      of the buffer then enters service with a fresh quantum.
    - PHASE (active): the service phase moves k->k' at rate m D0(k,k') keeping
      q; the quantum phase moves q->q' at rate m T(q,q'); the quantum expires at
      rate m tq(q). An expired job goes to the buffer tail and the head enters
      service with a fresh quantum; with an empty buffer the expired job
      restarts at once with a fresh quantum (a self-loop, not emitted, when the
      restart lands in the same quantum phase).

    Load and class dependence scale the service transitions only: the quantum
    is wall-clock time and is not sped up with the server.
    """
    from .after_event_station import (_get_mu, _get_phi, _get_pie, _get_proc,
                                      _get_lld, _get_cd, _arrival_is_lost,
                                      _maybe_update_rrobin)
    info = rr_info(sn, ind)
    if not np.all(info['markovian']):
        bad = int(np.flatnonzero(~info['markovian'])[0])
        raise LineUnsupportedError(
            'The quantum of class %s at round-robin station %s has no renewal '
            'phase-type form, so it has no state-space representation. Use a phase-type quantum '
            '(Exp, Erlang, HyperExp, APH, Coxian, PH) or simulate the model with SolverLDES.'
            % (sn.classnames[bad], sn.nodenames[ind]),
            error_id='LINE:unsupported:Det')
    for r in range(R):
        pname = None
        procid = getattr(sn, 'procid', None)
        try:
            pv = procid[ist, r] if procid is not None and not isinstance(procid, dict) else None
            pname = getattr(pv, 'name', None) or (ProcessType(int(pv)).name if pv is not None else None)
        except (TypeError, ValueError, IndexError, KeyError):
            pname = None
        if pname in ('MAP', 'MMPP2'):
            raise LineUnsupportedError(
                'Round-robin station %s has a Markov-modulated (MAP) service, whose '
                'modulating phase would have to survive the quantum preemptions; this is not encoded.'
                % sn.nodenames[ind],
                error_id='LINE:unsupported:MAP')
    if event not in (EventType.ARV, EventType.DEP, EventType.PHASE):
        raise LineUnsupportedError(
            'Event %s is not supported at round-robin station %s '
            '(no reneging, retrial, breakdown or switchover at an RR queue).'
            % (getattr(event, 'name', event), sn.nodenames[ind]),
            error_id='LINE:unsupported:SchedStrategy_RR')

    K = np.atleast_1d(K).astype(int)
    Ks = np.atleast_1d(Ks).astype(int)
    sumK = int(np.sum(K))
    width = int(info['width'])
    inspace = np.atleast_2d(np.asarray(inspace, dtype=float))
    W = inspace.shape[1]
    bufw = W - sumK - V
    srv0 = bufw
    blk0 = W - width
    var0 = bufw + sumK
    Qv = info['Q']

    def blk(r, k, q):
        return blk0 + int(info['off'][r]) + k * int(Qv[r]) + q

    rows, rates, probs, starts, preempts = [], [], [], [], []

    def emit(y, rate, prob, st=None, pr=None):
        rows.append(y)
        rates.append(rate)
        probs.append(prob)
        starts.append(np.zeros(R) if st is None else st)
        preempts.append(np.zeros(R) if pr is None else pr)

    c = job_class
    for row in range(inspace.shape[0]):
        x = inspace[row, :].copy()
        buf = x[:bufw]
        nbufjobs = int(np.sum(buf[0::2] > 0))
        nsrv = float(np.sum(x[srv0:srv0 + sumK]))
        ni = nbufjobs + nsrv
        nir = np.zeros(R)
        for r in range(R):
            nir[r] = np.sum(buf[0::2] == r + 1) + np.sum(x[srv0 + Ks[r]:srv0 + Ks[r] + K[r]])

        if event == EventType.ARV:
            issig = getattr(sn, 'issignal', None)
            if issig is not None and np.size(issig) > c and bool(np.ravel(issig)[c]):
                raise LineUnsupportedError(
                    'Signal (negative customer) arrivals are not supported at '
                    'round-robin station %s.' % sn.nodenames[ind],
                    error_id='LINE:unsupported:Signal')
            cap_i = float(np.ravel(capacity)[ist]) if capacity is not None else np.inf
            ccap = float(np.asarray(classcap)[ist, c]) if classcap is not None else np.inf
            if ni + 1 > cap_i or nir[c] + 1 > ccap:
                if _arrival_is_lost(sn, ist, c):
                    emit(x, -1.0, 1.0)  # lost arrival: the offered job is counted
                continue
            pentry = _get_pie(pie, ist, c, K)
            for ke in range(int(K[c])):
                if pentry[ke] <= 0:
                    continue
                if nsrv < S:
                    qa = info['qa'][c]
                    for q in range(int(Qv[c])):
                        if qa[q] <= 0:
                            continue
                        y = x.copy()
                        y[srv0 + Ks[c] + ke] += 1
                        y[blk(c, ke, q)] += 1
                        st = np.zeros(R)
                        st[c] = 1
                        emit(y, -1.0, float(pentry[ke] * qa[q]), st)
                else:
                    nb = _bufpush(buf, c + 1, ke + 1)
                    if nb is None:
                        if not is_simulation:
                            continue  # width-full CTMC buffer: the cutoff blocks
                        nb = _bufpush_grow(buf, c + 1, ke + 1)
                    y = np.concatenate([nb, x[bufw:]])
                    emit(y, -1.0, float(pentry[ke]))

        elif event == EventType.DEP:
            xv = x.copy()
            var = xv[var0:blk0].reshape(1, -1)
            _maybe_update_rrobin(sn, ind, c, R, var)
            xv[var0:blk0] = var.ravel()
            scale = 1.0
            if ni > 0:
                scale = _get_cd(cdscaling, ist, nir, c) * _get_lld(lldscaling, ist, ni, lldlimit)
            for k in range(int(K[c])):
                tk = _get_mu(mu, ist, c, k) * _get_phi(phi, ist, c, k)
                if not tk > 0:
                    continue
                for q in range(int(Qv[c])):
                    m = x[blk(c, k, q)]
                    if m <= 0:
                        continue
                    y = xv.copy()
                    y[srv0 + Ks[c] + k] -= 1
                    y[blk(c, k, q)] -= 1
                    for z, pz, st in _promote(y, bufw, srv0, Ks, info, blk0, R):
                        emit(z, scale * m * tk * pz, 1.0, st)

        else:  # PHASE
            scale = 1.0
            if ni > 0:
                scale = _get_cd(cdscaling, ist, nir, c) * _get_lld(lldscaling, ist, ni, lldlimit)
            pr_c = _get_proc(proc, ist, c)
            D0 = np.atleast_2d(np.asarray(pr_c[0], dtype=float)) if pr_c is not None else np.zeros((1, 1))
            T = info['qT'][c]
            tq = info['qt'][c]
            qa = info['qa'][c]
            for k in range(int(K[c])):
                for q in range(int(Qv[c])):
                    m = x[blk(c, k, q)]
                    if m <= 0:
                        continue
                    # service phase move, the quantum phase is kept
                    for kd in range(int(K[c])):
                        if kd == k or kd >= D0.shape[1] or D0[k, kd] <= 0:
                            continue
                        y = x.copy()
                        y[srv0 + Ks[c] + k] -= 1
                        y[srv0 + Ks[c] + kd] += 1
                        y[blk(c, k, q)] -= 1
                        y[blk(c, kd, q)] += 1
                        emit(y, scale * m * D0[k, kd], 1.0)
                    # quantum phase move, the service phase is kept
                    for qd in range(int(Qv[c])):
                        if qd == q or T[q, qd] <= 0:
                            continue
                        y = x.copy()
                        y[blk(c, k, q)] -= 1
                        y[blk(c, k, qd)] += 1
                        emit(y, m * T[q, qd], 1.0)
                    # quantum expiry
                    if tq[q] <= 0:
                        continue
                    y = x.copy()
                    y[srv0 + Ks[c] + k] -= 1
                    y[blk(c, k, q)] -= 1
                    if nbufjobs == 0:
                        # nobody waits: the job restarts with a fresh quantum
                        for qd in range(int(Qv[c])):
                            if qa[qd] <= 0 or qd == q:
                                continue  # a restart in the same phase is a self-loop
                            z = y.copy()
                            z[srv0 + Ks[c] + k] += 1
                            z[blk(c, k, qd)] += 1
                            emit(z, m * tq[q] * qa[qd], 1.0)
                    else:
                        # the head enters service, the expired job goes to the
                        # tail with its service phase k
                        for z, pz, st in _promote(y, bufw, srv0, Ks, info, blk0, R):
                            nb = _bufpush(z[:bufw], c + 1, k + 1)
                            zz = np.concatenate([nb, z[bufw:]])
                            pr = np.zeros(R)
                            pr[c] = 1
                            emit(zz, m * tq[q] * pz, 1.0, st, pr)

    if not rows:
        return (np.zeros((0, W)), np.zeros((0, 1)), np.zeros((0, 1)),
                np.zeros((0, R)), np.zeros((0, R)))
    wmax = max(len(r) for r in rows)
    # a grown buffer is wider; it is right-aligned, so pad the others on the left
    rows = [np.concatenate([np.zeros(wmax - len(r)), r]) if len(r) < wmax else r for r in rows]
    return (np.array(rows, dtype=float),
            np.array(rates, dtype=float).reshape(-1, 1),
            np.array(probs, dtype=float).reshape(-1, 1),
            np.array(starts, dtype=float).reshape(-1, R),
            np.array(preempts, dtype=float).reshape(-1, R))
