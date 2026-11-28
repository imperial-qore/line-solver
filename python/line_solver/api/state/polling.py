"""
Polling controller for POLLING stations.

Port of the MATLAB State.polling* helpers (matlab/src/lang/+State/polling*.m).

The polling controller is stored in the trailing columns of the local-variable
block of a station state, and holds, in order, the columns [pos, swk, ctr]; each
is materialized only when the discipline actually needs it, so that a polling
station never carries state that its dynamics cannot distinguish.

  pos  index of the buffer the server is currently at (serving) or heading to
       (switching). Materialized only when at least one switchover is
       non-immediate: while a job is in service pos always equals the class of
       that job, and while the station is empty and every switchover is
       immediate the server position is unobservable (see PARKED below).
  swk  0 when the server sits at pos, otherwise the 1-based phase of the
       switchover PH into buffer pos. Materialized only when some switchover is
       non-immediate.
  ctr  the visit budget, materialized for every discipline except EXHAUSTIVE:
         GATED        jobs of class pos admitted at the polling instant that
                      have not completed yet (the job in service counts as one
                      of them), so the visit ends when ctr reaches 0;
         KLIMITED     services still permitted in this visit, the one in
                      progress included;
         GLIMITED     as GATED, but at most K of the jobs present at the
                      polling instant are admitted (G-limited);
         DECREMENTING the target class-pos population: the visit ends once the
                      population has dropped to ctr, i.e. one below the level
                      found at the polling instant (semi-exhaustive).

The three tangible controller configurations are therefore
  SERVING(p)   swk=0, one class-p job in the service facility;
  SWITCHING(p) swk>0, service facility empty;
  PARKED       swk=0, service facility empty, station empty. Reachable only when
               every switchover is immediate, in which case a server that
               completes a full lap without finding work would otherwise cycle
               in zero time forever. pos is then unobservable and canonical.

Immediate() switchovers are NOT represented as states: taking their rate
literally would put a ~1e8 rate in the generator (stiff, and a spurious state
per buffer). They are instead folded into the enclosing transition by
polling_next, which walks the cyclic order until a tangible state.

With a polling table, a load-dependent order or a visit timer
(Queue.set_polling_table / set_polling_order / set_polling_timer) the block
extends to the full controller vector [pos, swk, ctr, src, tht, trt_0..trt_{R-1}]
(polling_get_full / polling_set_full), each column again materialized only
when its feature needs it (pinfo['keep']):

  pos  with a table, the table POSITION (pinfo['ring'][pos] is the class
       served there); materialized also when the table repeats a class.
  src  load-dependent order only: 1-based class whose switchover law the server
       is walking (0 none), materialized only when the timed legs differ.
  tht  visit timer: 0 when none runs (or a non-preemptive timer has expired),
       else the 1-based phase of the holding timer (LOCAL) or of the residual
       rotation time bounding the visit (GLOBAL).
  trt  GLOBAL only, one column per polled class: the 1-based phase of the token
       rotation timer TRT_r, 0 once it has expired.

The block trails every other local variable (MAP server phases, round-robin
pointers, BAS marker). That ordering is load-bearing: the round-robin pointer is
located from the head of the local-variable block, so the polling columns must
come after it. Accordingly the columns here are indexed by counting back from
the end of space_var, never forward from its head.

Class indices are 0-based throughout (MATLAB uses 1-based); a service facility
holding no job is denoted by srvclass = -1.
"""

import numpy as np

from ...constants import PollingType, PollingOrder, PollingTimer
from ...lang.base import SchedStrategy
from ...distributions.base import Markovian
from ..io.errors import LineUnsupportedError, LineInputError


def _ph_of(dist, map_pie):
    """(D0, D1, entry vector) of a Markovian distribution."""
    repres = dist.getRepresentation()
    D0 = np.atleast_2d(np.asarray(repres[0], dtype=float))
    D1 = np.atleast_2d(np.asarray(repres[1], dtype=float))
    pie = np.ravel(np.asarray(map_pie(D0, D1), dtype=float))
    return D0, D1, pie


def _sched_val(x):
    return int(x.value) if hasattr(x, 'value') else int(x)


def _is_polling_station(sn, ind):
    """True when node ind is a station scheduled with POLLING."""
    if not sn.isstation[ind]:
        return False
    ist = int(sn.nodeToStation[ind])
    return _sched_val(sn.sched[ist]) == _sched_val(SchedStrategy.POLLING)


def _proc_disabled(sn, ist, r):
    """True when the service process of class r at station ist is absent or NaN
    (the class can never hold a job here)."""
    if sn.proc is None:
        return True
    try:
        proc_ir = sn.proc[ist][r]
    except (IndexError, KeyError, TypeError):
        return True
    if proc_ir is None:
        return True
    if isinstance(proc_ir, (list, tuple)) and len(proc_ir) > 0:
        return bool(np.any(np.isnan(np.atleast_2d(proc_ir[0]))))
    return False


def polling_info(sn, ind):
    """Derived description of the polling controller at the station of node ind,
    or None when the node is not a polling station.

    The description is a pure function of the model but is read once per state
    per synchronization while the generator is built, so it is memoized on sn.
    """
    if not _is_polling_station(sn, ind):
        return None

    cache = getattr(sn, '_pollinfo_cache', None)
    if cache is None:
        cache = {}
        sn._pollinfo_cache = cache
    if ind in cache:
        return cache[ind]

    from ..mam import map_pie

    R = int(sn.nclasses)
    ist = int(sn.nodeToStation[ind])

    pinfo = {
        'ptype': PollingType.EXHAUSTIVE,
        'pk': 1,
    }

    # Buffers the server actually visits. A class disabled at this station can
    # never hold a job, and after_event short-circuits every event carrying it
    # (K[class] == 0), so it cannot be given a switchover to walk through: such
    # a buffer is dropped from the cyclic order rather than polled forever.
    polled = np.ones(R, dtype=bool)
    for r in range(R):
        if _proc_disabled(sn, ist, r):
            polled[r] = False
    if not np.any(polled):
        raise ValueError('Polling station %d has no class with an enabled service.' % ist)
    pinfo['polled'] = polled

    np_ind = sn.nodeparam[ind] if (sn.nodeparam is not None and ind in sn.nodeparam) else None

    def _cls_param(r):
        if not isinstance(np_ind, dict):
            return None
        v = np_ind.get(r, None)
        return v if isinstance(v, dict) else None

    order = PollingOrder.CYCLIC
    thr_class = -1
    thr_L = np.inf
    tmode = PollingTimer.NONE
    tpreempt = False
    tabl = None
    tabsw = None
    for r in range(R):
        p = _cls_param(r)
        if p is None:
            continue
        pt = p.get('pollingType', None)
        if pt is not None:
            # set_polling_type writes the same discipline into every class buffer
            pinfo['ptype'] = pt
            par = p.get('pollingPar', None)
            if par:
                pinfo['pk'] = int(round(float(np.atleast_1d(par)[0])))
        if p.get('pollingTable', None) is not None and len(p['pollingTable']) > 0:
            tabl = [int(x) for x in p['pollingTable']]
            tabsw = p.get('pollingTableSw', None)
        if p.get('pollingOrder', None) is not None:
            order = PollingOrder.to_id(p['pollingOrder'])
            if order == PollingOrder.THRESHOLD:
                opar = p.get('pollingOrderPar')
                thr_class = int(opar[0])
                thr_L = float(opar[1])
        if p.get('pollingTimerScope', None) is not None:
            tmode = PollingTimer.to_id(p['pollingTimerScope'])
            tpreempt = bool(p.get('pollingTimerPreempt', False))
    pinfo['order'] = order
    pinfo['thr_class'] = thr_class
    pinfo['thr_L'] = thr_L
    pinfo['tmode'] = tmode
    pinfo['tpreempt'] = tpreempt
    pinfo['table'] = tabl is not None
    pinfo['ld'] = order != PollingOrder.CYCLIC
    polledlist = [q for q in range(R) if polled[q]]
    if pinfo['table'] and pinfo['ld']:
        raise LineInputError('A polling table cannot be combined with a load-dependent polling order.',
                             error_id='LINE:input:Model')
    if pinfo['table']:
        if any((t < 0 or t >= R or not polled[t]) for t in tabl):
            raise LineInputError('The polling table of station %d lists a class that is not served there.' % ist,
                                 error_id='LINE:input:Model')
        if any(q not in tabl for q in polledlist):
            raise LineInputError('The polling table of station %d must list every class served there at least once.' % ist,
                                 error_id='LINE:input:Model')
        ring = np.array(tabl, dtype=int)
    else:
        ring = np.arange(R, dtype=int)
    pinfo['ring'] = ring
    M = int(ring.size)
    pinfo['M'] = M
    pinfo['repeats'] = bool(pinfo['table'] and len(set(ring.tolist())) < M)
    if order == PollingOrder.THRESHOLD and (thr_class < 0 or thr_class >= R or not polled[thr_class]):
        raise LineInputError('The THRESHOLD polling order of station %d names a class that is not served there.' % ist,
                             error_id='LINE:input:Model')

    def _class_leg(c):
        # Switchover declared with set_switchover for the buffer of class c,
        # i.e. the leg the server pays when it LEAVES that buffer.
        pc = _cls_param(c)
        if pc is None:
            return None
        sw = pc.get('switchoverTime', None)
        if not sw:
            return None
        # polling stores the per-buffer distribution under key 0
        return sw.get(0, None) if isinstance(sw, dict) else None

    # Switchover legs. In the cyclic order and with a table the legs are indexed
    # by the DESTINATION position (the leg into p is the leg out of its
    # predecessor, the set_switchover convention, also Takagi's r_i in the exact
    # formulas of api/polling), which lets SWITCHING(p) name its law by pos
    # alone. Under a load-dependent order the destination is chosen at run time,
    # so the legs are indexed by the SOURCE buffer and the law in use is src.
    L = R if pinfo['ld'] else M
    pinfo['has_sw'] = np.zeros(L, dtype=bool)
    pinfo['ksw'] = np.zeros(L, dtype=int)
    pinfo['sw_d0'] = [None] * L
    pinfo['sw_d1'] = [None] * L
    pinfo['sw_pie'] = [None] * L
    pinfo['nonph'] = np.zeros(L, dtype=bool)
    for l in range(L):
        if pinfo['ld']:
            if not polled[l]:
                continue
            dist = _class_leg(l)
        elif pinfo['table']:
            pr = (l - 1) % M  # the position the server leaves
            dist = None
            if tabsw is not None and len(tabsw) > pr and tabsw[pr] is not None:
                dist = tabsw[pr]
            else:
                dist = _class_leg(int(ring[pr]))
        else:
            if not polled[l]:
                continue
            jj = polledlist.index(l)
            dist = _class_leg(polledlist[(jj - 1) % len(polledlist)])
        if dist is None or bool(dist.isImmediate()):
            continue  # zero-time switchover: folded, never a state
        if not isinstance(dist, Markovian):
            # A Det, Uniform, Gamma, ... leg has no PH the controller could walk.
            # It still occupies the SWITCHING mode, so it is sized as one
            # placeholder phase, which keeps the model buildable for the solvers
            # that read the law itself (MVA's station-time formulas, LDES, JMT).
            # A state-space walker refuses it through polling_require_ph.
            pinfo['has_sw'][l] = True
            pinfo['ksw'][l] = 1
            pinfo['sw_pie'][l] = np.ones(1)
            pinfo['nonph'][l] = True
            continue
        D0, D1, pie_l = _ph_of(dist, map_pie)
        pinfo['has_sw'][l] = True
        pinfo['ksw'][l] = D0.shape[0]
        pinfo['sw_d0'][l] = D0
        pinfo['sw_d1'][l] = D1
        pinfo['sw_pie'][l] = pie_l

    # Visit timers, one law per polled class.
    pinfo['tK'] = np.zeros(R, dtype=int)
    pinfo['tD0'] = [None] * R
    pinfo['tD1'] = [None] * R
    pinfo['tpie'] = [None] * R
    pinfo['tnonph'] = np.zeros(R, dtype=bool)
    if tmode != PollingTimer.NONE:
        for r in polledlist:
            pc = _cls_param(r)
            tdist = pc.get('pollingTimer', None) if pc is not None else None
            if tdist is None:
                raise LineInputError('Polling station %d declares a visit timer without a law for class %d.' % (ist, r),
                                     error_id='LINE:input:Model')
            if not isinstance(tdist, Markovian):
                pinfo['tK'][r] = 1
                pinfo['tpie'][r] = np.ones(1)
                pinfo['tnonph'][r] = True
                continue
            D0, D1, pie_r = _ph_of(tdist, map_pie)
            pinfo['tK'][r] = D0.shape[0]
            pinfo['tD0'][r] = D0
            pinfo['tD1'][r] = D1
            pinfo['tpie'][r] = pie_r
        if tmode == PollingTimer.GLOBAL:
            if pinfo['ld']:
                raise LineInputError('A GLOBAL (timed-token) polling timer needs a fixed visit order; it cannot '
                                     'be combined with a load-dependent polling order.',
                                     error_id='LINE:input:Model')
            if not np.any(pinfo['has_sw']):
                raise LineInputError('A GLOBAL (timed-token) polling timer needs at least one timed switchover: '
                                     'with zero walk times the token would rotate in zero time.',
                                     error_id='LINE:input:Model')

    # Class whose SWITCH event drives the controller clocks: the switchover legs
    # into that class, its visit timer and its rotation timer.
    swclass = np.zeros(R, dtype=bool)
    for r in polledlist:
        if pinfo['ld']:
            swclass[r] = bool(np.any(pinfo['has_sw']))
        else:
            swclass[r] = bool(np.any(pinfo['has_sw'][ring == r]))
        if tmode != PollingTimer.NONE:
            swclass[r] = True
    pinfo['swclass'] = swclass

    # Position held while serving a class when pos is not materialized, and the
    # canonical position of an unobservable park.
    pos_of = -np.ones(R, dtype=int)
    for r in polledlist:
        pos_of[r] = int(np.where(ring == r)[0][0])
    pinfo['pos_of'] = pos_of
    pinfo['canon_pos'] = int(pos_of[polledlist[0]])

    # Law of a load-dependent switchover when src is not materialized (src is
    # stored 1-based, 0 meaning none).
    pinfo['src_default'] = 0
    timedsrc = [int(l) for l in np.where(pinfo['has_sw'])[0]]
    distinct = 0
    if pinfo['ld'] and timedsrc:
        t0 = timedsrc[0]
        pinfo['src_default'] = t0 + 1
        distinct = 1
        for l in timedsrc[1:]:
            if (pinfo['nonph'][l] or pinfo['nonph'][t0]
                    or not np.array_equal(pinfo['sw_d0'][l], pinfo['sw_d0'][t0])
                    or not np.array_equal(pinfo['sw_d1'][l], pinfo['sw_d1'][t0])):
                distinct = 2
                break
    pinfo['ext'] = bool(pinfo['table'] or pinfo['ld'] or tmode != PollingTimer.NONE)

    # Column widths. pos and swk exist only to encode SWITCHING(p); with no
    # non-immediate switchover the server is either serving (pos = class in
    # service) or parked (pos unobservable), so neither column carries
    # information. ctr exists for every discipline that bounds a visit. A table
    # that repeats a class needs pos even then.
    any_sw = bool(np.any(pinfo['has_sw']))
    pinfo['wpos'] = 1 if (any_sw or pinfo['repeats']) else 0
    pinfo['wswk'] = 1 if any_sw else 0
    pinfo['wctr'] = 0 if pinfo['ptype'] == PollingType.EXHAUSTIVE else 1
    pinfo['wsrc'] = 1 if distinct > 1 else 0
    pinfo['wtht'] = 1 if tmode != PollingTimer.NONE else 0
    pinfo['wtrt'] = np.array([1 if (tmode == PollingTimer.GLOBAL and polled[r]) else 0
                              for r in range(R)], dtype=int)
    pinfo['width'] = (pinfo['wpos'] + pinfo['wswk'] + pinfo['wctr'] + pinfo['wsrc']
                      + pinfo['wtht'] + int(np.sum(pinfo['wtrt'])))
    pinfo['keep'] = np.array([pinfo['wpos'], pinfo['wswk'], pinfo['wctr'], pinfo['wsrc'],
                              pinfo['wtht']] + list(pinfo['wtrt']), dtype=bool)

    cache[ind] = pinfo
    return pinfo


def polling_require_ph(pinfo):
    """Refuse a polling station whose switchover legs are not all phase-type.

    Called by the state-space walkers (CTMC through after_event_station, the SSA
    NRM engine) before they read sw_d0/sw_d1: a non-Markovian leg is sized in
    polling_info as one placeholder phase and has no matrices to walk."""
    if pinfo is not None and bool(np.any(pinfo.get('nonph', False))):
        raise LineUnsupportedError('Polling switchover distributions must be phase-type or Markovian.',
                                   error_id='LINE:unsupported:NonExponential')
    if pinfo is not None and bool(np.any(pinfo.get('tnonph', False))):
        raise LineUnsupportedError('Polling visit timers must be phase-type or Markovian in a state-space solver; '
                                   'approximate a deterministic timer by an Erlang (e.g. '
                                   'Erlang.fit_mean_and_order(T, 10)), or use LDES.',
                                   error_id='LINE:unsupported:NonExponential')


def polling_width(sn, ind):
    """Number of local-variable columns the polling controller occupies at node
    ind; 0 when the node is not a polling station."""
    pinfo = polling_info(sn, ind)
    return 0 if pinfo is None else int(pinfo['width'])


def polling_budget(pinfo, nbufq):
    """Initial value of the ctr column of a visit that starts at a buffer holding
    nbufq waiting jobs. The service facility is empty when a visit starts, so
    nbufq is the whole class population at the station."""
    ptype = pinfo['ptype']
    if ptype == PollingType.EXHAUSTIVE:
        return 0  # unused: the visit ends when the buffer drains
    if ptype == PollingType.GATED:
        return int(nbufq)  # serve exactly the jobs found at the polling instant
    if ptype == PollingType.KLIMITED:
        return int(pinfo['pk'])  # serve at most K, fewer if the buffer drains first
    if ptype == PollingType.DECREMENTING:
        return int(nbufq) - 1  # serve until the population drops one below the level found
    if ptype == PollingType.GLIMITED:
        return min(int(pinfo['pk']), int(nbufq))  # serve at most K of the jobs found at the polling instant
    raise ValueError('Unsupported polling type: %s.' % str(ptype))


def polling_next(pinfo, pos, nbuf, R, arrived=False):
    """Resolve the tangible controller state a polling server reaches once it
    stops serving buffer pos. nbuf[r] is the number of class-r jobs waiting (the
    service facility is empty at this point).

    arrived selects where the cyclic walk starts. When False the server is
    LEAVING pos, so the walk starts at pos+1; when True the server has just
    ARRIVED at pos (a switchover into pos completed, or the server is parked at
    pos) and pos itself is examined first, without charging its switchover a
    second time.

    Returns (q, mode, budget):
      mode 1  start a visit to buffer q: q has work and is reached in zero time.
      mode 2  enter the switchover into buffer q: a strictly positive timer, so
              this is where the server dwells.
      mode 0  park at q: a full lap found no work and met no timed switchover,
              which can only happen when the station is empty and every
              switchover is immediate. q is canonical and unobservable.
    """
    polled = pinfo['polled']
    has_sw = pinfo['has_sw']

    if arrived and polled[pos] and nbuf[pos] > 0:
        # the switchover into pos has already been paid, so a visit starts here
        return pos, 1, polling_budget(pinfo, nbuf[pos])

    p = pos
    for _ in range(R):  # a full lap, so that the last buffer examined is pos itself
        p = (p + 1) % R
        if not polled[p]:
            continue
        if has_sw[p]:
            return p, 2, 0
        if nbuf[p] > 0:
            return p, 1, polling_budget(pinfo, nbuf[p])

    return pos, 0, 0


def polling_blocks(pinfo, srvclass, nbuf, R):
    """Every controller configuration compatible with a service facility holding
    a class-srvclass job (-1 when empty) and buffers holding nbuf, as full
    vectors [pos, swk, ctr, src, tht, trt_0..trt_{R-1}] (project them with
    polling_project). Returns an empty list when the combination is
    unoccupiable.

    SERVING(p): the server stands at a position of the class in service (every
    such table position when pos is materialized); the visit budget is free
    within the bounds its discipline can have left it in, tht in 1..T (0 too for
    a non-preemptive timer, the expired-awaiting-completion state).
    SWITCHING(q): the facility must be empty and q must cost time to reach;
    every phase of that switchover is reachable, and jobs may wait meanwhile,
    which is what makes a polling station non-work-conserving. Under a
    load-dependent order the destination is any polled buffer and src any
    buffer whose leg is timed. PARKED: facility and station empty and no
    switchover takes time (under a load-dependent order the server waits where
    it was whenever the station is empty); with work waiting and only immediate
    switchovers the server would have reached it in zero time, so an idle
    facility with a non-empty station is unoccupiable and yields no rows at all.
    That pruning matters even when no column is materialized: leaving those rows
    in would make the generator reducible. trt (GLOBAL timers): every phase of
    each rotation timer, expired (0) included, independently of the rest.
    """
    polled = pinfo['polled']
    W = 5 + R
    trips = []
    # rotation-timer configurations (one row of trt_0..trt_{R-1} each)
    T = [tuple([0] * R)]
    if pinfo['tmode'] == PollingTimer.GLOBAL:
        for r in range(R):
            if not polled[r]:
                continue
            Tn = []
            for t in T:
                for k in range(0, int(pinfo['tK'][r]) + 1):
                    tk = list(t)
                    tk[r] = k
                    Tn.append(tuple(tk))
            T = Tn

    def _add(head):
        for t in T:
            trips.append(tuple(head) + t)

    if srvclass >= 0:
        if not polled[srvclass]:
            return trips  # a buffer outside the cyclic order can hold no job
        ptype = pinfo['ptype']
        if ptype == PollingType.EXHAUSTIVE:
            ctrset = [0]
        elif ptype == PollingType.GATED:
            ctrset = range(1, int(nbuf[srvclass]) + 2)
        elif ptype == PollingType.KLIMITED:
            ctrset = range(1, int(pinfo['pk']) + 1)
        elif ptype == PollingType.GLIMITED:
            # as GATED, with the admitted count also capped at K
            ctrset = range(1, min(int(pinfo['pk']), int(nbuf[srvclass]) + 1) + 1)
        else:  # DECREMENTING
            ctrset = range(0, int(nbuf[srvclass]) + 1)
        if pinfo['tmode'] == PollingTimer.NONE:
            thtset = [0]
        elif pinfo['tpreempt']:
            thtset = range(1, int(pinfo['tK'][srvclass]) + 1)
        else:
            thtset = range(0, int(pinfo['tK'][srvclass]) + 1)
        if pinfo['wpos']:
            posset = [int(p) for p in np.where(pinfo['ring'] == srvclass)[0]]
        else:
            posset = [int(pinfo['pos_of'][srvclass])]
        for pos in posset:
            for ctr in ctrset:
                for tht in thtset:
                    _add((pos, 0, int(ctr), 0, int(tht)))
        return trips

    has_sw = pinfo['has_sw']
    if pinfo['ld']:
        timed = [int(i) for i in np.where(has_sw)[0]]
        srcset = timed if pinfo['wsrc'] else timed[:1]
        for i in srcset:
            for j in range(R):
                if not polled[j]:
                    continue
                if pinfo['wsrc'] and j == i:
                    continue  # a timed leg is never paid to stay put
                for swk in range(1, int(pinfo['ksw'][i]) + 1):
                    _add((j, swk, 0, i + 1, 0))
        if int(np.sum(nbuf)) == 0:
            if pinfo['wpos']:
                parkset = [int(p) for p in np.where(polled)[0]]
            else:
                parkset = [int(pinfo['canon_pos'])]
            for p in parkset:
                _add((p, 0, 0, 0, 0))
        return trips

    for q in np.where(has_sw)[0]:
        for swk in range(1, int(pinfo['ksw'][q]) + 1):
            _add((int(q), swk, 0, 0, 0))
    if not np.any(has_sw) and int(np.sum(nbuf)) == 0:
        if pinfo['wpos']:
            parkset = range(int(pinfo['M']))  # a table that repeats a class: the park position is observable
        else:
            parkset = [int(pinfo['canon_pos'])]  # parked, pos canonical
        for p in parkset:
            _add((int(p), 0, 0, 0, 0))
    return trips


def polling_project(pinfo, trips):
    """Project full controller vectors [pos, swk, ctr, src, tht, trt_*] (or
    legacy [pos, swk, ctr] triples) onto the columns polling_info materializes.
    The elided columns are reconstructible from the rest of the state (see
    polling_get_full), so keeping them would split each state into copies no
    observation can tell apart."""
    keep = pinfo['keep']
    arr = np.atleast_2d(np.asarray(trips, dtype=float))
    if arr.size == 0:
        return np.zeros((0, int(pinfo['width'])))
    if arr.shape[1] < keep.size:
        arr = np.hstack([arr, np.zeros((arr.shape[0], keep.size - arr.shape[1]))])
    return arr[:, keep]


def _base(pinfo, nvar_cols):
    """First column of the polling block within a space_var row of nvar_cols
    columns. The block trails every other local variable, so it is located by
    counting back from the end."""
    return int(nvar_cols) - int(pinfo['width'])


def polling_get(pinfo, space_var_row, srvclass):
    """Read the polling controller out of the local-variable columns of a single
    state row. srvclass is the class in the service facility, -1 when empty.

    Columns that polling_info elides are reconstructed here, so callers always
    see a complete controller: pos falls back to the class in service (or the
    canonical first polled buffer when parked), swk to 0 (no switchover takes
    time), ctr to 0 (EXHAUSTIVE bounds a visit by the buffer draining).
    """
    row = np.ravel(np.asarray(space_var_row, dtype=float))
    b = _base(pinfo, row.size)
    c = b
    if pinfo['wpos']:
        pos = int(round(row[c]))
        c += 1
    elif srvclass >= 0:
        pos = int(pinfo['pos_of'][srvclass])
    else:
        pos = int(pinfo['canon_pos'])
    if pinfo['wswk']:
        swk = int(round(row[c]))
        c += 1
    else:
        swk = 0
    if pinfo['wctr']:
        ctr = int(round(row[c]))
    else:
        ctr = 0
    return pos, swk, ctr


def polling_set(pinfo, space_var_row, pos, swk, ctr):
    """Write the polling controller into the local-variable columns of a state
    row, returning a new row. Columns polling_info elides are dropped."""
    row = np.ravel(np.asarray(space_var_row, dtype=float)).copy()
    b = _base(pinfo, row.size)
    c = b
    if pinfo['wpos']:
        row[c] = pos
        c += 1
    if pinfo['wswk']:
        row[c] = swk
        c += 1
    if pinfo['wctr']:
        row[c] = ctr
    return row


def polling_get_full(pinfo, space_var_row, srvclass):
    """Read the full controller vector [pos, swk, ctr, src, tht, trt_0..] out of
    a state row (srvclass -1 when the facility is empty). Elided columns are
    reconstructed as in polling_get: src as the one law shared by every timed
    load-dependent leg while switching, the rest as 0."""
    R = int(pinfo['polled'].size)
    c = np.zeros(5 + R, dtype=int)
    c[0], c[1], c[2] = polling_get(pinfo, space_var_row, srvclass)
    row = np.ravel(np.asarray(space_var_row, dtype=float))
    col = _base(pinfo, row.size) + pinfo['wpos'] + pinfo['wswk'] + pinfo['wctr']
    if pinfo['wsrc']:
        c[3] = int(round(row[col]))
        col += 1
    elif c[1] > 0:
        c[3] = int(pinfo['src_default'])
    if pinfo['wtht']:
        c[4] = int(round(row[col]))
        col += 1
    for r in range(R):
        if pinfo['wtrt'][r]:
            c[5 + r] = int(round(row[col]))
            col += 1
    return c


def polling_set_full(pinfo, space_var_row, c):
    """Write the full controller vector c into a state row, returning a new row;
    the columns polling_info elides are dropped."""
    row = polling_set(pinfo, space_var_row, c[0], c[1], c[2])
    col = _base(pinfo, row.size) + pinfo['wpos'] + pinfo['wswk'] + pinfo['wctr']
    if pinfo['wsrc']:
        row[col] = c[3]
        col += 1
    if pinfo['wtht']:
        row[col] = c[4]
        col += 1
    for r in range(int(pinfo['polled'].size)):
        if pinfo['wtrt'][r]:
            row[col] = c[5 + r]
            col += 1
    return row


def polling_choose(pinfo, i, nbuf):
    """Next buffer of a load-dependent polling order (Haverkort section 16.2.4),
    decided when the server stops serving buffer i with buffers nbuf (facility
    empty). Returns -1 when no polled buffer holds work.

      SKIPEMPTY  the first non-empty buffer in cyclic order after i, i last.
      LQF        the longest queue; ties go to the first in cyclic order after
                 i, i itself last.
      THRESHOLD  the priority class when its buffer holds more than L jobs, and
                 otherwise SKIPEMPTY (Lee and Sengupta's threshold policy).
    """
    polled = pinfo['polled']
    R = int(polled.size)
    order = pinfo['order']

    def _skip_empty():
        p = i
        for _ in range(R):
            p = (p + 1) % R
            if polled[p] and nbuf[p] > 0:
                return p
        return -1

    if order == PollingOrder.THRESHOLD:
        if nbuf[pinfo['thr_class']] > pinfo['thr_L']:
            return int(pinfo['thr_class'])
        return _skip_empty()
    if order == PollingOrder.SKIPEMPTY:
        return _skip_empty()
    if order == PollingOrder.LQF:
        best = 0
        j = -1
        p = i
        for _ in range(R):
            p = (p + 1) % R
            if polled[p] and nbuf[p] > best:
                best = nbuf[p]
                j = p
        return j
    raise ValueError('polling_choose called for a cyclic polling order.')


def polling_advance(pinfo, c, nbuf, arrived):
    """Every tangible controller state a polling server can reach once it stops
    serving, generalizing polling_next to polling tables, load-dependent orders
    and visit timers. c is the full controller vector at the decision instant,
    pos being the position the server LEAVES (arrived False) or has just reached
    (arrived True). nbuf holds the buffers with the service facility empty.

    Returns a dict of parallel lists: C (full vectors), mode (1 visit pulling a
    class-q job, 2 switchover, 0 park), q (-1 unless mode 1) and prob (summing
    to one). A decision branches over the entry phases of a switchover, of a
    LOCAL timer, and under GLOBAL of the rotation timer restarted at every token
    arrival. Visit rules at a token arrival at position p of class r: no timer
    or LOCAL, visit when r has work; GLOBAL, visit when r has work and TRT_r has
    not expired, the visit being bounded by what TRT_r still has to run.
    """
    B = {'C': [], 'mode': [], 'q': [], 'prob': []}
    c = np.array(c, dtype=int).copy()
    # Neither a switchover, a park nor a fresh visit inherits the phase, the law
    # or the budget of what came before (a visit sets its own budget).
    c[1] = 0
    c[2] = 0
    c[3] = 0
    c[4] = 0

    def _row(ck, mode, q, prob):
        B['C'].append(np.array(ck, dtype=int))
        B['mode'].append(int(mode))
        B['q'].append(int(q))
        B['prob'].append(float(prob))

    def _visit(cv, p, r, prob):
        cv = cv.copy()
        cv[0] = p
        cv[1] = 0
        cv[3] = 0
        cv[2] = polling_budget(pinfo, nbuf[r])
        if pinfo['tmode'] == PollingTimer.LOCAL:
            tpie = pinfo['tpie'][r]
            for k in range(int(pinfo['tK'][r])):
                if tpie[k] > 0:
                    ck = cv.copy()
                    ck[4] = k + 1
                    _row(ck, 1, r, prob * tpie[k])
        else:
            _row(cv, 1, r, prob)

    if pinfo['ld']:
        i = int(c[0])
        if arrived and nbuf[i] > 0:
            _visit(c, i, i, 1.0)
            return B
        j = polling_choose(pinfo, i, nbuf)
        if j < 0:
            _row(c, 0, -1, 1.0)  # wait at the buffer just left
        elif j == i or not pinfo['has_sw'][i]:
            _visit(c, j, j, 1.0)
        else:
            swpie = pinfo['sw_pie'][i]
            for k in range(int(pinfo['ksw'][i])):
                if swpie[k] > 0:
                    ck = c.copy()
                    ck[0] = j
                    ck[1] = k + 1
                    ck[3] = i + 1
                    _row(ck, 2, -1, swpie[k])
        return B

    M = int(pinfo['M'])
    ring = pinfo['ring']
    polled = pinfo['polled']
    has_sw = pinfo['has_sw']

    def _arrive_at(cv, p, prob):
        # token arrival at position p: a visit (appended to B) or a pass,
        # returned as the vectors the walk continues from
        passes = []
        r = int(ring[p])
        if pinfo['tmode'] == PollingTimer.GLOBAL:
            trt = int(cv[5 + r])
            tpie = pinfo['tpie'][r]
            for k in range(int(pinfo['tK'][r])):
                if tpie[k] <= 0:
                    continue
                ck = cv.copy()
                ck[5 + r] = k + 1  # TRT_r restarts at every token arrival
                if trt > 0 and nbuf[r] > 0:
                    ck[0] = p
                    ck[2] = polling_budget(pinfo, nbuf[r])
                    ck[4] = trt
                    _row(ck, 1, r, prob * tpie[k])
                else:
                    passes.append((ck, prob * tpie[k]))
            return passes
        if nbuf[r] > 0:
            _visit(cv, p, r, prob)
        else:
            passes.append((cv, prob))
        return passes

    def _walk(cv, p, arr, steps_left, prob, startpos):
        # cyclic or table walk from position p; steps_left counts the positions
        # still to examine before the lap closes, so that the last one examined
        # is the start position itself, as in polling_next
        if arr:
            for cp, pp in _arrive_at(cv, p, prob):
                _walk(cp, p, False, steps_left, pp, startpos)
            return
        if steps_left == 0:
            ck = cv.copy()
            ck[0] = startpos
            _row(ck, 0, -1, prob)
            return
        p2 = (p + 1) % M
        if not polled[ring[p2]]:
            _walk(cv, p2, False, steps_left - 1, prob, startpos)
            return
        if has_sw[p2]:
            swpie = pinfo['sw_pie'][p2]
            for k in range(int(pinfo['ksw'][p2])):
                if swpie[k] > 0:
                    ck = cv.copy()
                    ck[0] = p2
                    ck[1] = k + 1
                    _row(ck, 2, -1, prob * swpie[k])
            return
        _walk(cv, p2, True, steps_left - 1, prob, startpos)

    _walk(c, int(c[0]), bool(arrived), M, 1.0, int(c[0]))
    return B


def polling_land_all(pinfo, B, space_buf, space_srv, space_var, K, Ks, pie, ist):
    """Materialize the state rows of the outcomes B of polling_advance, as
    polling_land does for polling_next. A visit (mode 1) pulls a waiting class-q
    job into service, split across the entry phases of its service; a
    switchover or a park moves no job. Returns (rows, probs, starts), starts
    holding the 0-based class that starts service on each row (-1 for none)."""
    from .after_event_station import _get_pie

    buf = np.ravel(np.asarray(space_buf, dtype=float))
    srv = np.ravel(np.asarray(space_srv, dtype=float))
    var = np.ravel(np.asarray(space_var, dtype=float))
    rows, probs, starts = [], [], []
    for b in range(len(B['mode'])):
        var_b = polling_set_full(pinfo, var, B['C'][b])
        if B['mode'][b] == 1:
            q = B['q'][b]
            buf_k = buf.copy()
            buf_k[q] -= 1
            pentry = _get_pie(pie, ist, q, K)
            for kentry in range(int(K[q])):
                if pentry[kentry] <= 0:
                    continue
                srv_k = srv.copy()
                srv_k[int(Ks[q]) + kentry] += 1
                rows.append(np.concatenate([buf_k, srv_k, var_b]))
                probs.append(B['prob'][b] * float(pentry[kentry]))
                starts.append(q)
        else:
            rows.append(np.concatenate([buf, srv, var_b]))
            probs.append(B['prob'][b])
            starts.append(-1)
    return rows, probs, starts


def polling_land(pinfo, q, mode, budget, space_buf, space_srv, space_var,
                 K, Ks, pie, ist, R):
    """Materialize the state rows a polling server lands in after polling_next
    resolved (q, mode, budget), with the probability of each. The three space_*
    inputs are single rows describing the station at the instant the decision is
    taken, i.e. with the completed job (if any) already removed from the server.

    probs splits a landing across the entry phases of a phase-type: which phase a
    service or a switchover starts in is a random choice, so one decision yields
    one row per entry phase. Callers fold probs into the transition rate rather
    than into outprob, since the branching happens when the active event fires.
    """
    from .after_event_station import _get_pie

    buf = np.ravel(np.asarray(space_buf, dtype=float))
    srv = np.ravel(np.asarray(space_srv, dtype=float))
    var = np.ravel(np.asarray(space_var, dtype=float))
    rows = []
    probs = []

    if mode == 1:
        # start or continue a visit at q: pull a waiting class-q job into service
        pentry = _get_pie(pie, ist, q, K)
        for kentry in range(int(K[q])):
            if pentry[kentry] <= 0:
                continue
            buf_k = buf.copy()
            buf_k[q] -= 1
            srv_k = srv.copy()
            srv_k[int(Ks[q]) + kentry] += 1
            var_k = polling_set(pinfo, var, q, 0, budget)
            rows.append(np.concatenate([buf_k, srv_k, var_k]))
            probs.append(float(pentry[kentry]))
    elif mode == 2:
        # enter the switchover into q: the facility stays empty while walking
        swpie = pinfo['sw_pie'][q]
        for kentry in range(int(pinfo['ksw'][q])):
            if swpie[kentry] <= 0:
                continue
            var_k = polling_set(pinfo, var, q, kentry + 1, 0)
            rows.append(np.concatenate([buf, srv, var_k]))
            probs.append(float(swpie[kentry]))
    else:
        # park: held until the next arrival, see polling_next
        var_k = polling_set(pinfo, var, q, 0, 0)
        rows.append(np.concatenate([buf, srv, var_k]))
        probs.append(1.0)

    return rows, probs


def _srvclass_of(srv_row, K, Ks, R):
    """Class occupying the single service facility of a polling station, -1 when
    it is empty."""
    srv = np.ravel(np.asarray(srv_row, dtype=float))
    for r in range(R):
        if float(np.sum(srv[int(Ks[r]):int(Ks[r]) + int(K[r])])) > 0:
            return r
    return -1


def polling_space(sn, ind, space, K, Ks):
    """Append the polling controller columns to the rows of space, which must
    hold the [buffer, server, other-local-variable] layout of a polling station.
    Rows are expanded into one row per controller configuration the discipline
    can occupy, and rows for which no configuration exists are dropped.

    Enumerating the controller per row rather than as a blind cartesian product
    is what keeps the state space tight and the chain irreducible: pos is pinned
    to the class in service, a switchover excludes a busy service facility, and a
    park excludes a non-empty station. A cartesian product would instead admit
    states such as "serving buffer 1 while a class-2 job occupies the server",
    which no transition can reach or leave consistently with the marginals.
    """
    pinfo = polling_info(sn, ind)
    space = np.atleast_2d(np.asarray(space, dtype=float))
    if pinfo is None or space.size == 0:
        return space

    R = int(sn.nclasses)
    sumK = int(np.sum(K))
    out = []
    for row in range(space.shape[0]):
        nbuf = space[row, :R]
        srv = space[row, R:R + sumK]
        srvclass = _srvclass_of(srv, K, Ks, R)
        blocks = polling_project(pinfo, polling_blocks(pinfo, srvclass, nbuf, R))
        for b in range(blocks.shape[0]):
            out.append(np.concatenate([space[row, :], blocks[b, :]]))
    if not out:
        return np.zeros((0, space.shape[1] + int(pinfo['width'])))
    return np.array(out, dtype=float)


def polling_init(sn, ind, nbuf, srvclass):
    """Canonical initial value of the polling controller columns for a station
    whose buffers hold nbuf and whose facility holds a class-srvclass job (-1
    when empty). Returns a 1-D array of pinfo['width'] entries (possibly empty).

    The row is always one polling_blocks also enumerates, so the initial state is
    a member of the generated state space.
    """
    pinfo = polling_info(sn, ind)
    if pinfo is None:
        return np.zeros(0)
    R = int(sn.nclasses)
    nbuf = np.ravel(np.asarray(nbuf, dtype=float))

    c = np.zeros(5 + R, dtype=int)
    if pinfo['tmode'] == PollingTimer.GLOBAL:
        # every rotation timer starts fresh, in its first entry phase
        for r in range(R):
            if pinfo['polled'][r]:
                c[5 + r] = int(np.where(pinfo['tpie'][r] > 0)[0][0]) + 1
    if srvclass >= 0:
        # A visit to srvclass is under way. Take it to have started with the
        # whole class present, which is the state reached by a server that has
        # just arrived at a buffer holding nbuf[srvclass]+1 jobs and pulled one
        # of them into service.
        c[0] = int(pinfo['pos_of'][srvclass])
        c[2] = polling_budget(pinfo, nbuf[srvclass] + 1)
        if pinfo['tmode'] != PollingTimer.NONE:
            c[4] = int(np.where(pinfo['tpie'][srvclass] > 0)[0][0]) + 1
    else:
        # The facility is empty: let the server walk from a canonical position
        # and settle wherever the discipline puts it. With work waiting this
        # cannot return a visit, because initialization always fills the single
        # server of a non-empty station, so only a switchover or a park is
        # reachable here.
        c[0] = 0
        if pinfo['ld']:
            c[0] = int(pinfo['canon_pos'])  # a load-dependent server waits at a polled buffer
        Bi = polling_advance(pinfo, c, nbuf, True)
        c = Bi['C'][0]

    return np.ravel(polling_project(pinfo, [c]))
