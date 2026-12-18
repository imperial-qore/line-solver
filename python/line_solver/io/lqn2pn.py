"""
LQN2PN: LayeredNetwork to Petri net (GSPN) translator.

Python port of ``matlab/src/io/LQN2PN.m``; the two must stay in step. See
``_kb/06-solver-catalog.md`` (LQN2PN) for the construction and its caveats.
"""

import warnings

import numpy as np

from line_solver.api.io.errors import LineUnsupportedError, LineInputError

FINE_TOL = 1e-8
MAXCALLSTAGES = 20
MAXREPLINSTANCES = 128
ID_POST_AND = 12
ID_PRE_AND = 2
# Renewal phase-type laws a PS processor expands into one place per phase.
PS_PHASE_TYPES = ('Exp', 'Erlang', 'HyperExp', 'PH', 'APH', 'Coxian', 'Cox2')
CALL_SYNC, CALL_ASYNC, CALL_FWD = 1, 2, 3


def _unsupported(msg, kind):
    return LineUnsupportedError("LQN2PN: " + msg, error_id='LINE:unsupported:%s' % kind)


def LQN2PN(lqn, replication='auto', return_map=False):
    """
    Convert a LayeredNetwork into a Petri net (a Network of Place and Transition
    nodes, i.e. a generalised stochastic Petri net) that keeps every layer of the
    model at once, so it can be solved without SolverLN's layer decomposition.

    Construction:

    - Every request travels as a token. A reference task replica is a closed
      class whose population is the task multiplicity, waiting in the place
      ``<T>_think`` and leaving it through a timed, infinite-server transition
      with the think-time law. An entry with an open arrival process is an open
      class fed by a Source and absorbed by a Sink at the reply.
    - A finite thread pool (a non-reference task of finite multiplicity) is a
      closed class of thread tokens held in ``<T>_free``. An immediate mode
      ``<E>_acq`` takes one together with the request and parks it in
      ``<T>_busy``; the reply returns it.
    - An FCFS or SIRO processor is a closed class of processor tokens in
      ``<P>_free``. An immediate ``<A>_get`` mode takes one and the timed,
      infinite-server ``<A>_run`` mode, with the host-demand law, returns it. A
      PS processor has no tokens: its run modes are infinite-server with the
      marking-dependent rate ``g = min(1, c/n)``, n the jobs at the processor.
      A phase-type demand (alpha, S) on a PS processor is expanded into one
      place ``<A>_ph<k>`` per phase, entered by alpha through ``<A>_start`` and
      left through exponential modes ``<A>_run<k>`` with rates S(k,j) and the
      exit rates, all scaled by g, which is exact PS with phase-type service.
      Under FCFS, SIRO and INF the run mode carries the demand law itself, of
      any family. An infinite-server processor is the timed run mode alone.
    - An activity is its host demand, then its think time (thread kept,
      processor released), then its call stages. Sequence and OR precedences are
      place merges and weighted immediate modes, an AND-fork is one immediate
      mode putting a token on every branch, an AND-join one immediate mode taking
      one token from every branch.
    - A synchronous call moves the caller's token into the callee, whose
      subgraph is copied per call site as in LQN2QN, so that the reply returns
      the token to the right continuation. Its mean is unrolled into floor(m)
      stages plus one Bernoulli stage.
    - An asynchronous call mints a token of a class of its own (population 0)
      that walks the callee copy and is destroyed at its reply, while the caller
      goes on: a true concurrent send.
    - Forwarding hands the request, with its continuation, to the target entry
      and releases the forwarder's thread.
    - Phase 2: at the reply the request returns to the caller and the task's
      thread token itself walks the phase-2 activities back to ``<T>_free``; a
      task without a thread pool mints a token for it instead.
    - Replication is materialised (one set of places and classes per replica,
      with the fan-out block rule of LQN2QN) or pooled (r times the tokens).

    Documented semantics: a contended thread pool or FCFS processor serves the
    waiting requests in random order, which is exact where one call path queues
    there; tokens are uncoloured within a class, so an AND-join in a task with
    several threads may pair branches of different requests.

    Refused by name: cache tasks, setup and function tasks, an AND-join quorum
    below its branch count, scheduling other than FCFS, SIRO, PS and INF
    (reference tasks aside), admission constraints, load and class dependence,
    server pools, and a host demand on a PS processor that is not a renewal
    phase-type law (``PSNonPhaseType``: MAP, ME, RAP, Det, Uniform, Gamma, ...).

    Args:
        lqn: LayeredNetwork to convert.
        replication: ``'auto'``, ``'materialize'`` or ``'pool'``, as in LQN2QN.
        return_map: also return the result map.

    Returns:
        Network, or (Network, map) when ``return_map`` is True. The map is a
        dict with keys ``processors``, ``tasks``, ``entries`` and ``activities``
        naming the places and classes to read each LQN element from: a
        processor's utilisation is ``QLen(busy)/mult`` (FCFS, SIRO) or the sum
        of ``QLen`` over its run places divided by ``mult`` (PS, INF), a task's
        busy threads are ``mult - QLen(free)``, and the throughput of an entry
        or an activity is the sum of ``Tput`` over its (place, class) copies.
    """
    from line_solver.lang.network import Network
    from line_solver.lang.nodes import Place, Transition, Source, Sink, TimingStrategy
    from line_solver.lang.classes import ClosedClass, OpenClass
    from line_solver.distributions.base import Distribution
    from line_solver.distributions.continuous import Exp, Immediate
    from line_solver.constants import SchedStrategy, GlobalConstants

    if replication not in ('auto', 'materialize', 'pool'):
        raise LineInputError("LQN2PN: replication must be 'auto', 'materialize' or 'pool'.",
                             error_id='LINE:input:Argument')

    lsn = lqn.getStruct()
    names = lsn.names

    def sched_of(idx):
        s = lsn.sched.get(idx, SchedStrategy.FCFS)
        if isinstance(s, SchedStrategy):
            return s
        return SchedStrategy(int(s)) if not isinstance(s, str) else SchedStrategy[s]

    def mult_of(idx):
        return float(lsn.mult[0, idx])

    def nonempty(d):
        return d is not None and len(d) > 0

    # ------------------------------------------------------------- refusals
    tasks_obj = list(getattr(lqn, 'tasks', []) or [])
    for t in range(lsn.ntasks):
        tidx = lsn.tshift + t
        if lsn.iscache is not None and lsn.iscache[tidx, 0] != 0:
            raise _unsupported("cache task %s has no Petri net image." % names[tidx], 'CacheTask')
        hs = getattr(lsn, 'hassetup', None)
        kind = type(tasks_obj[t]).__name__ if t < len(tasks_obj) else ''
        if kind in ('SetupTask', 'FunctionTask') or (
                hs is not None and np.asarray(hs).size > tidx and np.asarray(hs).ravel()[tidx] != 0):
            raise _unsupported("setup or function task %s is not represented." % names[tidx], 'SetupTask')
    if nonempty(getattr(lsn, 'lincon', None)):
        raise _unsupported("admission constraints are not represented.", 'AdmissionConstraint')
    for fld in ('lldscaling', 'cdscaling', 'jdscaling'):
        if nonempty(getattr(lsn, fld, None)):
            raise _unsupported("load, class or joint dependence is not represented.", 'LoadDependence')
    if nonempty(getattr(lsn, 'pools', None)):
        raise _unsupported("heterogeneous server pools are not represented.", 'ServerPools')
    for h in range(lsn.nhosts):
        s = sched_of(h)
        if s not in (SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.PS, SchedStrategy.INF):
            raise _unsupported("processor %s has scheduling %s; only FCFS, SIRO, PS and INF are "
                               "represented." % (names[h], s.name), 'SchedStrategy')
    for t in range(lsn.ntasks):
        tidx = lsn.tshift + t
        s = sched_of(tidx)
        if s not in (SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.PS, SchedStrategy.INF,
                     SchedStrategy.REF):
            raise _unsupported("task %s has scheduling %s; only FCFS, SIRO, PS, INF and REF are "
                               "represented." % (names[tidx], s.name), 'SchedStrategy')
    if lsn.actquorum is not None:
        for j in range(lsn.ashift, lsn.ashift + lsn.nacts):
            if j >= len(lsn.actquorum):
                continue
            q = int(lsn.actquorum[j])
            nb = _count_and_join_branches(lsn, j)
            if 1 <= q < nb:
                raise _unsupported("AND-join %s has quorum %d of %d branches." % (names[j], q, nb),
                                   'AndJoinQuorum')

    ref_task_indices = [lsn.tshift + t for t in range(lsn.ntasks) if lsn.isref[lsn.tshift + t, 0] == 1]
    arrival_map = getattr(lsn, 'arrival', None) or {}
    open_entries = []
    for e in range(lsn.eshift, lsn.eshift + lsn.nentries):
        arv = arrival_map.get(e)
        if arv is not None and arv.getMean() > FINE_TOL and arv.getMean() != float('inf'):
            open_entries.append(e)
    if not ref_task_indices and not open_entries:
        raise LineInputError("LQN2PN: the LQN has no reference task and no open arrival.",
                             error_id='LINE:input:Model')

    # ------------------------------------------------------------ helpers
    def demand_of(aidx):
        proc = getattr(lsn, 'hostdem_proc', {}) or {}
        if aidx in proc and proc[aidx] is not None:
            d = proc[aidx]
            return d if not isinstance(d, Immediate) and d.getMean() > FINE_TOL else None
        m = lsn.hostdem.get(aidx, 0.0)
        if m is None or m <= FINE_TOL:
            return None
        return Exp.fitMean(m)

    def _dist_or_none(t):
        if t is None:
            return None
        if isinstance(t, Distribution):
            return t if not isinstance(t, Immediate) and t.getMean() > FINE_TOL else None
        return Exp.fitMean(float(t)) if float(t) > FINE_TOL else None

    def think_of(tidx):
        return _dist_or_none((getattr(lsn, 'think', None) or {}).get(tidx))

    def act_think_of(aidx):
        return _dist_or_none((getattr(lsn, 'actthink', None) or {}).get(aidx))

    def call_mean(cidx):
        return float(lsn.callpair[cidx, 2]) if lsn.callpair.shape[1] > 2 else 1.0

    def call_stages(aidx):
        stages = []
        for cidx in lsn.callsof.get(aidx, []):
            ctype = int(lsn.calltype[cidx])
            if ctype not in (CALL_SYNC, CALL_ASYNC):
                continue
            m = call_mean(cidx)
            nfull = int(m + FINE_TOL)
            frac = m - nfull
            if nfull > MAXCALLSTAGES:
                warnings.warn("LQN2PN: call multiplicity %g truncated to %d stages." % (m, MAXCALLSTAGES))
                nfull, frac = MAXCALLSTAGES, 0.0
            target = int(lsn.callpair[cidx, 1])
            stages.extend([(target, 1.0, ctype == CALL_ASYNC)] * nfull)
            if frac > FINE_TOL:
                stages.append((target, frac, ctype == CALL_ASYNC))
        return stages

    def forwarding_of(eidx):
        fwd = []
        if lsn.calltype is None:
            return fwd
        for cidx in range(lsn.ncalls):
            if int(lsn.calltype[cidx]) != CALL_FWD or int(lsn.callpair[cidx, 0]) != eidx:
                continue
            p = min(max(call_mean(cidx), 0.0), 1.0)
            if p > FINE_TOL:
                fwd.append((int(lsn.callpair[cidx, 1]), p))
        return fwd

    def is_and_fork(succ):
        if len(succ) < 2 or lsn.actposttype is None:
            return False
        return all(int(lsn.actposttype[s]) == ID_POST_AND for s in succ)

    def is_and_join_pre(aidx):
        if lsn.actpretype is None:
            return False
        return 0 < aidx < len(lsn.actpretype) and int(lsn.actpretype[aidx]) == ID_PRE_AND

    # ---------------------------------------------------------- replication
    repl_raw = np.ones(lsn.nhosts + lsn.ntasks + 1, dtype=int)
    if getattr(lsn, 'repl', None) is not None:
        raw = np.asarray(lsn.repl).ravel()
        for i in range(min(len(raw), lsn.nhosts + lsn.ntasks)):
            repl_raw[i] = max(1, int(raw[i]))
    replicated = [i for i in range(lsn.nhosts + lsn.ntasks) if repl_raw[i] > 1]

    def fan_out_of(a_tidx, b_tidx, rb):
        if rb <= 1:
            return 1
        f = 0
        fanout = getattr(lsn, 'fanout', None)
        if fanout is not None and a_tidx < fanout.shape[0] and b_tidx < fanout.shape[1]:
            f = int(fanout[a_tidx, b_tidx])
        if f <= 0:
            ra = repl_raw[a_tidx]
            f = max(1, rb // ra) if rb > ra else 1
        return min(max(1, f), rb)

    def _instantiations():
        memo = {}

        def task_cost(tidx, stack):
            if tidx in stack:
                return 1
            if tidx in memo:
                return memo[tidx]
            deeper = stack | {tidx}
            total = 1
            for eidx in lsn.entriesof.get(tidx, []):
                targets = [int(lsn.callpair[c, 1]) for a in lsn.actsof.get(eidx, [])
                           for c in lsn.callsof.get(a, []) if int(lsn.calltype[c]) in (CALL_SYNC, CALL_ASYNC)]
                targets += [t for (t, _) in forwarding_of(eidx)]
                for target_eidx in targets:
                    b = int(lsn.parent[target_eidx, 0])
                    total += fan_out_of(tidx, b, repl_raw[b]) * task_cost(b, deeper)
            memo[tidx] = total
            return total

        return sum(repl_raw[t] * task_cost(t, frozenset())
                   for t in set(ref_task_indices) | set(int(lsn.parent[e, 0]) for e in open_entries))

    materialize = bool(replicated) and (
        replication == 'materialize' or (replication == 'auto' and _instantiations() <= MAXREPLINSTANCES))
    if replicated and not materialize:
        warnings.warn("LQN2PN: replication of %s is pooled: its replicas become r times the tokens "
                      "of one processor, thread pool or reference population." % names[replicated[0]])

    def nrep(idx):
        return repl_raw[idx] if materialize else 1

    def pool_factor(idx):
        return 1 if materialize else repl_raw[idx]

    def target_replicas(a_tidx, a_rep, b_tidx):
        rb = nrep(b_tidx)
        if rb <= 1:
            return (0,)
        f = fan_out_of(a_tidx, b_tidx, rb)
        return tuple((a_rep * f + k) % rb for k in range(f))

    def host_key(tidx, trep):
        hidx = int(lsn.parent[tidx, 0])
        return (hidx, trep % nrep(hidx))

    def suffixed(name, rep):
        return name if rep == 0 else "%s_r%d" % (name, rep + 1)

    used = {'node': {}, 'class': {}}

    def unique(base, space='node'):
        n = used[space].get(base, 0) + 1
        used[space][base] = n
        return base if n == 1 else "%s_d%d" % (base, n)

    # ---------------------------------------------------------- net records
    places = []          # [name, pinned]
    uf = []              # union-find parent

    def new_place(base, pinned=False):
        places.append([unique(base), pinned])
        uf.append(len(uf))
        return len(places) - 1

    def find(p):
        while uf[p] != p:
            uf[p] = uf[uf[p]]
            p = uf[p]
        return p

    def alias(a, b):
        """The two places are one position: keep the pinned (named resource) one,
        else the one created first."""
        ra, rb = find(a), find(b)
        if ra == rb:
            return
        if places[ra][1] and places[rb][1]:
            raise RuntimeError("LQN2PN: internal error, two resource places merged (%s, %s)."
                               % (places[ra][0], places[rb][0]))
        keep, drop = (ra, rb) if (places[ra][1] or (not places[rb][1] and ra < rb)) else (rb, ra)
        uf[drop] = keep

    classes = []         # dict(name, kind, pop, ref, arrival)

    def new_class(base, kind, pop=0, ref=None, arrival=None):
        classes.append({'name': unique(base, 'class'), 'kind': kind, 'pop': pop, 'ref': ref,
                        'arrival': arrival})
        return len(classes) - 1

    transitions = {}     # name -> list of mode dicts, insertion-ordered
    marking = {}         # (place, class) -> tokens

    def new_transition(base):
        tname = unique(base)
        transitions[tname] = []
        return tname

    def add_mode(tname, ins, outs, dist=None, weight=1.0, inh=(), ps=None):
        """dist None is an immediate mode; a timed mode is infinite-server."""
        transitions[tname].append({'name': '%s_%d' % (tname, len(transitions[tname]) + 1)
                                   if transitions[tname] else tname,
                                   'ins': list(ins), 'outs': list(outs), 'dist': dist,
                                   'weight': float(weight), 'inh': list(inh), 'ps': ps})

    def choice(tbase, src, tok, options):
        """Token tok at place src takes one of options, each (weight, outputs). A
        single certain option without side outputs is a place merge."""
        options = [(w, outs) for (w, outs) in options if w > FINE_TOL]
        if not options:
            return
        if len(options) == 1 and len(options[0][1]) == 1 and options[0][1][0][1] == tok \
                and options[0][1][0][0] != 'sink':
            alias(src, options[0][1][0][0])
            return
        tname = new_transition(tbase)
        for (w, outs) in options:
            add_mode(tname, [(src, tok, 1)], outs, weight=w)

    # --------------------------------------------------------- resources
    cpu = {}             # host key -> dict(cls, free, busy, mult)
    ps_pos = {}          # host key -> [(place, cls)]
    ps_modes = {}        # host key -> [(tname, mode index)]
    run_pos = {}         # host key -> [(place, cls)] for PS and INF
    thr = {}             # task key -> dict(cls, free, busy, mult)
    ph2cls = {}          # task key -> minted phase-2 class
    act_map = {}         # activity name -> [(place, cls)]
    entry_map = {}       # entry name -> [(place, cls)]

    def cpu_of(hkey):
        if hkey not in cpu:
            h, m = hkey
            c = int(mult_of(h)) * pool_factor(h)
            free = new_place(suffixed("%s_free" % names[h], m), True)
            busy = new_place(suffixed("%s_busy" % names[h], m), True)
            cls = new_class(suffixed("%s_cpu" % names[h], m), 'closed', c, free)
            marking[(free, cls)] = c
            cpu[hkey] = {'cls': cls, 'free': free, 'busy': busy, 'mult': c}
        return cpu[hkey]

    def has_pool(tidx):
        return (lsn.isref[tidx, 0] == 0 and mult_of(tidx) < 1e9
                and sched_of(tidx) != SchedStrategy.INF)

    def thr_of(tkey):
        if tkey not in thr:
            t, m = tkey
            c = int(mult_of(t)) * pool_factor(t)
            free = new_place(suffixed("%s_free" % names[t], m), True)
            busy = new_place(suffixed("%s_busy" % names[t], m), True)
            cls = new_class(suffixed("%s_thread" % names[t], m), 'closed', c, free)
            marking[(free, cls)] = c
            thr[tkey] = {'cls': cls, 'free': free, 'busy': busy, 'mult': c}
        return thr[tkey]

    def ph2_of(tkey, ref_place):
        if tkey not in ph2cls:
            ph2cls[tkey] = new_class(suffixed("%s_ph2" % names[tkey[0]], tkey[1]), 'closed', 0, ref_place)
        return ph2cls[tkey]

    def ps_phases(aidx, h, dist):
        """(alpha, S) of a phase-type host demand on PS processor h. A demand that is
        not a phase-type renewal law has no exact image in the net and is refused."""
        if type(dist).__name__ not in PS_PHASE_TYPES:
            raise _unsupported("activity %s has a %s host demand on PS processor %s; only phase-type "
                               "demands (%s) have an exact image in the net, fit one first (e.g. "
                               "APH.fitMeanAndSCV)." % (names[aidx], type(dist).__name__, names[h],
                                                        ', '.join(PS_PHASE_TYPES)), 'PSNonPhaseType')
        alpha = np.asarray(dist.getInitProb(), dtype=float).ravel()
        S = np.atleast_2d(np.asarray(dist.getD0(), dtype=float))
        return alpha, S

    def demand_seg(aidx, tidx, trep, tok, cur, nxt, dist):
        hkey = host_key(tidx, trep)
        h = hkey[0]
        s = sched_of(h)
        aname = suffixed(names[aidx], trep)
        if mult_of(h) >= 1e9 or s == SchedStrategy.INF:
            tname = new_transition("%s_run" % aname)
            add_mode(tname, [(cur, tok, 1)], [(nxt, tok, 1)], dist=dist)
            run_pos.setdefault(hkey, []).append((cur, tok))
        elif s == SchedStrategy.PS:
            alpha, S = ps_phases(aidx, h, dist)
            ps_modes.setdefault(hkey, [])
            if len(alpha) == 1:
                # One phase: the run mode itself, scaled by min(1, c/n).
                tname = new_transition("%s_run" % aname)
                add_mode(tname, [(cur, tok, 1)], [(nxt, tok, 1)],
                         dist=dist if type(dist).__name__ == 'Exp' else Exp(-S[0, 0]), ps=hkey)
                ps_pos.setdefault(hkey, []).append((cur, tok))
                ps_modes[hkey].append(tname)
                run_pos.setdefault(hkey, []).append((cur, tok))
                return
            # Phase-type demand (alpha, S): one place per phase, entered by alpha
            # through immediate modes, and one exponential mode per phase move and
            # per exit, each scaled by min(1, c/n) with n counted over every phase
            # place of the processor. Each job's phase then advances at rate
            # S(j,k)*min(1,c/n), which is the PS queue with phase-type service.
            K = len(alpha)
            ph = [new_place("%s_ph%d" % (aname, k + 1)) for k in range(K)]
            ext = -S.sum(axis=1)
            opts = [(float(alpha[k]), [(ph[k], tok, 1)]) for k in range(K)]
            a0 = 1.0 - float(np.sum(alpha))
            if a0 > FINE_TOL:
                opts.append((a0, [(nxt, tok, 1)]))
            choice("%s_start" % aname, cur, tok, opts)
            for j in range(K):
                tname = new_transition("%s_run%d" % (aname, j + 1))
                for k in range(K):
                    if k != j and S[j, k] > FINE_TOL:
                        add_mode(tname, [(ph[j], tok, 1)], [(ph[k], tok, 1)], dist=Exp(S[j, k]), ps=hkey)
                if ext[j] > FINE_TOL:
                    add_mode(tname, [(ph[j], tok, 1)], [(nxt, tok, 1)], dist=Exp(ext[j]), ps=hkey)
                ps_modes[hkey].append(tname)
            for k in range(K):
                ps_pos.setdefault(hkey, []).append((ph[k], tok))
                run_pos.setdefault(hkey, []).append((ph[k], tok))
        else:
            r = cpu_of(hkey)
            srv = new_place("%s_srv" % aname)
            tg = new_transition("%s_get" % aname)
            add_mode(tg, [(cur, tok, 1), (r['free'], r['cls'], 1)],
                     [(srv, tok, 1), (r['busy'], r['cls'], 1)])
            tr = new_transition("%s_run" % aname)
            add_mode(tr, [(srv, tok, 1), (r['busy'], r['cls'], 1)],
                     [(nxt, tok, 1), (r['free'], r['cls'], 1)], dist=dist)

    entry_stack = []

    def expand_entry(eidx, trep, tok, ret):
        """Copy of the subgraph of entry eidx (replica trep of its task) walked by
        token class tok, which goes to ret at the reply: a place, 'sink', or None
        to destroy it. Returns the request place, or None if not expandable."""
        key = (eidx, trep)
        if key in entry_stack:
            warnings.warn("LQN2PN: recursive call cycle at entry %s truncated." % names[eidx])
            return None
        local_acts = lsn.actsof.get(eidx, [])
        bound = next((a for a in local_acts if lsn.graph[eidx, a] != 0), None)
        if bound is None:
            return None
        entry_stack.append(key)
        try:
            tidx = int(lsn.parent[eidx, 0])
            tkey = (tidx, trep)
            ename = suffixed(names[eidx], trep)
            req = new_place("%s_req" % ename)
            entry_map.setdefault(names[eidx] if trep == 0 else ename, []).append((req, tok))
            pool = thr_of(tkey) if has_pool(tidx) else None
            visited = {}
            joins = {}
            fork_stack = []
            fwd_cache = []

            def replies_here(aidx):
                if lsn.replygraph is None:
                    return False
                a = aidx - lsn.ashift
                e = eidx - lsn.eshift
                if a < 0 or a >= lsn.replygraph.shape[0] or e < 0 or e >= lsn.replygraph.shape[1]:
                    return False
                return lsn.replygraph[a, e] != 0

            def tok_of(phase, ref_place):
                if phase == 1:
                    return tok
                return pool['cls'] if pool is not None else ph2_of(tkey, ref_place)

            def ret_outs():
                if ret is None:
                    return []
                return [(ret, tok, 1)]

            def forwards():
                if not fwd_cache:
                    opts = []
                    for (target, p) in forwarding_of(eidx):
                        reps = target_replicas(tidx, trep, int(lsn.parent[target, 0]))
                        for m in reps:
                            r2 = expand_entry(target, m, tok, ret)
                            if r2 is not None:
                                opts.append((p / len(reps), r2))
                    fwd_cache.append(opts)
                return fwd_cache[0]

            def emit_reply(aname, x, d2):
                """Reply of the token at x. d2 is the phase-2 place, or None."""
                ins = [(x, tok, 1)]
                tail = []
                if pool is not None:
                    ins.append((pool['busy'], pool['cls'], 1))
                    tail.append((d2 if d2 is not None else pool['free'], pool['cls'], 1))
                elif d2 is not None:
                    tail.append((d2, ph2_of(tkey, d2), 1))
                fw = forwards()
                pf = sum(w for (w, _) in fw)
                own = [(max(0.0, 1.0 - pf), ret_outs() + tail)]
                own += [(w, [(r2, tok, 1)] + tail) for (w, r2) in fw]
                own = [(w, o) for (w, o) in own if w > FINE_TOL]
                if len(own) == 1 and len(ins) == 1 and ret is not None and ret != 'sink' and not tail:
                    alias(x, ret)
                    return
                tname = new_transition("%s_reply" % aname)
                for (w, outs) in own:
                    add_mode(tname, ins, outs, weight=w)

            def emit_end(aname, x, phase_tok):
                if pool is not None:
                    alias(x, pool['free'])
                else:
                    tname = new_transition("%s_end" % aname)
                    add_mode(tname, [(x, phase_tok, 1)], [])

            def body(aidx, t, cur, out):
                aname = suffixed(names[aidx], trep)
                segs = []
                d = demand_of(aidx)
                if d is not None:
                    segs.append(('demand', d))
                th = act_think_of(aidx)
                if th is not None:
                    segs.append(('think', th))
                for k, st in enumerate(call_stages(aidx)):
                    segs.append(('call', (k + 1,) + st))
                if not segs:
                    alias(cur, out)
                    return
                for i, (kind, arg) in enumerate(segs):
                    nxt = out if i == len(segs) - 1 else new_place("%s_s%d" % (aname, i + 1))
                    if kind == 'demand':
                        demand_seg(aidx, tidx, trep, t, cur, nxt, arg)
                    elif kind == 'think':
                        tname = new_transition("%s_think" % aname)
                        add_mode(tname, [(cur, t, 1)], [(nxt, t, 1)], dist=arg)
                    else:
                        k, target, prob, isasync = arg
                        reps = target_replicas(tidx, trep, int(lsn.parent[target, 0]))
                        opts = []
                        for m in reps:
                            if isasync:
                                acls = new_class("%s_async%d" % (aname, k), 'closed', 0, None)
                                r2 = expand_entry(target, m, acls, None)
                                if r2 is None:
                                    classes[acls]['ref'] = nxt
                                    continue
                                classes[acls]['ref'] = r2
                                opts.append((prob / len(reps), [(nxt, t, 1), (r2, acls, 1)]))
                            else:
                                r2 = expand_entry(target, m, t, nxt)
                                if r2 is None:
                                    continue
                                opts.append((prob / len(reps), [(r2, t, 1)]))
                        if not opts:
                            alias(cur, nxt)
                        else:
                            pin = 1.0 - sum(w for (w, _) in opts)
                            if pin > FINE_TOL:
                                opts.append((pin, [(nxt, t, 1)]))
                            choice("%s_call%d" % (aname, k), cur, t, opts)
                    cur = nxt

            def walk(aidx, phase, ref_place=None):
                k = (aidx, phase)
                if k in visited:
                    return visited[k]
                aname = suffixed(names[aidx], trep)
                in_p = new_place(aname)
                visited[k] = in_p
                t = tok_of(phase, in_p if ref_place is None else ref_place)
                act_map.setdefault(names[aidx] if trep == 0 else aname, []).append((in_p, t))
                out = new_place("%s_out" % aname)
                body(aidx, t, in_p, out)
                succ = [s for s in local_acts if lsn.graph[aidx, s] != 0]
                if phase == 1 and (replies_here(aidx) or not succ):
                    if fork_stack and not succ:
                        raise _unsupported("activity %s ends an AND-fork branch without an AND-join."
                                           % names[aidx], 'Structure')
                    if succ:
                        d2 = new_place("%s_ph2" % aname)
                        emit_reply(aname, out, d2)
                        dispatch(aidx, succ, d2, 2)
                    else:
                        emit_reply(aname, out, None)
                    return in_p
                if not succ:
                    if fork_stack:
                        raise _unsupported("activity %s ends an AND-fork branch without an AND-join."
                                           % names[aidx], 'Structure')
                    emit_end(aname, out, t)
                    return in_p
                dispatch(aidx, succ, out, phase)
                return in_p

            def dispatch(aidx, succ, d, phase):
                aname = suffixed(names[aidx], trep)
                t = tok_of(phase, d)
                if is_and_join_pre(aidx):
                    j = succ[0]
                    if not fork_stack:
                        warnings.warn("LQN2PN: AND-join at %s has no enclosing AND-fork; branches "
                                      "are serialised." % names[j])
                        alias(d, walk(j, phase))
                        return
                    rec = joins.get(j)
                    if rec is None:
                        rec = {'owner': fork_stack[-1], 'inputs': {}}
                        joins[j] = rec
                    elif rec['owner'] != fork_stack[-1]:
                        raise _unsupported("AND-join at %s merges branches of different AND-forks."
                                           % names[j], 'Structure')
                    if aidx not in rec['inputs']:
                        rec['inputs'][aidx] = (new_place("%s_join%d" % (suffixed(names[j], trep),
                                                                        len(rec['inputs']) + 1)),
                                               t, phase)
                    alias(d, rec['inputs'][aidx][0])
                    return
                if is_and_fork(succ):
                    fork_stack.append(aidx)
                    outs = [(walk(s, phase, d), t, 1) for s in succ]
                    fork_stack.pop()
                    tname = new_transition("%s_fork" % aname)
                    add_mode(tname, [(d, t, 1)], outs)
                    for j in [j for j, r in joins.items() if r['owner'] == aidx and 'done' not in r]:
                        finish_join(j)
                    return
                opts = [(float(lsn.graph[aidx, s]), s) for s in succ if lsn.graph[aidx, s] > 0]
                if len(opts) == 1:
                    alias(d, walk(opts[0][1], phase, d))
                    return
                tname = new_transition("%s_or" % aname)
                for (w, s) in opts:
                    add_mode(tname, [(d, t, 1)], [(walk(s, phase, d), t, 1)], weight=w)

            def finish_join(j):
                rec = joins[j]
                rec['done'] = True
                nb = _count_and_join_branches(lsn, j)
                if len(rec['inputs']) != nb:
                    raise _unsupported("AND-join at %s is reached by %d of its %d branches."
                                       % (names[j], len(rec['inputs']), nb), 'Structure')
                ins = [(p, c, 1) for (p, c, _) in rec['inputs'].values()]
                ph = [phs for (_, _, phs) in rec['inputs'].values()]
                if ph.count(2) > 1:
                    raise _unsupported("more than one branch of the AND-fork closed at %s replies."
                                       % names[j], 'Structure')
                phase = 2 if 2 in ph else 1
                ref = next(p for (p, _, phs) in rec['inputs'].values() if phs == phase)
                in_j = walk(j, phase, ref)
                tname = new_transition("%s_join" % suffixed(names[j], trep))
                add_mode(tname, ins, [(in_j, tok_of(phase, ref), 1)])

            start = walk(bound, 1)
            if pool is not None:
                tname = new_transition("%s_acq" % ename)
                add_mode(tname, [(req, tok, 1), (pool['free'], pool['cls'], 1)],
                         [(start, tok, 1), (pool['busy'], pool['cls'], 1)])
            else:
                alias(req, start)
            return req
        finally:
            entry_stack.pop()

    # ------------------------------------------------ reference tasks, open
    think_place = {}
    for ref_tidx in ref_task_indices:
        for rep in range(nrep(ref_tidx)):
            tname_ = suffixed(names[ref_tidx], rep)
            tp = new_place("%s_think" % tname_, True)
            pop = int(mult_of(ref_tidx)) * pool_factor(ref_tidx)
            cls = new_class(tname_, 'closed', pop, tp)
            marking[(tp, cls)] = pop
            think_place[(ref_tidx, rep)] = tp
            reqs = []
            for eidx in lsn.entriesof.get(ref_tidx, []):
                r = expand_entry(eidx, rep, cls, tp)
                if r is not None:
                    reqs.append(r)
            if not reqs:
                continue
            dist = think_of(ref_tidx)
            post = tp
            if dist is not None:
                post = new_place("%s_ready" % tname_)
                tt = new_transition("%s_thinking" % tname_)
                add_mode(tt, [(tp, cls, 1)], [(post, cls, 1)], dist=dist)
            if len(reqs) == 1:
                alias(post, reqs[0])
            else:
                tc = new_transition("%s_entry" % tname_)
                for r in reqs:
                    add_mode(tc, [(post, cls, 1)], [(r, cls, 1)], weight=1.0)

    open_src = []
    for eidx in open_entries:
        for rep in range(nrep(int(lsn.parent[eidx, 0]))):
            cls = new_class(suffixed("%s_arrival" % names[eidx], rep), 'open', arrival=arrival_map[eidx])
            r = expand_entry(eidx, rep, cls, 'sink')
            if r is None:
                warnings.warn("LQN2PN: open arrival entry %s has no bound activity; ignored." % names[eidx])
                continue
            classes[cls]['ref'] = r
            open_src.append((cls, r))

    # PS run modes read the jobs at every run place of their processor through
    # never-binding inhibitor arcs, so the rate function sees them in all codebases.
    # 1e9, not MaxInt: the JAR's Matrix.set(int) reads Integer.MAX_VALUE as +Inf, so a
    # MaxInt threshold is "no arc" there and the net reloaded from JSON loses its reads.
    big = 1000000000
    for tlist in transitions.values():
        for md in tlist:
            if md['ps'] is not None:
                own = (md['ins'][0][0], md['ins'][0][1])
                md['inh'] = [(p, c, big) for (p, c) in ps_pos[md['ps']]
                             if (find(p), c) != (find(own[0]), own[1])]

    # ------------------------------------------------------------- emission
    model = Network("%s-PN" % lqn.name)
    used_places = set()
    for tlist in transitions.values():
        for md in tlist:
            for (p, _, _) in md['ins'] + md['outs'] + md['inh']:
                if p != 'sink':
                    used_places.add(find(p))
    for c in classes:
        if c['ref'] is not None:
            used_places.add(find(c['ref']))
    for (p, _) in marking:
        used_places.add(find(p))
    needs_sink = any(p == 'sink' for tl in transitions.values() for md in tl for (p, _, _) in md['outs'])
    source = Source(model, 'Source') if open_src else None
    sink = Sink(model, 'Sink') if (needs_sink or open_src) else None
    pnode = {}
    for p in sorted(used_places):
        pnode[p] = Place(model, places[p][0])
    tnode = {name: Transition(model, name) for name in transitions if transitions[name]}

    def P(p):
        return sink if p == 'sink' else pnode[find(p)]

    cobj = []
    for c in classes:
        if c['kind'] == 'open':
            jc = OpenClass(model, c['name'], 0)
            source.set_arrival(jc, c['arrival'])
        else:
            jc = ClosedClass(model, c['name'], int(c['pop']), P(c['ref']), 0)
        cobj.append(jc)

    R = model.init_routing_matrix()
    for tname, tlist in transitions.items():
        if not tlist:
            continue
        tr = tnode[tname]
        for md in tlist:
            k = tr.add_mode(md['name'])
            if md['dist'] is None:
                tr.set_timing_strategy(k, TimingStrategy.IMMEDIATE)
                tr.set_firing_weights(k, md['weight'])
            else:
                tr.set_distribution(k, md['dist'])
                tr.set_number_of_servers(k, GlobalConstants.MaxInt)
            for (p, c, n) in md['ins']:
                tr.set_enabling_conditions(k, cobj[c], P(p), n)
                R.set(cobj[c], cobj[c], P(p), tr, 1.0)
            for (p, c, n) in md['outs']:
                tr.set_firing_outcome(k, cobj[c], P(p), n)
                R.set(cobj[c], cobj[c], tr, P(p), 1.0)
            for (p, c, n) in md['inh']:
                tr.set_inhibiting_conditions(k, cobj[c], P(p), n)
            md['k'] = k
    for (c, r) in open_src:
        R.set(cobj[c], cobj[c], source, P(r), 1.0)
    model.link(R)

    # Rate functions need node and class indices, fixed once the net is linked.
    for hkey, tnames in ps_modes.items():
        if hkey in cpu:
            continue
        h = hkey[0]
        cap = float(int(mult_of(h)) * pool_factor(h))
        cells = sorted(set((P(p).get_index0(), cobj[c].get_index0()) for (p, c) in ps_pos[hkey]))
        rows = np.array([i for (i, _) in cells], dtype=int)
        cols = np.array([j for (_, j) in cells], dtype=int)

        def g(mk, rows=rows, cols=cols, cap=cap):
            n = float(np.asarray(mk)[rows, cols].sum())
            return 1.0 if n <= cap else cap / n

        for tname in tnames:
            for md in transitions[tname]:
                tnode[tname].set_firing_rate_dependence(md['k'], g)

    nK = len(cobj)
    for p, node in pnode.items():
        st = [0] * nK
        for (q, c), v in marking.items():
            if find(q) == p:
                st[c] += int(v)
        node.set_state(st)

    if not return_map:
        return model

    def cells(lst):
        out = []
        for (p, c) in lst:
            item = (P(p).get_name(), cobj[c].get_name())
            if item not in out:
                out.append(item)
        return out

    pmap = {}
    for h in range(lsn.nhosts):
        for m in range(nrep(h)):
            hkey = (h, m)
            name = suffixed(names[h], m)
            if hkey in cpu:
                r = cpu[hkey]
                pmap[name] = {'sched': sched_of(h).name, 'mult': r['mult'],
                              'busy': [(P(r['busy']).get_name(), cobj[r['cls']].get_name())]}
            elif hkey in run_pos:
                mm = mult_of(h) * pool_factor(h)
                pmap[name] = {'sched': sched_of(h).name, 'mult': float('inf') if mm >= 1e9 else mm,
                              'run': cells(run_pos[hkey])}
    tmap = {}
    for tkey, r in thr.items():
        tmap[suffixed(names[tkey[0]], tkey[1])] = {
            'mult': r['mult'], 'free': (P(r['free']).get_name(), cobj[r['cls']].get_name()),
            'busy': (P(r['busy']).get_name(), cobj[r['cls']].get_name())}
    for (t, m), tp in think_place.items():
        tmap[suffixed(names[t], m)] = {'mult': int(mult_of(t)) * pool_factor(t),
                                       'think': (P(tp).get_name(), suffixed(names[t], m))}
    the_map = {'processors': pmap, 'tasks': tmap,
               'entries': {k: cells(v) for k, v in entry_map.items()},
               'activities': {k: cells(v) for k, v in act_map.items()}}
    return model, the_map


def _count_and_join_branches(lsn, join_aidx):
    """Branch tails feeding an AND-join, i.e. its PRE_AND predecessors."""
    if lsn.actpretype is None:
        return 0
    n = 0
    for p in range(lsn.graph.shape[0]):
        if p != join_aidx and lsn.graph[p, join_aidx] != 0 and \
                0 < p < len(lsn.actpretype) and int(lsn.actpretype[p]) == ID_PRE_AND:
            n += 1
    return n


lqn2pn = LQN2PN
