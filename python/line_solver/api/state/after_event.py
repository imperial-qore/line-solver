"""
Main afterEvent dispatch for CTMC state space generation.

This module provides the core event dispatch mechanism used by the
sync-action-based CTMC solver. Given a stateful node, an event type,
and a current state, it computes all possible successor states with
their rates and probabilities.

Port from JAR State.java:afterEvent/afterEventHashed.
"""

import numpy as np
from typing import Dict, Tuple, Optional
from ...constants import EventType, ProcessType
from ...lang.base import NodeType
from ...lang.base import SchedStrategy


def build_space_hash(sn) -> Dict[int, Dict[tuple, int]]:
    """
    Build hash maps for O(1) state lookup for each stateful node.

    Args:
        sn: NetworkStruct with sn.space populated

    Returns:
        Dict mapping stateful node index -> {state_tuple: row_index}
    """
    hash_maps = {}
    if not hasattr(sn, 'space') or sn.space is None:
        return hash_maps

    for isf in range(sn.nstateful):
        if isf in sn.space and sn.space[isf] is not None:
            space = np.atleast_2d(sn.space[isf])
            row_map = {}
            for row_idx in range(space.shape[0]):
                key = tuple(space[row_idx].astype(float))
                row_map[key] = row_idx
            hash_maps[isf] = row_map
    return hash_maps


def get_hash(sn, ind, outspace, hash_maps=None):
    """
    Find row indices of output states in the precomputed state space.

    Args:
        sn: NetworkStruct
        ind: Node index (0-based)
        outspace: Output state matrix, shape (n_rows, n_cols)
        hash_maps: Optional precomputed hash maps from build_space_hash()

    Returns:
        np.ndarray of shape (n_rows,) with hash indices, or -1 for not found
    """
    isf = int(sn.nodeToStateful[ind])
    outspace = np.atleast_2d(outspace)
    n_rows = outspace.shape[0]
    outhash = -1 * np.ones(n_rows, dtype=int)

    if hash_maps is not None and isf in hash_maps:
        row_map = hash_maps[isf]
        for i in range(n_rows):
            key = tuple(outspace[i].astype(float))
            if key in row_map:
                outhash[i] = row_map[key]
    else:
        # Fallback: linear search
        if isf in sn.space and sn.space[isf] is not None:
            space = np.atleast_2d(sn.space[isf])
            for i in range(n_rows):
                for j in range(space.shape[0]):
                    if np.array_equal(outspace[i], space[j]):
                        outhash[i] = j
                        break

    return outhash


def after_event_init(sn):
    """
    Precompute the loop-invariant setup of after_event.

    Hot callers (the SSA serial Gillespie loop re-evaluates every sync at
    every step) pass the returned ctx to after_event to skip the per-call
    derivation of ismkvmodclass and lldscaling; semantics are identical.

    Build ctx AFTER any caller-side refresh of sn (phase fields, capacity
    recompute) so it reflects the same sn passed to after_event.

    Port of MATLAB State.afterEventInit.
    """
    M = sn.nstations
    R = sn.nclasses
    ctx = {}

    lldscaling = sn.lldscaling if hasattr(sn, 'lldscaling') and sn.lldscaling is not None else None
    if lldscaling is None or (isinstance(lldscaling, np.ndarray) and lldscaling.size == 0):
        lldlimit = max(int(sn.nclosedjobs), 1) if hasattr(sn, 'nclosedjobs') else 1
        lldscaling = np.ones((M, lldlimit))
    else:
        lldlimit = lldscaling.shape[1] if isinstance(lldscaling, np.ndarray) and lldscaling.ndim >= 2 else 1
    ctx['lldscaling'] = lldscaling
    ctx['lldlimit'] = lldlimit

    ismkvmodclass_by_ist = {}
    if hasattr(sn, 'procid') and sn.procid is not None:
        map_val = int(ProcessType.MAP.value) if hasattr(ProcessType.MAP, 'value') else int(ProcessType.MAP)
        mmpp_val = int(ProcessType.MMPP2.value) if hasattr(ProcessType.MMPP2, 'value') else int(ProcessType.MMPP2)
        for ist in range(M):
            ismkvmodclass = np.zeros(R)
            for r in range(R):
                if isinstance(sn.procid, dict):
                    pt = sn.procid.get(ist, {}).get(r, None)
                else:
                    try:
                        pt = sn.procid[ist, r]
                    except (TypeError, KeyError, IndexError):
                        pt = None
                if pt is not None:
                    pt_val = int(pt.value) if hasattr(pt, 'value') else int(pt)
                    if pt_val in (map_val, mmpp_val):
                        ismkvmodclass[r] = 1
            ismkvmodclass_by_ist[ist] = ismkvmodclass
    else:
        for ist in range(M):
            ismkvmodclass_by_ist[ist] = np.zeros(R)
    ctx['ismkvmodclass'] = ismkvmodclass_by_ist
    return ctx


def _after_event_setup(sn, ind, inspace, event, job_class, is_simulation, ctx, no_promote):
    """after_event at a setup/delay-off station (see state/setup_delayoff.py)."""
    from .setup_delayoff import (setup_info, setup_arrival_variants, setup_departure_variants,
                                 setup_local_event)
    R = int(sn.nclasses)

    def inner(rows, ev, cls):
        sn._setup_inner = True
        try:
            return after_event(sn, ind, rows, ev, cls, is_simulation, ctx, no_promote)
        finally:
            sn._setup_inner = False

    if event in (EventType.SETUP, EventType.DELAYOFF):
        info = setup_info(sn, ind)
        ist = info['ist']
        K = np.asarray(sn.phasessz[ist], dtype=int)
        Ks = np.asarray(sn.phaseshift[ist], dtype=int)
        V = int(np.sum(sn.nvars[ind]))

        def promote(row):
            # the server that finished its setup takes the head-of-line job
            n = len(row)
            nbuf = n - int(np.sum(K)) - V
            buf = row[:nbuf]
            if nbuf <= 0 or not np.any(buf > 0):
                return [(row, 1.0, 0)]
            cls = int(buf[-1]) - 1
            pie_c = np.asarray(sn.pie[ist][cls], dtype=float).ravel()
            out = []
            for k in range(int(K[cls])):
                p = float(pie_c[k]) if k < pie_c.size else 0.0
                if p <= 0:
                    continue
                new = row.copy()
                new[1:nbuf] = buf[:-1]
                new[0] = 0
                new[nbuf + int(Ks[cls]) + k] += 1
                out.append((new, p, cls + 1))
            return out
        return setup_local_event(sn, ind, inspace, event, job_class, promote)

    outs, rates, probs, starts, preempts = [], [], [], [], []

    def collect(res, weight, post=None):
        o, rt, pr, st, pe = res
        o = np.atleast_2d(o)
        if o.size == 0:
            return
        rt = np.asarray(rt, dtype=float).ravel()
        pr = np.asarray(pr, dtype=float).ravel()
        st = np.atleast_2d(st)
        pe = np.atleast_2d(pe)
        for i in range(o.shape[0]):
            variants = [(o[i], 1.0)] if post is None else post(o[i])
            for row, p in variants:
                outs.append(row)
                # A DEPARTURE is the active half of its synchronization, and the
                # generator reads an active event's branching from its RATE only
                # (its outprob is not multiplied in), so the delay-off phase
                # split `p` is folded into the rate. Leaving it in outprob gave
                # every phase the full departure rate: a two-phase delay-off law
                # turned each departure into two (QLen 2.078 against 1.797).
                # The arrival weight stays a probability: an ARV is passive.
                rates.append((rt[i] if i < rt.size else rt[-1]) * p)
                probs.append(weight * (pr[i] if i < pr.size else 1.0))
                starts.append(st[i] if i < st.shape[0] else np.zeros(R))
                preempts.append(pe[i] if i < pe.shape[0] else np.zeros(R))

    for row in inspace:
        if event == EventType.ARV:
            for vrow, w in setup_arrival_variants(sn, ind, row, job_class):
                collect(inner(np.atleast_2d(vrow), event, job_class), w)
        else:  # DEP
            collect(inner(np.atleast_2d(row), event, job_class), 1.0,
                    lambda r: setup_departure_variants(sn, ind, r, job_class))
    if not outs:
        return _no_successor(R)
    return (np.array(outs), np.array(rates).reshape(-1, 1), np.array(probs).reshape(-1, 1),
            np.array(starts), np.array(preempts))


def after_event(sn, ind, inspace, event, job_class, is_simulation=False, ctx=None, no_promote=False):
    """
    Compute successor states after an event at a stateful node.

    Decomposes the state vector, dispatches to the appropriate handler
    based on node type, and returns possible output states with rates
    and probabilities.

    Port from JAR State.java:afterEvent().

    Args:
        sn: NetworkStruct
        ind: Node index (0-based)
        inspace: Input state row(s), shape (n_cols,) or (n_rows, n_cols)
        event: EventType
        job_class: Job class index (0-based)
        ctx: Optional loop-invariant context from after_event_init(sn)

    Returns:
        Tuple of (outspace, outrate, outprob):
        - outspace: np.ndarray of output state rows
        - outrate: np.ndarray of transition rates
        - outprob: np.ndarray of transition probabilities
    """
    inspace = np.atleast_2d(inspace).astype(float)
    M = sn.nstations
    R = sn.nclasses

    # Server setup and delay-off (Queue.set_delay_off): the block moves wrap
    # the ordinary FCFS events, and SETUP/DELAYOFF are the block's own clocks.
    _sinfo = getattr(sn, '_setup_info', None)
    if _sinfo and ind in _sinfo and event in (EventType.ARV, EventType.DEP,
                                              EventType.SETUP, EventType.DELAYOFF) \
            and not getattr(sn, '_setup_inner', False):
        return _after_event_setup(sn, ind, inspace, event, job_class, is_simulation, ctx, no_promote)

    # Retrial with a finite number of attempts: the attempt-level block moves
    # wrap the ordinary arrival and retry (state/retrial_attempts.py).
    _ainfo = getattr(sn, '_attempts_info', None)
    if _ainfo and ind in _ainfo and event in (EventType.ARV, EventType.RETRY) \
            and not getattr(sn, '_attempts_inner', False):
        from .retrial_attempts import after_event_attempts

        def _inner(rows, ev, cls):
            sn._attempts_inner = True
            try:
                return after_event(sn, ind, rows, ev, cls, is_simulation, ctx, no_promote)
            finally:
                sn._attempts_inner = False
        res = after_event_attempts(sn, ind, inspace, event, job_class, _inner)
        if np.atleast_2d(res[0]).size == 0:
            return _no_successor(R)
        return res

    # Server parallelism: a departure frees its job's servers without the
    # ordinary one-for-one promotion, which promote_fitting replaces.
    _pinfo = getattr(sn, '_parallel_info', None)
    if _pinfo and ind in _pinfo and event == EventType.DEP and not no_promote:
        from .server_parallelism import promote_fitting
        o, rt, pr, st, pe = after_event(sn, ind, inspace, event, job_class, is_simulation, ctx, True)
        o = np.atleast_2d(o)
        if o.size == 0:
            return _no_successor(R)
        rows, rates, probs, starts, preempts = [], [], [], [], []
        rt = np.ravel(rt); pr = np.ravel(pr); st = np.atleast_2d(st); pe = np.atleast_2d(pe)
        for i in range(o.shape[0]):
            for new, p, started in promote_fitting(sn, ind, o[i]):
                # active event: the promotion's phase split goes into the rate
                # (see _after_event_setup), the generator ignores an active outprob
                rows.append(new); rates.append(rt[min(i, rt.size - 1)] * p)
                probs.append(pr[i] if i < pr.size else 1.0)
                s_ = st[min(i, st.shape[0] - 1)].copy() if st.size else np.zeros(R)
                for h in started:
                    s_[h] = h + 1
                starts.append(s_); preempts.append(pe[min(i, pe.shape[0] - 1)] if pe.size else np.zeros(R))
        return (np.array(rows), np.array(rates).reshape(-1, 1), np.array(probs).reshape(-1, 1),
                np.array(starts), np.array(preempts))

    # Join synchronization stations on FJ-augmented structs carry a plain
    # per-class count state handled by a dedicated branch (they are stations,
    # but must bypass the buffer/phase slicing and after_event_station below)
    if getattr(sn, 'isfjaugmented', False) and sn.nodetype[ind] == NodeType.JOIN:
        from .after_event_join import after_event_join
        outspace, outrate, outprob = after_event_join(
            sn, ind, inspace, event, job_class, is_simulation)
        if outspace is None:
            return _no_successor(R)
        # a Join holds no server: nothing starts or is preempted there
        n = np.atleast_2d(outspace).shape[0]
        return outspace, outrate, outprob, np.zeros((n, R)), np.zeros((n, R))

    # Determine node type and decompose state
    if sn.isstation[ind]:
        ist = int(sn.nodeToStation[ind])
        # Matching (FCFM) stations keep an ordered word of (class, patience
        # phase) pairs and pair jobs off on arrival.
        if sn.sched[ist] == SchedStrategy.FCFM:
            Vp = int(np.sum(sn.nvars[ind])) if sn.nvars is not None else 0
            from .after_event_station_matching import after_event_station_matching
            return after_event_station_matching(sn, ind, ist, inspace, event, job_class,
                                                R, Vp, is_simulation)
        # Pass-and-swap / order-independent stations use a dedicated ordered-list
        # representation; handle them before the server/buffer split.
        if sn.sched[ist] == SchedStrategy.PAS:
            Vp = int(np.sum(sn.nvars[ind])) if sn.nvars is not None else 0
            from .after_event_station import after_event_station_pas
            outspace, outrate, outprob = after_event_station_pas(
                sn, ind, ist, inspace, event, job_class, R, Vp)
            # after_event returns FIVE values since the start/preempt tags were
            # added; the PAS handler still returns three, and a PAS station
            # tags nothing (its service is exponential and order-independent,
            # so no job starts or is preempted at a phase boundary). Padded
            # here, exactly as the Join branch above pads its own three.
            n = np.atleast_2d(outspace).shape[0]
            return outspace, outrate, outprob, np.zeros((n, R)), np.zeros((n, R))
        # Heterogeneous server pools, as rewritten for the CTMC by api.solvers.ctmc.pools.
        if event in (EventType.ARV, EventType.DEP, EventType.PHASE):
            from .after_event_station_pool import pool_of, after_event_station_pool
            if pool_of(sn, ind) is not None:
                Vp = int(np.sum(sn.nvars[ind])) if sn.nvars is not None else 0
                return after_event_station_pool(sn, ind, ist, inspace, event, job_class, Vp, is_simulation)
        K = np.array(sn.phasessz[ist], dtype=int)
        Ks = np.array(sn.phaseshift[ist], dtype=int)

        if K[job_class] == 0:
            return _no_successor(R)

        V = int(np.sum(sn.nvars[ind])) if sn.nvars is not None else 0
        sumK = int(np.sum(K))
        n_rows = inspace.shape[0]
        n_cols = inspace.shape[1]

        nt = sn.nodetype[ind]
        nt_val = int(nt.value) if hasattr(nt, 'value') else int(nt)
        place_val = int(NodeType.PLACE.value) if hasattr(NodeType.PLACE, 'value') else int(NodeType.PLACE)

        if nt_val == place_val:
            # Place node: [buffer(R) | server(sumK)]
            space_var = np.zeros((n_rows, 0))
            space_buf = inspace[:, :R]
            space_srv = inspace[:, R:R + sumK] if n_cols >= R + sumK else np.zeros((n_rows, sumK))
        else:
            # Regular station: [buf | srv | var]
            if V > 0:
                space_var = inspace[:, -V:]
            else:
                space_var = np.zeros((n_rows, 0))
            srv_start = n_cols - sumK - V
            srv_end = n_cols - V
            space_srv = inspace[:, srv_start:srv_end]
            buf_end = srv_start
            space_buf = inspace[:, :buf_end] if buf_end > 0 else np.zeros((n_rows, 0))

        hasOnlyExp = int(np.max(K)) == 1

        # Build parameter dicts (precomputed by after_event_init when ctx given)
        if ctx is not None:
            ismkvmodclass = ctx['ismkvmodclass'][ist]
            lldscaling = ctx['lldscaling']
            lldlimit = ctx['lldlimit']
        else:
            ismkvmodclass = np.zeros(R)
            if hasattr(sn, 'procid') and sn.procid is not None:
                map_val = int(ProcessType.MAP.value) if hasattr(ProcessType.MAP, 'value') else int(ProcessType.MAP)
                mmpp_val = int(ProcessType.MMPP2.value) if hasattr(ProcessType.MMPP2, 'value') else int(ProcessType.MMPP2)
                for r in range(R):
                    if isinstance(sn.procid, dict):
                        pt = sn.procid.get(ist, {}).get(r, None)
                    else:
                        try:
                            pt = sn.procid[ist, r]
                        except (TypeError, KeyError, IndexError):
                            pt = None
                    if pt is not None:
                        pt_val = int(pt.value) if hasattr(pt, 'value') else int(pt)
                        if pt_val in (map_val, mmpp_val):
                            ismkvmodclass[r] = 1

            lldscaling = sn.lldscaling if hasattr(sn, 'lldscaling') and sn.lldscaling is not None else None
            if lldscaling is None or (isinstance(lldscaling, np.ndarray) and lldscaling.size == 0):
                lldlimit = max(int(sn.nclosedjobs), 1) if hasattr(sn, 'nclosedjobs') else 1
                lldscaling = np.ones((M, lldlimit))
            else:
                lldlimit = lldscaling.shape[1] if isinstance(lldscaling, np.ndarray) and lldscaling.ndim >= 2 else 1

        cdscaling = sn.cdscaling if hasattr(sn, 'cdscaling') else None

        # Fold joint-dependence handles (sn.jdscaling, non-product-form eta_i)
        # into an effective per-station handle eta_i(n)*beta_i(n), so the state
        # machinery (which reads a single cdscaling) applies both. cd and jd are
        # evaluated identically; when only one is present the product reproduces
        # the single-mechanism case.
        jdscaling = getattr(sn, 'jdscaling', None)
        if jdscaling is not None and len(jdscaling) > 0:
            def _cd_entry(container, i):
                if container is None:
                    return None
                if isinstance(container, dict):
                    return container.get(i, None)
                return container[i] if i < len(container) else None
            eff = list(cdscaling) if (cdscaling is not None and not isinstance(cdscaling, dict)) \
                else ([None] * M)
            if isinstance(cdscaling, dict):
                eff = [cdscaling.get(i, None) for i in range(M)]
            for i in range(M):
                jd_h = _cd_entry(jdscaling, i)
                if jd_h is None:
                    continue
                cd_h = eff[i] if i < len(eff) else None
                if cd_h is None:
                    eff[i] = jd_h
                else:
                    eff[i] = (lambda cf, jf: (lambda n: np.asarray(cf(n), dtype=float) * np.asarray(jf(n), dtype=float)))(cd_h, jd_h)
            cdscaling = eff

        # Round-robin (finite quantum) stations carry a trailing quantum-phase
        # block and are served by their own handler (Haverkort 1998, Sect. 6.4).
        if getattr(sn.sched[ist], 'name', None) == 'RR':
            from .round_robin import after_event_station_rr
            return after_event_station_rr(
                sn, ind, ist, inspace, event, job_class, R,
                float(np.ravel(sn.nservers)[ist]), K, Ks,
                sn.mu, sn.phi, sn.pie, sn.proc, lldscaling, lldlimit, cdscaling,
                sn.cap if hasattr(sn, 'cap') else None,
                sn.classcap if hasattr(sn, 'classcap') else None,
                V, is_simulation)

        from .after_event_station import after_event_station
        return after_event_station(
            sn, ind, inspace, event, job_class,
            M, R, ist, K, Ks, hasOnlyExp,
            sn.mu, sn.phi, sn.pie, sn.proc, ismkvmodclass,
            lldscaling, lldlimit, cdscaling,
            sn.cap if hasattr(sn, 'cap') else None,
            sn.classcap if hasattr(sn, 'classcap') else None,
            V, space_buf, space_srv, space_var, is_simulation, no_promote)

    elif sn.isstateful[ind]:
        V = int(np.sum(sn.nvars[ind])) if sn.nvars is not None else 0
        n_rows = inspace.shape[0]
        n_cols = inspace.shape[1]

        nt = sn.nodetype[ind]
        nt_val = int(nt.value) if hasattr(nt, 'value') else int(nt)
        router_val = int(NodeType.ROUTER.value) if hasattr(NodeType.ROUTER, 'value') else int(NodeType.ROUTER)
        cache_val = int(NodeType.CACHE.value) if hasattr(NodeType.CACHE, 'value') else int(NodeType.CACHE)
        trans_val = int(NodeType.TRANSITION.value) if hasattr(NodeType.TRANSITION, 'value') else int(NodeType.TRANSITION)
        fork_val = int(NodeType.FORK.value) if hasattr(NodeType.FORK, 'value') else int(NodeType.FORK)

        # State variable extraction (always at the end)
        if V > 0:
            space_var = inspace[:, -V:]
        else:
            space_var = np.zeros((n_rows, 0))

        if nt_val == fork_val:
            # Stateful Fork (FJ tag-augmented copies only): per-class count of
            # parent jobs held before the fork firing (sn.fjsync)
            srv_start = max(0, n_cols - R - V)
            srv_end = n_cols - V
            space_srv = inspace[:, srv_start:srv_end] if srv_end > srv_start else np.zeros((n_rows, R))
            space_buf = np.zeros((n_rows, 0))
            from .after_event_fork import after_event_fork
            return _untagged(after_event_fork(
                sn, ind, event, job_class, space_buf, space_srv, space_var, is_simulation), R)

        if nt_val == trans_val:
            # Transition: [idle(nmodes) | phases(sumK) | fired(nmodes) | var(V)]
            nparam = sn.nodeparam[ind] if sn.nodeparam is not None and ind in sn.nodeparam else None
            nmodes = nparam.get('nmodes', 0) if isinstance(nparam, dict) else getattr(nparam, 'nmodes', 0)

            # Get K (firing phases per mode) from nodeparam. firingphases[m] is
            # NaN for a non-Markovian firing distribution (e.g. Pareto, which has
            # no finite phase-type representation). Resolve NaN entries in the
            # FLOAT domain from firingproc shape, defaulting to 1 -- casting NaN
            # straight to int yields a garbage sentinel (INT_MIN) that corrupts
            # sumK and stalls the transition (never fires -> unbounded token
            # accumulation -> OOM). Mirrors ctmc_ssg.py and ssa/serial.py.
            fp = nparam.get('firingphases', None) if isinstance(nparam, dict) else getattr(nparam, 'firingphases', None)
            firing_proc = nparam.get('firingproc', None) if isinstance(nparam, dict) else getattr(nparam, 'firingproc', None)
            fphases = np.atleast_1d(np.asarray(fp, dtype=float)) if fp is not None else np.full(nmodes, np.nan)
            K = np.ones(nmodes, dtype=int)
            for _m in range(nmodes):
                if _m < fphases.size and not np.isnan(fphases[_m]):
                    K[_m] = int(fphases[_m])
                elif firing_proc is not None and _m < len(firing_proc) and firing_proc[_m] is not None:
                    K[_m] = int(np.atleast_2d(np.asarray(firing_proc[_m][0])).shape[0])
            K = np.maximum(K, 1).astype(int)
            Ks = np.concatenate([[0], np.cumsum(K[:-1])]).astype(int) if len(K) > 1 else np.array([0], dtype=int)
            sumK = int(np.sum(K))

            space_buf = inspace[:, :nmodes]
            space_srv = inspace[:, nmodes:nmodes + sumK]
            # ``fired`` counters live between ``phases`` and ``var``. The
            # PHASE handler must propagate them unchanged so the rebuilt
            # output state matches sn.space[isf] for the hash lookup.
            fired_start = nmodes + sumK
            fired_end = fired_start + nmodes
            if fired_end <= n_cols - V:
                space_fired = inspace[:, fired_start:fired_end]
            else:
                space_fired = np.zeros((n_rows, nmodes))

            from .after_event_transition import after_event_transition
            return _untagged(after_event_transition(
                sn, ind, event, job_class, inspace,
                K, Ks, space_buf, space_srv, space_var,
                space_fired=space_fired), R)

        else:
            # Router, Cache, other: [srv(R) | var]
            space_buf = np.zeros((n_rows, 0))
            srv_start = max(0, n_cols - R - V)
            srv_end = n_cols - V
            if srv_start >= 0 and srv_end > srv_start:
                space_srv = inspace[:, srv_start:srv_end]
            else:
                space_srv = np.zeros((n_rows, R))

            if nt_val == router_val:
                from .after_event_router import after_event_router
                return _untagged(after_event_router(
                    sn, ind, event, job_class,
                    space_buf, space_srv, space_var), R)

            elif nt_val == cache_val:
                from .after_event_cache import after_event_cache
                return _untagged(after_event_cache(
                    sn, ind, event, job_class, R,
                    space_buf, space_srv, space_var, is_simulation), R)

    # Stateless node: no state change
    return _no_successor(R)


def _no_successor(R):
    """The no-successor result, with tag matrices of the right width."""
    return (np.zeros((0, 0)), np.zeros((0, 0)), np.ones((1, 1)),
            np.zeros((0, R)), np.zeros((0, R)))


def _untagged(res, R):
    """Widen a three-field handler result with all-zero tags: the node types
    that reach this path (Router, Fork, Cache, Transition) hold no server, so
    they can neither start nor preempt a service."""
    outspace, outrate, outprob = res[0], res[1], res[2]
    n = np.atleast_2d(outspace).shape[0] if np.asarray(outspace).size > 0 else 0
    return outspace, outrate, outprob, np.zeros((n, R)), np.zeros((n, R))


def immfeed_self_loop(sn, event_a, node_a, node_p, class_p):
    """
    True when a synchronization is an IMMEDIATE-FEEDBACK SELF-LOOP: a departure
    whose passive half is an arrival back at the same station, in a class the
    station holds its server for (``sn.immfeed``, set by
    ``Queue.setImmediateFeedback`` or ``JobClass.setImmediateFeedback``).

    The departure half of such a synchronization must run with ``no_promote``,
    so the vacated server is not given to a waiting job and the fed-back arrival
    seizes it instead. Every solver that walks ``sn.sync`` must consult this, or
    it answers a model in which the self-looping job re-queues behind the
    waiting jobs.

    The class read is the PASSIVE one: after a class switch the job comes back
    as the class it was switched INTO, and refresh_sync folds the switch into
    ``sn.rt``, so a class-switching self-loop is still one synchronization with
    passive node == active node.
    """
    if event_a != EventType.DEP or int(node_a) != int(node_p):
        return False
    immfeed = getattr(sn, 'immfeed', None)
    if immfeed is None:
        return False
    immfeed = np.atleast_2d(immfeed)
    if immfeed.size == 0:
        return False
    node_a = int(node_a)
    if node_a < 0 or node_a >= int(sn.nnodes):
        return False
    if not bool(np.atleast_1d(sn.isstation)[node_a]):
        return False
    ist = int(np.atleast_1d(sn.nodeToStation)[node_a])
    class_p = int(class_p)
    if ist < 0 or ist >= immfeed.shape[0] or class_p < 0 or class_p >= immfeed.shape[1]:
        return False
    return bool(immfeed[ist, class_p])


def after_event_hashed(sn, ind, inhash, event, job_class, hash_maps=None):
    """
    Hash-based wrapper for afterEvent.

    Looks up the state from the hash index, calls afterEvent, then
    converts output states back to hash indices.

    Port from JAR State.java:afterEventHashed().

    THE INPUT IS A HASH, SO THE INPUT MUST BE A STATE OF THE CHAIN. The departure
    half of an immediate-feedback self-loop leaves the server idle with jobs still
    waiting, which is NOT a state of the chain -- the enumerated space has no row
    for it, because between events a work-conserving station never idles with a
    queue -- so that pair must compose on the raw vector instead. See
    :func:`after_event_hashed_from_space` and :func:`immfeed_self_loop`.

    Args:
        sn: NetworkStruct
        ind: Node index (0-based)
        inhash: Input state hash (row index in sn.space[isf])
        event: EventType
        job_class: Job class index (0-based)
        hash_maps: Optional precomputed hash maps

    Returns:
        Tuple of (outhash, outrate, outprob):
        - outhash: np.ndarray of output hash indices (-1 if not found)
        - outrate: np.ndarray of rates
        - outprob: np.ndarray of probabilities
    """
    R = int(getattr(sn, 'nclasses', 0) or 0)
    empty = (np.array([-1]), np.array([0.0]), np.array([0.0]),
             np.zeros((0, R)), np.zeros((0, R)))
    if inhash < 0:
        return empty

    isf = int(sn.nodeToStateful[ind])
    if isf not in sn.space or sn.space[isf] is None:
        return empty

    space = np.atleast_2d(sn.space[isf])
    if inhash >= space.shape[0]:
        return empty

    inspace = space[inhash:inhash + 1]

    outspace, outrate, outprob, outstart, outpreempt = after_event(
        sn, ind, inspace, event, job_class)

    if outspace.size == 0:
        return empty

    outhash = get_hash(sn, ind, outspace, hash_maps)
    outrate = outrate.ravel() if outrate.size > 0 else np.array([0.0])
    outprob = outprob.ravel() if outprob.size > 0 else np.array([0.0])

    # the tags travel alongside the hashed successor: both CTMC and SSA reach
    # the state machine through here
    return outhash, outrate, outprob, outstart, outpreempt


def after_event_hashed_from_space(sn, ind, inspace, event, job_class, hash_maps=None):
    """
    :func:`after_event_hashed` with a RAW input state instead of a hash: the
    successors are still hashed, but the predecessor need not be a state of the
    chain.

    This exists for the IMMEDIATE-FEEDBACK self-loop (``sn.immfeed``). Its
    departure half runs with ``no_promote`` and so leaves the server idle with
    jobs still waiting, which has no row in the enumerated space -- between
    events a work-conserving station never idles with a queue, so the space
    generator never emits it. Hashing that intermediate returns -1 and the whole
    arc is dropped, which is worse than ignoring the flag: the generator loses
    the transitions instead of merely re-queueing the job. The two halves
    therefore compose on the raw vector, and only the state the PAIR ends in is
    hashed.

    See :func:`immfeed_self_loop` for which synchronizations these are.
    """
    R = int(getattr(sn, 'nclasses', 0) or 0)
    empty = (np.array([-1]), np.array([0.0]), np.array([0.0]),
             np.zeros((0, R)), np.zeros((0, R)))

    outspace, outrate, outprob, outstart, outpreempt = after_event(
        sn, ind, np.atleast_2d(inspace), event, job_class)

    if outspace.size == 0:
        return empty

    outhash = get_hash(sn, ind, outspace, hash_maps)
    outrate = outrate.ravel() if outrate.size > 0 else np.array([0.0])
    outprob = outprob.ravel() if outprob.size > 0 else np.array([0.0])
    return outhash, outrate, outprob, outstart, outpreempt
