function g = ssa_nrm_guards(sn)
% G = SSA_NRM_GUARDS(SN)
% The per-feature tests the NRM engine's dispatch and gate both read.
%
% ONE BODY, THREE CALLERS. SOLVER_SSA_ANALYZER reads the fields INDIVIDUALLY,
% because its explicit 'nrm' arm falls back to the serial engine with a warning
% that names the offending construct, so it has to know WHICH test failed.
% SSA_NRM_ELIGIBLE reads them together to answer "should the NRM be preferred".
% SSA_NRM_REFUSAL reads only `sched` (with `pollext`), because that is the
% condition the explicit arm neither serves nor falls back on.
%
% These were local functions of SOLVER_SSA_ANALYZER until 2026-09-05, which is
% why the eligibility test could not be asked from a gate. Moving them here is
% what lets all three callers share one definition instead of three copies.
%
% Fields (all true = the NRM can take it):
%   sched   every station's discipline has a reaction form
%   pollext no polling table, load-dependent order or visit timer (folded into sched)
%   phase   non-exponential service only where every job present is in service
%   renege  no station renegs with non-exponential patience
%   balk    no balking strategy outside QUEUE_LENGTH
%   gd      no global (Whittle) dependence
%   cache   every cache configuration (always true; see below)
%   fcr     every finite capacity region rule (always true; see below)
%   spn     a Petri net the NRM's reaction builder can read (see below)
%   immfeed no EFFECTIVE immediate feedback (sn_has_immfeed: declared AND a
%           self-loop in sn.rt, so a declaration nothing can exercise is inert)
%   reply   no synchronous call (REPLY signal) holds a server anywhere (a
%           preference: the explicit 'nrm' arm reads `replynrm`)
%   sdr     no state-dependent (SDR) routing, which only the serial engine reads
%   orbitext no non-persistent retrial customer or orbital search
%   bas     no station is the blocking side of a true-BAS relation (a
%           preference: the explicit 'nrm' arm reads `basnrm`)
%   basnrm  no true-BAS blocking station is PAS (the explicit 'nrm' arm's test)
%   replynrm every REPLY caller is a buffered or INF station (likewise)
%   firingdep no marking-dependent firing rate (setFiringRateDependence); the
%           explicit 'nrm' arm serves one (spnPropG), so this field only keeps
%           'default' and 'parallel' on the serial engine (a preference)

% see _kb/06-solver-catalog.md for rationale (SSA NRM dispatch, EXT-source exclusion)
allowedSched = [SchedStrategy.INF, SchedStrategy.EXT, SchedStrategy.PS, ...
    SchedStrategy.LPS, SchedStrategy.DPS, SchedStrategy.GPS, ...
    SchedStrategy.PSPRIO, SchedStrategy.DPSPRIO, SchedStrategy.GPSPRIO, ...
    SchedStrategy.FCFS, SchedStrategy.LCFS, SchedStrategy.SIRO, ...
    SchedStrategy.HOL, SchedStrategy.SEPT, SchedStrategy.LEPT, ...
    SchedStrategy.LCFSPR, SchedStrategy.PAS, SchedStrategy.POLLING];
g.sched = all(arrayfun(@(s) any(s == allowedSched), sn.sched));
% A polling table, load-dependent order or visit timer (sn_polling_extension)
% has no reaction form: the NRM's polling controller is the plain cyclic one.
% Folded into `sched` so every caller refuses or falls back the same way.
g.pollext = isempty(sn_polling_extension(sn));
g.sched = g.sched && g.pollext;

% Phase expansion splits the class-level share across a class's phases in the
% ratio kir/nir, which needs only the per-phase populations -- true of the
% INF/PS family, where every job present is in service. A buffered policy
% instead needs the phase multiset of the jobs ACTUALLY in service, which the
% waiting-only buffer does not record, so non-exponential service there still
% needs the serial engine.
exact = [SchedStrategy.INF, SchedStrategy.PS, SchedStrategy.LPS, ...
    SchedStrategy.DPS, SchedStrategy.GPS, SchedStrategy.PSPRIO, ...
    SchedStrategy.DPSPRIO, SchedStrategy.GPSPRIO, ...
    SchedStrategy.FCFS, SchedStrategy.LCFS, SchedStrategy.SIRO, ...
    SchedStrategy.HOL, SchedStrategy.SEPT, SchedStrategy.LEPT];
g.phase = true;
for ist = 1:sn.nstations
    for r = 1:sn.nclasses
        if sn.procid(ist,r) == ProcessType.DISABLED || sn.procid(ist,r) == ProcessType.EXP
            continue
        end
        % A MAP/MMPP2 service at FCFS chains its draws through a memory phase (and,
        % with c > 1, the landing phase of each draw, solver_ctmc_mapc), which the
        % in-service phase multiset has no column for: the NRM would restart from pie.
        isMapSvc = sn.procid(ist,r) == ProcessType.MAP || sn.procid(ist,r) == ProcessType.MMPP2;
        if ~any(sn.sched(ist) == exact) || (isMapSvc && sn.sched(ist) == SchedStrategy.FCFS)
            g.phase = false;
            break
        end
    end
    if ~g.phase
        break
    end
end

% The NRM abandons at the aggregate rate (waiting count)*mu, which is only
% correct when patience is memoryless; phase-type patience would need each
% waiting job's remaining phase. SOLVER_SSA rejects the same combination.
g.renege = true;
if isfield(sn,'impatienceClass') && ~isempty(sn.impatienceClass)
    bad = (sn.impatienceClass == ImpatienceType.RENEGING) & (sn.impatienceType ~= ProcessType.EXP);
    g.renege = ~any(bad(:));
end

% QUEUE_LENGTH is a pure function of the state vector, so the NRM draws it at
% firing time; EXPECTED_WAIT and COMBINED depend on the mean waiting time and
% need the serial engine (State.afterEventStation rejects them likewise).
g.balk = true;
if isfield(sn,'balkingStrategy') && ~isempty(sn.balkingStrategy)
    bs = sn.balkingStrategy(:);
    g.balk = all(bs == 0 | bs == BalkingStrategy.QUEUE_LENGTH);
end

% Immediate feedback keeps the fed-back job on the server it just used, which
% the serial engine expresses through State.afterEvent's noPromote arc. The NRM
% carries the same arc since 2026-12-05 (solver_ssa_nrm updateBuffers: the
% fed-back job neither promotes a waiting job nor joins the buffer), so an
% explicit options.method='nrm' answers the model exactly. This field still
% keeps 'default' and 'parallel' on the serial engine for such a model, so that
% their seeded answers do not move; lifting it is a dispatch change.
g.immfeed = ~sn_has_immfeed(sn);

% A synchronous call keeps the caller's server until its REPLY returns. The
% serial engine drives State.afterEventStationReply like SolverCTMC; the NRM
% carries the hold as a held-server counter (see `replynrm` below). `reply` is
% the PREFERENCE field: 'default' and 'parallel' keep the serial engine for a
% REPLY model, so their seeded answers do not move (decision L356).
g.reply = ~(isfield(sn,'replyblock') && ~isempty(sn.replyblock) && any(sn.replyblock(:) > 0));
% The explicit 'nrm' arm serves a REPLY model in the NRM (solver_ssa_nrm
% repPrecompute: a held-server counter per caller and calling class, which
% blocks promotion and lets the reply pass through) when every caller is a
% buffered (FCFS family) or INF station, where the held servers reach the
% service rate through the buffer; `reply` above stays the preference field.
g.replynrm = true;
if ~g.reply
    for ind = 1:min(sn.nnodes, size(sn.replyblock, 1))
        if ~any(sn.replyblock(ind,:) > 0) || ~sn.isstation(ind)
            continue
        end
        if ~any(sn.sched(sn.nodeToStation(ind)) == [SchedStrategy.INF, SchedStrategy.FCFS, ...
                SchedStrategy.LCFS, SchedStrategy.SIRO, SchedStrategy.HOL, SchedStrategy.SEPT, ...
                SchedStrategy.LEPT, SchedStrategy.LCFSPR])
            g.replynrm = false;
        end
    end
end

% State-dependent routing (setStateDepRouting) draws the destination from the
% state through sn.rtfun, which the serial engine evaluates on every departure
% (refreshSync). The NRM's routing draw reads the static sn.rtnodes, so an SDR
% node would be simulated as plain probabilistic routing.
g.sdr = ~(isfield(sn,'routing') && ~isempty(sn.routing) && any(sn.routing(:) == RoutingStrategy.SDR));

% The NRM builds one propensity closure per reaction from the per-station
% population slice; a global handle reads the whole population matrix, which
% that closure does not receive. SOLVER_SSA (serial) carries the factor.
g.gd = ~isfield(sn,'gdscaling') || isempty(sn.gdscaling);

% Non-persistent retrial customers (setOrbitPersistence) and orbital search
% (setOrbitalSearch) have no reaction form: the NRM's retrial reactions only
% move a job from the orbit to a free server. State.afterEventStation carries
% all three branches, so such a model runs on the serial engine.
g.orbitext = true;
if isfield(sn,'orbitJoinProb') && ~isempty(sn.orbitJoinProb)
    g.orbitext = all(sn.orbitJoinProb(:) >= 1) && all(sn.orbitPersistProb(:) >= 1) ...
        && all(sn.orbitSearchProb(:) <= 0);
end

% True BAS (BUG-110): a blocking station holds a completed job its full
% destination refused in the held-job block of its local state (become-blocked,
% transfer). Merely disabling a departure towards a full destination keeps the
% job in service and over-reports throughput (X Tput 1.218 against the exact
% 0.834 on the BUG-110 model), which is why the NRM carries held-job counters
% (see `basnrm` below). `bas` is the PREFERENCE field: 'default' and 'parallel'
% keep the serial engine for a BAS model, so their seeded answers do not move
% (decision L355).
g.bas = ~(isfield(sn,'isbasblocking') && ~isempty(sn.isbasblocking) && any(sn.isbasblocking(:) == 1));
% The explicit 'nrm' arm serves true BAS in the NRM (solver_ssa_nrm
% basPrecompute: held-job counters, free-share departures, a zero-time transfer
% cascade) except at a PAS blocking station, whose buffer holds the whole ordered
% list so the class-r jobs in service are not readable; `bas` above stays the
% preference field, so 'default' and 'parallel' keep the serial engine.
g.basnrm = true;
if ~g.bas
    for ind = find(sn.isbasblocking(:)' == 1)
        if ind <= sn.nnodes && sn.isstation(ind) && sn.sched(sn.nodeToStation(ind)) == SchedStrategy.PAS
            g.basnrm = false;
        end
    end
end

% True for every Cache node. The NRM models a cache access as an immediate
% state-dependent class switch (read -> hit/miss/retrieval) at the cache node,
% applying the same replacement logic as State.afterEventCache to the cache
% contents carried alongside the buffers, INCLUDING the retrieval (delayed-hit)
% system: a miss for an item not yet being fetched begins a retrieval and a
% concurrent request for an item already being fetched is absorbed as a delayed
% hit -- matching the serial engine's sample-path semantics.
g.cache = true;

% Finite capacity regions are supported under both rules. DROP destroys a
% refused job; WAITQ parks it in a per-region FIFO and admits it head-of-line as
% capacity frees. The NRM carries the FIFO explicitly (see fcrReleaseCascade),
% so no region rule forces a fallback. Linear-constraint and memory-budget
% regions ride the same admission test.
g.fcr = true;

% The NRM SPN path (solver_ssa_nrm, spnBuildMode) builds one constant-rate
% reaction per timed mode and per Source arrival, so it has no form for a
% non-exponential timed firing, a non-exponential Source arrival into a Place,
% a Source that reaches no Place, or an infinite initial marking. Each of these
% it RAISED from inside the builder, which the default dispatch reached
% unconditionally on every net; the serial engine (State.afterGlobalEvent)
% serves all four, so they are a fallback condition and not a solver refusal.
% A marking-dependent firing rate is NOT among them: the NRM SPN engine applies
% the g(marking) multiplier at every propensity refresh (spnPropG), as the
% serial engine (State.afterGlobalEvent) and SolverCTMC do, so the explicit
% 'nrm' arm runs it. It keeps a field of its own, `firingdep`, which only keeps
% 'default' and 'parallel' on the serial engine, so their seeded answers do not
% move (decision 2026-12-06).
[g.firingdep, ~] = ssa_firingdep_refusal(sn);
g.spn = true;
if any(sn.nodetype == NodeType.Transition)
    R = sn.nclasses;
    for ind = 1:sn.nnodes
        switch sn.nodetype(ind)
            case NodeType.Transition
                np = sn.nodeparam{ind};
                for m = 1:np.nmodes
                    if np.timing(m) ~= TimingStrategy.IMMEDIATE
                        fK = np.firingphases(m);
                        if isnan(fK) || fK ~= 1 || isempty(np.firingproc{m})
                            g.spn = false;
                            return
                        end
                    end
                end
            case NodeType.Source
                ist = sn.nodeToStation(ind);
                for r = 1:R
                    lambda = sn.rates(ist, r);
                    if isnan(lambda) || lambda <= 0
                        continue
                    end
                    if sn.procid(ist, r) ~= ProcessType.EXP
                        g.spn = false;
                        return
                    end
                    feeds = false;
                    for jnd = find(sn.nodetype == NodeType.Place)'
                        if any(sn.rtnodes((ind-1)*R + r, (jnd-1)*R + (1:R)) > 0)
                            feeds = true;
                            break
                        end
                    end
                    if ~feeds
                        g.spn = false;
                        return
                    end
                end
            case NodeType.Place
                isf = sn.nodeToStateful(ind);
                if sn.isstateful(ind) && isfield(sn,'state') && numel(sn.state) >= isf ...
                        && ~isempty(sn.state{isf})
                    [~, nir] = State.toMarginalAggr(sn, ind, sn.state{isf});
                    if any(isinf(nir))
                        g.spn = false;
                        return
                    end
                end
        end
    end
end
end
