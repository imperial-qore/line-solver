function [reason, kind, pool, Ncap, waitq] = oqnrc_scope_reason(sn)
% [REASON, KIND, POOL, NCAP, WAITQ] = OQNRC_SCOPE_REASON(SN)
% Why method 'oqnrc' cannot solve SN, or '' when it can. KIND is the error
% kind (LINE:unsupported:<KIND>) of the refusal. One predicate, read by
% SolverMVA.supportsOqnrc (the support gate) and by solver_oqnrc at run time.
% When SN is in scope, POOL (1 x K) gives the token pool of each class, NCAP
% (1 x G) the tokens of each pool and WAITQ is true for the WAITQ drop rule
% (false for DROP).
%
% Scope of OQNRC (Buitenhek, van Houtum and Zijm 1997): an open network with
% exactly one finite capacity region that holds every station but the Source,
% capped either by a global job count (setGlobalMaxJobs, one shared token pool),
% by per-class counts on every class (setClassMaxJobs, dedicated tokens) or by
% linear constraints that partition the classes into disjoint unit-weight
% groups (setLinearConstraints, one pool per group). Every class uses the same
% drop rule, WAITQ (the paper's external queue) or DROP (loss). Stations are
% FCFS, PS or INF, with any service distribution (mean and SCV are used).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

reason = '';
kind = '';
pool = [];
Ncap = [];
waitq = true;
alt = ' Use SolverCTMC, SolverLDES or SolverJMT instead.';
K = sn.nclasses;
if ~isfield(sn,'nregions') || sn.nregions == 0
    reason = ['OQNRC needs a finite capacity region (addRegion) holding the inner system.' alt];
    kind = 'Region';
    return
end
if sn.nregions ~= 1
    reason = sprintf('OQNRC supports a single finite capacity region; this model has %d.%s', sn.nregions, alt);
    kind = 'Region';
    return
end
if any(isfinite(sn.njobs))
    reason = ['OQNRC is defined for open networks only; this model has a closed class.' alt];
    kind = 'ClosedClass';
    return
end
if any(sn.nodetype == NodeType.Fork) || any(sn.nodetype == NodeType.Join)
    reason = ['OQNRC does not support fork-join.' alt];
    kind = 'Fork';
    return
end
if sn.nstateful ~= sn.nstations
    reason = ['OQNRC supports networks whose stateful nodes are all stations (Source, queues and delays).' alt];
    kind = 'Node';
    return
end
if ~isempty(sn.lldscaling) || ~isempty(sn.cdscaling) || (isfield(sn,'jdscaling') && ~isempty(sn.jdscaling))
    reason = ['OQNRC does not support load-, class- or joint-dependent service.' alt];
    kind = 'LoadDependence';
    return
end
issource = sn.nodetype(sn.stationToNode) == NodeType.Source;
members = sn.regionmembers{1};
for i = 1:sn.nstations
    if issource(i)
        continue
    end
    name = sn.nodenames{sn.stationToNode(i)};
    if ~any(sn.sched(i) == [SchedStrategy.FCFS, SchedStrategy.PS, SchedStrategy.INF])
        reason = sprintf('OQNRC supports FCFS, PS and INF stations; station %s is %s.%s', ...
            name, SchedStrategy.toText(sn.sched(i)), alt);
        kind = 'Scheduling';
        return
    end
    if isfinite(sn.cap(i)) && sn.sched(i) ~= SchedStrategy.INF
        reason = sprintf(['OQNRC models the region cap only; station %s also has a finite buffer ' ...
            '(setCapacity).%s'], name, alt);
        kind = 'FiniteCapacity';
        return
    end
    if ~members(i)
        reason = sprintf(['OQNRC needs the region to hold every station but the Source; ' ...
            'station %s is outside it.%s'], name, alt);
        kind = 'Region';
        return
    end
end
if any(members(issource))
    reason = ['OQNRC cannot place the Source inside the region.' alt];
    kind = 'Region';
    return
end
if ~isempty(sn.regionmaxmem) && any(sn.regionmaxmem{1}(members) ~= -1)
    reason = ['OQNRC does not support a region memory budget (setGlobalMaxMemory).' alt];
    kind = 'Region';
    return
end
rule = sn.regionrule(1, :);
if all(rule == DropStrategy.WAITQ)
    waitq = true;
elseif all(rule == DropStrategy.DROP)
    waitq = false;
else
    reason = ['OQNRC needs the same drop rule on every class of the region, either WAITQ ' ...
        '(the paper''s external queue) or DROP (loss).' alt];
    kind = 'Region';
    return
end
row = sn.region{1}(find(members, 1), :);
ccap = row(1:K);
gcap = row(K+1);
lincon = isfield(sn,'regionlincon') && size(sn.regionlincon,1) >= 1 && ~isempty(sn.regionlincon{1,1});
if lincon
    Acon = sn.regionlincon{1,1};
    bcon = sn.regionlincon{1,2}(:)';
    if gcap ~= -1 || any(ccap ~= -1)
        reason = ['OQNRC supports linear constraints only without a global or per-class cap on the same region.' alt];
        kind = 'Region';
        return
    end
    if any(Acon(:) ~= 0 & Acon(:) ~= 1) || any(sum(Acon,1) ~= 1) || any(sum(Acon,2) == 0) || ...
            any(bcon < 1) || any(bcon ~= round(bcon))
        reason = ['OQNRC supports linear constraints only as a partition of the classes into ' ...
            'groups with unit weights and a positive integer cap per group (dedicated token pools).' alt];
        kind = 'Region';
        return
    end
    [~, pool] = max(Acon, [], 1);
    Ncap = bcon;
elseif gcap > 0 && all(ccap == -1)
    pool = ones(1, K);
    Ncap = gcap;
elseif gcap == -1 && all(ccap > 0)
    pool = 1:K;
    Ncap = ccap;
else
    reason = ['OQNRC needs either a global cap alone (setGlobalMaxJobs) or a per-class cap on ' ...
        'every class (setClassMaxJobs), not both and not a partial set.' alt];
    kind = 'Region';
    return
end
% a chain may not move jobs between token pools
for c = 1:sn.nchains
    inchain = find(sn.chains(c,:));
    if numel(unique(pool(inchain))) > 1
        reason = ['OQNRC needs class switching to stay within one token pool; a chain here ' ...
            'switches between classes with separate caps.' alt];
        kind = 'ClassSwitch';
        pool = []; Ncap = [];
        return
    end
end
src = find(issource, 1);
for g = 1:numel(Ncap)
    lam = sn.rates(src, pool == g);
    lam(isnan(lam)) = 0;
    if sum(lam) <= 0
        reason = sprintf('OQNRC needs a positive arrival rate into every token pool; pool %d has none.%s', g, alt);
        kind = 'Structure';
        pool = []; Ncap = [];
        return
    end
end
end
