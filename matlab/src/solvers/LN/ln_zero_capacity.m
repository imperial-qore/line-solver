function zc = ln_zero_capacity(lqn)
% ZC = LN_ZERO_CAPACITY(LQN) Reference tasks trapped at a zero-capacity element
%
% A processor or a non-reference task of multiplicity 0 never serves a request.
% A reference task that reaches one through synchronous calls with positive
% probability ends, in steady state, with all of its users stuck on that call
% path (nested blocking): every throughput it drives is 0, the response times
% along the path are Inf, and each task, entry and activity on the path holds
% the requests stuck below it, the dead task holding those queued at it. A
% trapped request holds task threads only, never a processor, so the other
% reference tasks are solved as if the trapped ones were absent.
%
% Fields of ZC (all nidx x 1 unless stated):
%   dead     zero-capacity processors and tasks
%   trapped  reference tasks whose users are all trapped
%   onroute  elements on a blocked call path
%   held     requests each element holds in the trapped state
%   ignore   elements no live reference task or open arrival reaches, to drop from the layers
%   live     true when some reference task or open arrival is still served
%   reason   non-empty when the trapped state is ambiguous or does not exist
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

nidx = lqn.nidx;
zc = struct('dead', false(nidx,1), 'trapped', false(nidx,1), 'onroute', false(nidx,1), ...
    'held', zeros(nidx,1), 'ignore', false(nidx,1), 'live', true, 'reason', '');
for idx = 1:(lqn.tshift + lqn.ntasks)
    zc.dead(idx) = lqn.mult(idx) == 0 && lqn.sched(idx) ~= SchedStrategy.INF && ~lqn.isref(idx);
end
if ~any(zc.dead)
    return
end

%% Entries from which a zero-capacity element is reached through synchronous calls
% blockAct(e) is the activity a request to e is stuck at, next(e) the entry it waits
% on there, -1 when the activity waits for its dead processor, 0 when e's task is dead.
state = zeros(nidx,1); % 0 unvisited, 1 on the stack, 2 done
reach = false(nidx,1);
blockAct = zeros(nidx,1);
next = zeros(nidx,1);
for e = (lqn.eshift+1):(lqn.eshift+lqn.nentries)
    entryRoute(e);
    if ~isempty(zc.reason)
        return
    end
end

%% Requests that no trapped state can absorb
for cidx = 1:lqn.ncalls
    tgt = lqn.callpair(cidx,2);
    if lqn.calltype(cidx) == CallType.FWD && reach(tgt)
        zc.reason = sprintf(['Entry %s forwards requests to %s, which reaches a zero-capacity ' ...
            'element: forwarding into a blocked call path is not supported.'], ...
            lqn.names{lqn.callpair(cidx,1)}, lqn.names{tgt});
        return
    end
end
arv = false(nidx,1);
if isfield(lqn,'arrival') && iscell(lqn.arrival)
    for e = (lqn.eshift+1):min(lqn.eshift+lqn.nentries, numel(lqn.arrival))
        arv(e) = ~isempty(lqn.arrival{e});
        if arv(e) && reach(e)
            zc.reason = sprintf(['Entry %s has an open arrival stream and reaches a zero-capacity ' ...
                'element, where its requests accumulate without bound: the model has no steady state.'], lqn.names{e});
            return
        end
    end
end

%% Trapped reference tasks and the requests held along their call paths
refs = lqn.tshift + find(lqn.isref(lqn.tshift+(1:lqn.ntasks)));
refs = refs(:)';
incoming = zeros(nidx,1);
nroutes = zeros(nidx,1);
for t = refs
    ents = lqn.entriesof{t}(reach(lqn.entriesof{t}));
    if isempty(ents)
        continue
    end
    if numel(ents) > 1
        zc.reason = sprintf(['Reference task %s reaches a zero-capacity element from %d of its entries: ' ...
            'how its users divide between the blocked paths depends on the initial state.'], ...
            lqn.names{t}, numel(ents));
        return
    end
    zc.trapped(t) = true;
    h = lqn.mult(t);
    mark(t, h);
    e = ents;
    first = true;
    while true
        tt = lqn.parent(e);
        if zc.dead(tt)
            mark([e tt], h); % requests queued at a task with no threads
            break
        end
        if ~first
            incoming(tt) = incoming(tt) + h;
            nroutes(tt) = nroutes(tt) + 1;
            h = min(h, taskCap(tt));
            mark(tt, h);
        end
        first = false;
        mark([e blockAct(e)], h);
        if next(e) < 0
            zc.onroute(lqn.parent(tt)) = true; % its dead processor
            break
        end
        e = next(e);
    end
end
for tt = find(nroutes(:)' > 1 & incoming(:)' > arrayfun(@taskCap, 1:nidx))
    zc.reason = sprintf(['Task %s has %g threads and is on the blocked call paths of several reference ' ...
        'tasks that send it %g requests: which of them hold its threads depends on the initial state.'], ...
        lqn.names{tt}, lqn.mult(tt), incoming(tt));
    return
end
for idx = find(zc.onroute(1:lqn.tshift+lqn.ntasks)')
    if lqn.repl(idx) > 1
        zc.reason = sprintf(['%s is replicated and on a call path blocked at a zero-capacity element, ' ...
            'which is not supported.'], lqn.names{idx});
        return
    end
end

%% What the reference tasks that are not trapped, and the open arrivals, still reach
liveRefs = refs(~zc.trapped(refs));
live = reachFrom([liveRefs, find(arv(:)')]);
for cidx = 1:lqn.ncalls
    tgt = lqn.callpair(cidx,2);
    if lqn.calltype(cidx) == CallType.ASYNC && live(lqn.callpair(cidx,1)) && (reach(tgt) || zc.dead(lqn.parent(tgt)))
        zc.reason = sprintf(['Activity %s calls %s asynchronously, which reaches a zero-capacity element where ' ...
            'its requests accumulate without bound: the model has no steady state.'], ...
            lqn.names{lqn.callpair(cidx,1)}, lqn.names{tgt});
        return
    end
end
for idx = find(live(:)' & zc.dead(:)')
    zc.reason = sprintf(['%s has zero capacity and is reached by a reference task that is not trapped ' ...
        'there, through a call that cannot block it.'], lqn.names{idx});
    return
end
for tt = find(live(:)' & zc.held(:)' > 0 & (1:nidx) > lqn.tshift & (1:nidx) <= lqn.tshift+lqn.ntasks)
    if isfinite(taskCap(tt)) && ~lqn.isref(tt)
        zc.reason = sprintf(['Task %s is reached by a reference task that is not trapped, while %g of its %g ' ...
            'threads are held forever by requests blocked at a zero-capacity element.'], ...
            lqn.names{tt}, zc.held(tt), lqn.mult(tt));
        return
    end
end
zc.live = any(live);

%% Drop from the layers the processors and tasks only the trapped part reaches
drop = (reachFrom(find(zc.trapped(:)')) | zc.dead) & ~live;
drop((lqn.tshift+lqn.ntasks+1):end) = false;
for idx = (lqn.eshift+1):(lqn.ashift+lqn.nacts)
    drop(idx) = drop(lqn.parent(idx));
end
zc.ignore = drop;

    function mark(idxs, h)
        zc.onroute(idxs) = true;
        zc.held(idxs) = zc.held(idxs) + h;
    end

    function c = taskCap(tt)
        % threads of a task, Inf at an infinite server
        c = Inf;
        if tt > lqn.tshift && tt <= lqn.tshift + lqn.ntasks && lqn.sched(tt) ~= SchedStrategy.INF
            c = lqn.mult(tt);
        end
    end

    function r = entryRoute(e)
        % true when a request to entry E is trapped at a zero-capacity element; its locals must not
        % share a name with the parent function's, or the recursion would overwrite the caller's copy
        if state(e) == 2
            r = reach(e);
            return
        end
        r = false;
        if state(e) == 1 || ~isempty(zc.reason)
            return % a call cycle cannot reach anything new
        end
        state(e) = 1;
        tk = lqn.parent(e);
        if zc.dead(tk)
            r = true;
        else
            starts = actsAfter(e);
            acts = actClosure(starts, []);
            if zc.dead(lqn.parent(tk))
                % the first activity never gets the processor
                if numel(starts) ~= 1
                    zc.reason = sprintf(['Entry %s starts %d activities on zero-capacity processor %s: ' ...
                        'how its requests divide between them depends on the initial state.'], ...
                        lqn.names{e}, numel(starts), lqn.names{lqn.parent(tk)});
                else
                    r = true;
                    blockAct(e) = starts;
                    next(e) = -1;
                end
            else
                cand = [];
                candCall = {};
                for a = acts
                    dc = [];
                    for ci = lqn.callsof{a}
                        if lqn.calltype(ci) == CallType.SYNC && lqn.callproc_mean(ci) > 0 ...
                                && entryRoute(lqn.callpair(ci,2))
                            dc(end+1) = ci; %#ok<AGROW>
                        end
                    end
                    if ~isempty(dc)
                        cand(end+1) = a; %#ok<AGROW>
                        candCall{end+1} = dc; %#ok<AGROW>
                    end
                end
                % an activity behind another blocked one on every path is never reached
                isFirst = false(size(cand));
                for k = 1:numel(cand)
                    isFirst(k) = ismember(cand(k), actClosure(starts, cand([1:k-1, k+1:end])));
                end
                cand = cand(isFirst);
                candCall = candCall(isFirst);
                if numel(cand) > 1 || (isscalar(cand) && numel(candCall{1}) > 1)
                    zc.reason = sprintf(['Entry %s reaches a zero-capacity element along more than one call ' ...
                        'path: how its requests divide between them depends on the initial state.'], lqn.names{e});
                elseif isscalar(cand)
                    r = true;
                    blockAct(e) = cand;
                    next(e) = lqn.callpair(candCall{1},2);
                end
            end
        end
        reach(e) = r;
        state(e) = 2;
    end

    function s = actsAfter(i)
        % activities that directly follow entry or activity I in its own task
        s = find(lqn.graph(i,1:nidx) > 0);
        s = s(lqn.type(s) == LayeredNetworkElement.ACTIVITY & lqn.parent(s) == lqn.parent(i));
    end

    function seen = actClosure(starts, blocked)
        % activities reached from STARTS without passing through BLOCKED
        seen = [];
        stack = setdiff(starts, blocked);
        while ~isempty(stack)
            a = stack(end);
            stack(end) = [];
            if ismember(a, seen)
                continue
            end
            seen(end+1) = a; %#ok<AGROW>
            stack = [stack, setdiff(actsAfter(a), [seen, blocked])]; %#ok<AGROW>
        end
    end

    function seen = reachFrom(starts)
        % elements a request from the tasks or entries in STARTS can visit
        seen = false(nidx,1);
        stack = starts;
        while ~isempty(stack)
            i = stack(end);
            stack(end) = [];
            if seen(i)
                continue
            end
            seen(i) = true;
            switch lqn.type(i)
                case LayeredNetworkElement.TASK
                    nxt = lqn.parent(i);
                    if lqn.isref(i)
                        nxt = [nxt, lqn.entriesof{i}]; %#ok<AGROW>
                    end
                case {LayeredNetworkElement.ENTRY, LayeredNetworkElement.ACTIVITY}
                    nxt = [lqn.parent(i), find(lqn.graph(i,1:nidx) > 0)];
                otherwise
                    nxt = [];
            end
            stack = [stack, nxt(~seen(nxt))]; %#ok<AGROW>
        end
    end
end
