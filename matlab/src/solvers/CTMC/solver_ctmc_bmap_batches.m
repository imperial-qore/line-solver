function [skipA, groups, DfiltAux] = solver_ctmc_bmap_batches(sn, sync, stateSpaceHashed, DfiltAux)
% [SKIPA, GROUPS, DFILTAUX] = SOLVER_CTMC_BMAP_BATCHES(SN, SYNC, SSH, DFILTAUX)
%
% Generator arcs of the Source emissions of the classes that arrive by a BMAP.
% MATLAB twin of _bmap_source_groups / _batch_arrival_arcs in the Python CTMC
% handler (and of line_solver.api.state.batch_source).
%
% A BMAP stream is the sn.proc cell {D0, D1, D_1, ..., D_B} (D1 = sum_b D_b):
% from modulating phase k the Source emits a batch of b jobs and moves to
% phase j at rate D_b(k,j). The ordinary Source departure of afterEventStation
% reads the aggregate D1 and so emits ONE job per epoch, and one (active,
% passive) sync pair cannot express a batch whose jobs are routed
% independently. The departure actions of those classes are therefore left
% out of the per-action loop of solver_ctmc (SKIPA) and expanded here: from
% each state, every emission (b, j) is split over the multinomial allocations
% of its b jobs to the Source's routing destinations (each job routed
% independently with the sync passive probabilities), and the arrivals are
% applied ONE AT A TIME. A job its destination refuses (no successor in the
% enumerated space, e.g. a full queue or the cutoff) is lost, while the
% emission and its phase move still happen, as for a single arrival lost at a
% full station.
%
% GROUPS has one entry per (Source class, batch size, accepted and lost
% counts per destination), with fields
%   arcs       sparse (state x state) rates of the group
%   active     the Source DEP Event of the class
%   isf_src    stateful index of the Source, class_src the class
%   b          batch size
%   accepted   rows [isf_dest, class_dest, count] of the accepted arrivals
%   passives   one record per job for the LAL collect: the destination's sync
%              passive when accepted, a parked ctmc_region_arrival when lost
% The caller adds every group's arcs to Q once, counts b*rate as departures
% at the Source and count*rate as arrivals at each destination. DFILTAUX gets
% the START/PREEMPT tags of every accepted arrival, at the arc's rate.
%
% State-dependent routing out of a BMAP Source is refused
% (LINE:unsupported:Routing): its weights are drawn per departure from the
% pre-event state, which a batch of several jobs leaving at once does not
% define.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

A = numel(sync);
skipA = false(1, A);
groups = struct('arcs', {}, 'active', {}, 'isf_src', {}, 'class_src', {}, 'b', {}, ...
    'accepted', {}, 'passives', {});
if ~isfield(sn, 'procid') || isempty(sn.procid) || ~any(sn.procid(:) == ProcessType.BMAP)
    return
end

%% the BMAP Source classes and their routing actions
srcNode = zeros(0, 1); srcClass = zeros(0, 1); srcActs = {};
for a = 1:A
    act = sync{a}.active{1};
    node_a = act.node;
    if act.event ~= EventType.DEP || node_a > sn.nnodes || sn.nodetype(node_a) ~= NodeType.Source
        continue
    end
    r = act.class;
    if sn.procid(sn.nodeToStation(node_a), r) ~= ProcessType.BMAP
        continue
    end
    if sync{a}.passive{1}.node > sn.nnodes
        continue
    end
    if isa(sync{a}.passive{1}.prob, 'function_handle')
        line_error('LINE:unsupported:Routing', mfilename, sprintf(['SolverCTMC cannot route the BMAP ' ...
            'arrivals of class %s by a state-dependent rule at %s: a batch leaves at once, so a ' ...
            'per-departure rule does not define where its jobs go. Use PROB or RAND routing.'], ...
            sn.classnames{r}, sn.nodenames{node_a}));
    end
    skipA(a) = true;
    g = find(srcNode == node_a & srcClass == r, 1);
    if isempty(g)
        srcNode(end+1, 1) = node_a; %#ok<AGROW>
        srcClass(end+1, 1) = r; %#ok<AGROW>
        srcActs{end+1} = a; %#ok<AGROW>
    else
        srcActs{g}(end+1) = a;
    end
end
if isempty(srcNode)
    return
end

nS = size(stateSpaceHashed, 1);
gkeys = {};
gtrip = {};   % per group: [from, to, rate] triplets
for gs = 1:numel(srcNode)
    node_src = srcNode(gs);
    r = srcClass(gs);
    acts = srcActs{gs};
    isf_src = sn.nodeToStateful(node_src);
    nd = numel(acts);
    probs = zeros(1, nd);
    dnode = zeros(1, nd); disf = zeros(1, nd); dclass = zeros(1, nd);
    for i = 1:nd
        p = sync{acts(i)}.passive{1};
        if isempty(p.prob) || (isnumeric(p.prob) && isnan(p.prob))
            probs(i) = 1.0;
        else
            probs(i) = p.prob;
        end
        dnode(i) = p.node;
        if sn.isstateful(p.node)
            disf(i) = sn.nodeToStateful(p.node);
        end
        dclass(i) = p.class;
    end
    allocs = multinomialAllocations(nd, probs, sn.proc{sn.nodeToStation(node_src)}{r});
    for s = 1:nS
        state = stateSpaceHashed(s, :);
        srcRow = sn.space{isf_src}(state(isf_src), :);
        emis = sourceBatchDepartures(sn, node_src, srcRow, r);
        for e = 1:numel(emis)
            srcIdx = matchrow(sn.space{isf_src}, emis(e).row);
            if srcIdx <= 0
                continue
            end
            b = emis(e).b;
            for q = 1:size(allocs{b}, 1)
                counts = allocs{b}(q, 1:nd);
                pmult = allocs{b}(q, end);
                jobs = repelem(1:nd, counts);
                base = state;
                base(isf_src) = srcIdx;
                outs = applyBatch(sn, base, jobs, dnode, disf, dclass);
                for o = 1:numel(outs)
                    ns = matchrow(stateSpaceHashed, outs(o).state);
                    if ns <= 0
                        continue
                    end
                    eff = emis(e).rate * pmult * outs(o).w;
                    key = sprintf('%d,%d,%d|%s', node_src, r, b, sprintf('%d,', [outs(o).acc; outs(o).lost]));
                    g = find(strcmp(gkeys, key), 1);
                    if isempty(g)
                        groups(end+1) = newGroup(sync, acts, dnode, disf, dclass, isf_src, r, b, ...
                            outs(o).acc, outs(o).lost); %#ok<AGROW>
                        gkeys{end+1} = key; %#ok<AGROW>
                        gtrip{end+1} = zeros(0, 3); %#ok<AGROW>
                        g = numel(gkeys);
                    end
                    gtrip{g}(end+1, :) = [s, ns, eff];
                    for t = 1:size(outs(o).tags, 1)
                        DfiltAux = solver_ctmc_auxfilt_add(DfiltAux, sn, outs(o).tags{t, 1}, s, ns, eff, ...
                            outs(o).tags{t, 2}, outs(o).tags{t, 3}, outs(o).tags{t, 4});
                    end
                end
            end
        end
    end
end
for g = 1:numel(groups)
    T = gtrip{g};
    groups(g).arcs = sparse(T(:, 1), T(:, 2), T(:, 3), nS, nS);
end
end

function emis = sourceBatchDepartures(sn, ind, row, r)
% Successor rows of a BMAP Source emission, one per (batch size, entry
% phase): the Source row after the emission, the rate D_b(k,j) of moving from
% the current phase k to j with a batch of b jobs, and b. The Source row is
% [buf | srv | var], with the class's modulating phase held as one token in
% its block of srv.
ist = sn.nodeToStation(ind);
K = sn.phasessz(ist, :);
Ks = sn.phaseshift(ist, :);
V = sum(sn.nvars(ind, :));
srvStart = numel(row) - sum(K) - V;
D = sn.proc{ist}{r};
emis = struct('row', {}, 'rate', {}, 'b', {});
for k = 1:K(r)
    col = srvStart + Ks(r) + k;
    if row(col) <= 0
        continue
    end
    for b = 1:(numel(D) - 2)
        Db = D{2 + b};
        for j = 1:K(r)
            rate = Db(k, j);
            if rate <= 0
                continue
            end
            nrow = row;
            nrow(col) = nrow(col) - 1;
            nrow(srvStart + Ks(r) + j) = nrow(srvStart + Ks(r) + j) + 1;
            emis(end+1) = struct('row', nrow, 'rate', rate, 'b', b); %#ok<AGROW>
        end
    end
end
end

function allocs = multinomialAllocations(nd, probs, D)
% ALLOCS{b} holds one row [counts(1:nd), probability] per allocation of b
% independent jobs over the nd destinations, with the multinomial
% probability of that allocation (allocations of probability 0 dropped).
B = numel(D) - 2;
allocs = cell(1, max(B, 0));
for b = 1:B
    C = compositions(b, nd);
    rows = zeros(0, nd + 1);
    for q = 1:size(C, 1)
        p = factorial(b);
        for i = 1:nd
            p = p * probs(i)^C(q, i) / factorial(C(q, i));
        end
        if p > 0
            rows(end+1, :) = [C(q, :), p]; %#ok<AGROW>
        end
    end
    allocs{b} = rows;
end
end

function C = compositions(b, n)
% Nonnegative integer vectors of length n summing to b, first entry
% descending (the enumeration order of the Python reference).
if n == 1
    C = b;
    return
end
C = zeros(0, n);
for c = b:-1:0
    rest = compositions(b - c, n - 1);
    C = [C; repmat(c, size(rest, 1), 1), rest]; %#ok<AGROW>
end
end

function outs = applyBatch(sn, state, jobs, dnode, disf, dclass)
% Land a batch's jobs one at a time; one entry per outcome with the final
% hashed state, its probability w, the accepted and lost counts per
% destination and the START/PREEMPT tags {node, start, preempt, row} of the
% accepted arrivals.
nd = numel(dnode);
outs = struct('state', state, 'w', 1.0, 'acc', zeros(1, nd), 'lost', zeros(1, nd), 'tags', {cell(0, 4)});
for i = 1:numel(jobs)
    d = jobs(i);
    nxt = struct('state', {}, 'w', {}, 'acc', {}, 'lost', {}, 'tags', {});
    for o = 1:numel(outs)
        it = outs(o);
        hset = []; outprob = []; start_p = []; preempt_p = [];
        if disf(d) > 0
            [hset, ~, outprob, start_p, preempt_p] = State.afterEventHashed(sn, dnode(d), it.state(disf(d)), ...
                EventType.ARV, dclass(d));
        end
        valid = find(hset(:) > 0);
        if isempty(valid)
            it.lost(d) = it.lost(d) + 1;   % refused: the job is lost
            nxt(end+1) = it; %#ok<AGROW>
            continue
        end
        for ip = valid'
            pr = 1.0;
            if ip <= numel(outprob)
                pr = outprob(ip);
            end
            if pr <= 0
                continue
            end
            it2 = it;
            it2.state(disf(d)) = hset(ip);
            it2.w = it.w * pr;
            it2.acc(d) = it.acc(d) + 1;
            it2.tags(end+1, :) = {dnode(d), start_p, preempt_p, ip};
            nxt(end+1) = it2; %#ok<AGROW>
        end
    end
    outs = nxt;
end
end

function g = newGroup(sync, acts, dnode, disf, dclass, isf_src, r, b, acc, lost)
accepted = zeros(0, 3);
passives = {};
for i = 1:numel(acts)
    if acc(i) > 0
        hit = find(accepted(:, 1) == disf(i) & accepted(:, 2) == dclass(i), 1);
        if isempty(hit)
            accepted(end+1, :) = [disf(i), dclass(i), acc(i)]; %#ok<AGROW>
        else
            accepted(hit, 3) = accepted(hit, 3) + acc(i);
        end
    end
    p = sync{acts(i)}.passive{1};
    for c = 1:acc(i)
        passives{end+1} = p; %#ok<AGROW>
    end
    for c = 1:lost(i)
        passives{end+1} = ctmc_region_arrival(dnode(i), dclass(i), true, false, p.prob); %#ok<AGROW>
    end
end
g = struct('arcs', [], 'active', sync{acts(1)}.active{1}, 'isf_src', isf_src, 'class_src', r, 'b', b, ...
    'accepted', accepted, 'passives', {passives});
end
