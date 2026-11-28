function E = lal_events(model)
% E = LAL_EVENTS(MODEL) event labels and the extended joint-state event kernel
%
% MATLAB port of line_solver.lal.core.events / event_labels. Returns a
% struct with fields
%   E.labels     1xL event labels: hand active/immediate labels (a
%                transition's 'label', else 'Agent.action'; for a minimum
%                synchronization only its first active endpoint names the
%                event), then the node keys of every embedded LINE model and
%                the node keys hand agents inject into it
%   E.names      1xA part names; E.nstates the number of local states of
%                each hand agent (0 for an embedded model)
%   E.isEmbedded 1xA logical; E.nameIndex containers.Map name -> column
%   E.outgoing   @(s) -> [T, LC, R, IMM, PRI]: from the joint state s (row
%                of 1-based local state indices, or global state indices of
%                the embedded models) the enabled events, one per row: target
%                states T, label index vectors LC (a cell, one firing may
%                carry several labels), rates R (weights when immediate),
%                immediate flags IMM and priorities PRI
%
% Semantics, as in the Python reference: a synchronized active (or
% immediate) transition is blocked when any passive partner has no matching
% transition; passive weights are normalized within each partner's current
% state; a hand action synchronized with a node ARV key injects an arrival
% of an open class (resolved by the node's own state handler) and also
% carries that node key; hand passives joined to a node key (ext_syncs) join
% every event of the embedded model that carries a matching key and block it
% while disabled. Timed actions of one agent obey their priorities: a timed
% action is disabled while one of the same agent with a higher priority is
% enabled. Maximal progress among immediate events is applied by the caller
% (lal_selected). Rates and weights may be function handles of the
% joint-state view (LALStateView).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
lal_validate_model(model, false);
agents = model.agents;
nA = numel(agents);
names = {agents.name};
isEmb = arrayfun(@(a) ~isempty(a.embedded), agents);
nstates = arrayfun(@(a) numel(a.states), agents);
nameIndex = containers.Map(names, num2cell(1:nA));
extSyncs = lal_getfield(model, 'ext_syncs', struct('part', {}, 'key', {}, 'passives', {}));
syncs = model.syncs;
if ~isfield(syncs, 'nodes')
    for k = 1:numel(syncs), syncs(k).nodes = {}; end
end

%% event labels (Python event_labels)
minMembers = {}; minHeads = {};
for m = 1:numel(model.min_syncs)
    minMembers = [minMembers, reshape(model.min_syncs(m).active, 1, [])]; %#ok<AGROW>
    minHeads{end+1} = model.min_syncs(m).active{1}; %#ok<AGROW>
end
labels = {};
for i = 1:nA
    if isEmb(i)
        emb = agents(i).embedded;
        labels = [labels, emb.getLabels()]; %#ok<AGROW>
        for s = 1:numel(syncs)
            for n = 1:numel(syncs(s).nodes)
                if strcmp(syncs(s).nodes{n}.part, names{i})
                    labels{end+1} = syncs(s).nodes{n}.key.label(); %#ok<AGROW>
                end
            end
        end
        continue
    end
    t = agents(i).transitions;
    for k = 1:numel(t)
        if ~any(strcmp(t(k).role, {'active', 'immediate'}))
            continue
        end
        ep = [names{i} '.' t(k).action];
        if ~any(strcmp(minMembers, ep)) || any(strcmp(minHeads, ep))
            labels = [labels, transition_labels(names{i}, t(k))]; %#ok<AGROW>
        end
    end
end
[~, first] = unique(labels, 'first');
labels = labels(sort(first));
labels = reshape(labels, 1, []);
labelIndex = containers.Map('KeyType', 'char', 'ValueType', 'double');
for l = 1:numel(labels)
    labelIndex(labels{l}) = l;
end

%% hand-agent transition tables
src = cell(1, nA); tgt = cell(1, nA); role = cell(1, nA); val = cell(1, nA); isFun = cell(1, nA);
act = cell(1, nA); pri = cell(1, nA); tlab = cell(1, nA); byState = cell(1, nA);
for i = 1:nA
    if isEmb(i), continue; end
    t = agents(i).transitions;
    nt = numel(t);
    [~, src{i}] = ismember({t.source}, agents(i).states);
    [~, tgt{i}] = ismember({t.target}, agents(i).states);
    role{i} = {t.role};
    val{i} = {t.value};
    isFun{i} = cellfun(@(v) isa(v, 'function_handle'), val{i});
    act{i} = {t.action};
    pri{i} = [t.priority];
    if isempty(pri{i}), pri{i} = zeros(1, 0); end
    tlab{i} = cell(1, nt);
    for k = 1:nt
        if any(strcmp(role{i}{k}, {'active', 'immediate'})) && ...
                ~any(strcmp(minMembers, [names{i} '.' act{i}{k}]))
            % a minimum member fires only through its synchronization, whose
            % event carries the head's label
            tl = transition_labels(names{i}, t(k));
            tlab{i}{k} = cellfun(@(x) labelIndex(x), tl);
        end
    end
    byState{i} = cell(1, nstates(i));
    driving = ismember(role{i}, {'active', 'immediate'});
    for k = find(driving)
        if any(strcmp(minMembers, [names{i} '.' act{i}{k}]))
            driving(k) = false;
        end
    end
    for s = 1:nstates(i)
        byState{i}{s} = find(driving & src{i} == s);
    end
end

    function c = passive_candidates(pi, action, wantRole)
        % candidate transitions of (agent pi, action, role) per local state
        c = cell(1, nstates(pi));
        sel = strcmp(act{pi}, action) & strcmp(role{pi}, wantRole);
        for ss = 1:nstates(pi)
            c{ss} = find(sel & src{pi} == ss);
        end
    end

    function p = hand_partner(endpoint)
        [owner, rest] = strtok(endpoint, '.');
        pi = nameIndex(owner);
        p = struct('kind', 1, 'agent', pi, 'cand', {passive_candidates(pi, rest(2:end), 'passive')}, ...
            'key', []);
    end

%% synchronizations of hand active transitions
syncOf = containers.Map('KeyType', 'char', 'ValueType', 'double');
for s = 1:numel(syncs)
    syncOf(syncs(s).active) = s;
end
partnersOf = cell(1, nA); extraLab = cell(1, nA);
for i = 1:nA
    if isEmb(i), continue; end
    partnersOf{i} = cell(1, numel(val{i}));
    extraLab{i} = cell(1, numel(val{i}));
    for k = 1:numel(val{i})
        ep = [names{i} '.' act{i}{k}];
        if ~any(strcmp(role{i}{k}, {'active', 'immediate'})) || ~isKey(syncOf, ep)
            continue
        end
        sy = syncs(syncOf(ep));
        parts = cellfun(@hand_partner, reshape(sy.passives, 1, []), 'UniformOutput', false);
        extra = zeros(1, 0);
        for n = 1:numel(sy.nodes)
            node = sy.nodes{n};
            parts{end+1} = struct('kind', 2, 'agent', nameIndex(node.part), 'cand', {{}}, 'key', node.key); %#ok<AGROW>
            extra(end+1) = labelIndex(node.key.label()); %#ok<AGROW>
        end
        partnersOf{i}{k} = parts;
        extraLab{i}{k} = extra;
    end
end

%% embedded models: local -> global labels and joined hand passives
globalIdx = cell(1, nA); joins = cell(1, nA);
for i = 1:nA
    if ~isEmb(i), continue; end
    emb = agents(i).embedded;
    elab = emb.getLabels();
    globalIdx{i} = cellfun(@(x) labelIndex(x), elab);
    if isempty(globalIdx{i}), globalIdx{i} = zeros(1, 0); end
    keys = emb.getKeys();
    joins{i} = struct('mask', {}, 'parts', {});
    for s = 1:numel(extSyncs)
        if ~strcmp(extSyncs(s).part, names{i}), continue; end
        mask = cellfun(@(key) key.matches(extSyncs(s).key), keys);
        if isempty(mask), mask = false(1, 0); end
        parts = cellfun(@hand_partner, reshape(extSyncs(s).passives, 1, []), 'UniformOutput', false);
        joins{i}(end+1) = struct('mask', reshape(mask, 1, []), 'parts', {parts});
    end
end

%% minimum synchronizations
mins = cell(1, numel(model.min_syncs));
for m = 1:numel(model.min_syncs)
    eps = [reshape(model.min_syncs(m).active, 1, []), reshape(model.min_syncs(m).passives, 1, [])];
    nact = numel(model.min_syncs(m).active);
    parts = cell(1, numel(eps));
    for e = 1:numel(eps)
        [owner, rest] = strtok(eps{e}, '.');
        pi = nameIndex(owner);
        if e <= nact, want = 'active'; else, want = 'passive'; end
        parts{e} = struct('agent', pi, 'active', e <= nact, 'cand', {passive_candidates(pi, rest(2:end), want)});
    end
    [owner, rest] = strtok(eps{1}, '.');
    head = agents(nameIndex(owner)).transitions;
    headT = head(find(strcmp({head.action}, rest(2:end)), 1));
    hl = transition_labels(owner, headT);
    mins{m} = struct('label', labelIndex(hl{1}), 'parts', {parts});
end
anyFun = any(cellfun(@(f) any(f), isFun(~isEmb)));

E = struct('labels', {labels}, 'names', {names}, 'nstates', nstates, 'isEmbedded', isEmb, ...
    'nameIndex', nameIndex, 'outgoing', @outgoing);

    function [T, LC, R, IMM, PRI] = outgoing(s)
        T = zeros(0, nA); LC = cell(0, 1); R = zeros(0, 1); IMM = false(0, 1); PRI = zeros(0, 1);
        view = [];
        if anyFun
            view = LALStateView(nameIndex, s, model);
        end
        for ai = 1:nA
            if isEmb(ai)
                emb = agents(ai).embedded;
                [ens, elid, erate, eimm] = emb.outgoing(s(ai));
                J = joins{ai};
                for mm = 1:numel(ens)
                    joined = {};
                    for j = 1:numel(J)
                        if any(J(j).mask(elid{mm}))
                            joined = [joined, J(j).parts]; %#ok<AGROW>
                        end
                    end
                    base = s; base(ai) = ens(mm);
                    emit(base, joined, globalIdx{ai}(elid{mm}), erate(mm), eimm(mm), 0);
                end
                continue
            end
            timed = {};
            for k = byState{ai}{s(ai)}
                rate = value_of(ai, k);
                if rate <= 0
                    continue
                end
                base = s; base(ai) = tgt{ai}(k);
                lab = [tlab{ai}{k}, extraLab{ai}{k}];
                isImm = strcmp(role{ai}{k}, 'immediate');
                n0 = numel(R);
                emit(base, partnersOf{ai}{k}, lab, rate, isImm, pri{ai}(k));
                if ~isImm && numel(R) > n0
                    % timed events wait for the priority rule of this agent
                    timed{end+1} = struct('rows', (n0+1):numel(R), 'priority', pri{ai}(k)); %#ok<AGROW>
                end
            end
            if numel(timed) > 1
                top = max(cellfun(@(x) x.priority, timed));
                drop = [];
                for q = 1:numel(timed)
                    if timed{q}.priority ~= top
                        drop = [drop, timed{q}.rows]; %#ok<AGROW>
                    end
                end
                T(drop, :) = []; LC(drop) = []; R(drop) = []; IMM(drop) = []; PRI(drop) = [];
            end
        end
        for mm = 1:numel(mins)
            ms = mins{mm};
            ne = numel(ms.parts);
            targets = cell(1, ne); probs = cell(1, ne); totals = [];
            blocked = false;
            for e = 1:ne
                pa = ms.parts{e};
                c = pa.cand{s(pa.agent)};
                w = arrayfun(@(kk) value_of(pa.agent, kk), c);
                pos = w > 0;
                c = c(pos); w = w(pos);
                total = sum(w);
                if pa.active
                    totals(end+1) = total; %#ok<AGROW>
                end
                if total == 0
                    blocked = true;
                    targets{e} = zeros(1, 0); probs{e} = zeros(1, 0);
                else
                    targets{e} = tgt{pa.agent}(c); probs{e} = w / total;
                end
            end
            rate = min(totals);
            if rate == 0 || blocked
                continue
            end
            combos = lal_cartesian(cellfun(@numel, targets));
            for q = 1:size(combos, 1)
                target = s; w = 1;
                for e = 1:ne
                    target(ms.parts{e}.agent) = targets{e}(combos(q, e));
                    w = w * probs{e}(combos(q, e));
                end
                push(target, ms.label, rate * w, false, 0);
            end
        end

        function emit(base, parts, lab, rate, isImm, priority)
            % one event per combination of the passive partners' choices
            np = numel(parts);
            if np == 0
                push(base, lab, rate, isImm, priority);
                return
            end
            ptgt = cell(1, np); pprob = cell(1, np); pagent = zeros(1, np);
            for p = 1:np
                pa = parts{p};
                pagent(p) = pa.agent;
                if pa.kind == 2
                    [ptgt{p}, pprob{p}] = agents(pa.agent).embedded.inject(s(pa.agent), pa.key);
                else
                    c = pa.cand{s(pa.agent)};
                    w = arrayfun(@(kk) value_of(pa.agent, kk), c);
                    pos = w > 0;
                    c = c(pos); w = w(pos);
                    total = sum(w);
                    if total > 0
                        ptgt{p} = tgt{pa.agent}(c); pprob{p} = w / total;
                    else
                        ptgt{p} = zeros(1, 0); pprob{p} = zeros(1, 0);
                    end
                end
                if isempty(ptgt{p})
                    return
                end
            end
            combos = lal_cartesian(cellfun(@numel, ptgt));
            for q = 1:size(combos, 1)
                target = base; w = 1;
                for p = 1:np
                    target(pagent(p)) = ptgt{p}(combos(q, p));
                    w = w * pprob{p}(combos(q, p));
                end
                push(target, lab, rate * w, isImm, priority);
            end
        end

        function push(target, lab, rate, isImm, priority)
            T(end+1, :) = target;
            LC{end+1, 1} = reshape(lab, 1, []);
            R(end+1, 1) = rate;
            IMM(end+1, 1) = logical(isImm);
            PRI(end+1, 1) = priority;
        end

        function v = value_of(ai, k)
            if isFun{ai}(k)
                v = double(val{ai}{k}(view));
                if ~isscalar(v) || ~isfinite(v) || v < 0
                    error('LINE:input:Model', '%s.%s: rates and weights must be finite and nonnegative', ...
                        names{ai}, act{ai}{k});
                end
            else
                v = val{ai}{k};
            end
        end
    end
end

function labels = transition_labels(agentName, t)
% All labels of a transition: a cell label credits one firing to each.
if iscell(t.label)
    labels = reshape(t.label, 1, []);
elseif ~isempty(t.label)
    labels = {t.label};
else
    labels = {[agentName '.' t.action]};
end
end
