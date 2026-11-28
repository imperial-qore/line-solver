function result = lal_grouped_solve(comp, snapshot, groups, maxStates, tol, maxIter, truncated, damping)
% RESULT = LAL_GROUPED_SOLVE(COMP, SNAPSHOT, GROUPS, MAXSTATES, TOL, MAXITER, TRUNCATED, DAMPING)
%
% Grouped finite LAL decomposition: exact within groups, mean-field across
% them (port of line_solver.solvers.solver_ag.lal_grouped.solve_composition).
% Each group's local state space is the existential projection of its
% agents' moves reachable from the initial support (at most MAXSTATES
% states); an event shared by several groups fires at the expected minimum
% of their capacities under independent group marginals. A single group is
% the original finite CTMC (lal_ctmc_solve), exact unless TRUNCATED.
%
% RESULT fields: stateTable, actionTable, iterations, converged, residual,
% diagnostics (groups, group_states, group_distributions, ...), method
% ('grouped'), exact.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 8, damping = 0.5; end
lal_validate_model(snapshot, false);
if ~(isscalar(tol) && isfinite(tol) && tol > 0) || ~(isscalar(maxIter) && maxIter == round(maxIter) && maxIter > 0)
    line_error('LINE:input:Argument', mfilename, 'Grouped tolerance and maximum iterations must be positive');
end
agents = snapshot.agents;
names = {agents.name};
partition = lal_grouped_partition(snapshot, groups, maxStates);
nG = numel(partition);
if nG == 1
    % One group is the original finite CTMC, including reducible chains and
    % the declared initial distribution. Do not infer a product form.
    solved = lal_ctmc_solve(comp, 'maxStates', maxStates, 'snapshot', snapshot);
    exact = ~truncated;
    rows = cell(size(solved.states, 1), 1);
    for s = 1:numel(rows)
        rows{s} = solved.states(s, :);
    end
    dist = struct('agents', {names}, 'states', {rows}, 'probabilities', solved.probabilities);
    diagnostics = struct('groups', {partition}, 'group_states', size(solved.states, 1), ...
        'group_distributions', dist, 'approximation', [], 'product_form_certified', false, ...
        'certificate_reason', 'One group was solved by explicit finite CTMC.');
    prov = struct('method', 'grouped', 'exact', exact, 'converged', true, 'groups', {partition}, ...
        'product_form_certified', false);
    stateTable = solved.stateTable; actionTable = solved.actionTable;
    stateTable.Properties.UserData = prov;
    actionTable.Properties.UserData = prov;
    result = struct('stateTable', stateTable, 'actionTable', actionTable, 'iterations', 1, ...
        'converged', true, 'residual', 0, 'diagnostics', diagnostics, 'method', 'grouped', 'exact', exact);
    return
end

K = lal_event_kernel(snapshot);
labels = K.labels;
syncActive = arrayfun(@(x) x.active, snapshot.syncs, 'UniformOutput', false);
minMembers = {};
for m = 1:numel(snapshot.min_syncs)
    minMembers = [minMembers, reshape(snapshot.min_syncs(m).active, 1, [])]; %#ok<AGROW>
end
declLabels = {}; declActive = {}; declPassive = {};
for k = 1:nA_(agents)
    for lab = lal_ag_active_labels(agents(k))
        key = [names{k} '.' lab{1}];
        if any(strcmp(minMembers, key)), continue; end
        s = find(strcmp(syncActive, key), 1);
        if isempty(s), pas = {}; else, pas = reshape(snapshot.syncs(s).passives, 1, []); end
        [declLabels, declActive, declPassive] = putDecl(declLabels, declActive, declPassive, key, {key}, pas);
    end
end
for m = 1:numel(snapshot.min_syncs)
    act = reshape(snapshot.min_syncs(m).active, 1, []);
    [declLabels, declActive, declPassive] = putDecl(declLabels, declActive, declPassive, act{1}, ...
        act, reshape(snapshot.min_syncs(m).passives, 1, []));
end

groupEvents = cell(1, nG);   % each: struct array label, caps, kernel
groupStates = cell(1, nG);   % each: S-by-|group| matrix of local indices
denseBytes = 0;
for g = 1:nG
    group = partition{g};
    gidx = cellfun(@(nm) find(strcmp(names, nm), 1), group);
    localEvents = struct('label', {}, 'participants', {});
    for d = 1:numel(declLabels)
        parts = struct('pos', {}, 'agent', {}, 'action', {}, 'role', {});
        for e = 1:numel(declActive{d})
            [owner, action] = lal_ag_endpoint(declActive{d}{e});
            pos = find(strcmp(group, owner), 1);
            if ~isempty(pos)
                parts(end+1) = struct('pos', pos, 'agent', gidx(pos), 'action', action, 'role', 'active'); %#ok<AGROW>
            end
        end
        for e = 1:numel(declPassive{d})
            [owner, action] = lal_ag_endpoint(declPassive{d}{e});
            pos = find(strcmp(group, owner), 1);
            if ~isempty(pos)
                parts(end+1) = struct('pos', pos, 'agent', gidx(pos), 'action', action, 'role', 'passive'); %#ok<AGROW>
            end
        end
        if ~isempty(parts)
            localEvents(end+1) = struct('label', declLabels{d}, 'participants', parts); %#ok<AGROW>
        end
    end
    choices = cell(1, numel(group));
    for p = 1:numel(group)
        a = agents(gidx(p));
        if isempty(a.initial_distribution)
            choices{p} = find(strcmp(a.states, a.initial), 1);
        else
            choices{p} = find(reshape(a.initial_distribution, 1, []) > 0);
        end
    end
    sizes = cellfun(@numel, choices);
    if prod(sizes) > maxStates
        line_error('LINE:unsupported:StateSpace', mfilename, 'Initial group support exceeds group_max_states.');
    end
    combos = lal_cartesian(sizes);
    states = zeros(size(combos));
    for p = 1:numel(group)
        states(:, p) = reshape(choices{p}(combos(:, p)), [], 1);
    end
    keys = arrayfun(@(r) sprintf('%d,', states(r, :)), (1:size(states, 1))', 'UniformOutput', false);
    % Existential projection over the other groups is conservative: it may
    % admit unreachable combinations across groups, but not omit a local
    % transition. Only positive local branches enter the reachability set.
    r = 1;
    while r <= size(states, 1)
        for e = 1:numel(localEvents)
            [~, targets, probs] = groupMoves(agents, states(r, :), localEvents(e).participants);
            for c = 1:size(targets, 1)
                key = sprintf('%d,', targets(c, :));
                if probs(c) > 0 && ~any(strcmp(keys, key))
                    if size(states, 1) >= maxStates
                        line_error('LINE:unsupported:StateSpace', mfilename, 'Projected group exceeds group_max_states.');
                    end
                    keys{end+1, 1} = key; %#ok<AGROW>
                    states(end+1, :) = targets(c, :); %#ok<AGROW>
                end
            end
        end
        r = r + 1;
    end
    nS = size(states, 1);
    denseBytes = denseBytes + (numel(localEvents) + 1) * nS^2 * 8;
    if denseBytes > 256 * 1024 * 1024
        line_error('LINE:unsupported:StateSpace', mfilename, 'Grouped local matrices exceed the 256 MiB memory limit.');
    end
    compiled = struct('label', {}, 'caps', {}, 'kernel', {});
    for e = 1:numel(localEvents)
        caps = zeros(1, nS);
        kernel = zeros(nS, nS);
        for i = 1:nS
            [caps(i), targets, probs] = groupMoves(agents, states(i, :), localEvents(e).participants);
            for c = 1:size(targets, 1)
                j = find(strcmp(keys, sprintf('%d,', targets(c, :))), 1);
                kernel(i, j) = kernel(i, j) + probs(c);
            end
        end
        compiled(end+1) = struct('label', localEvents(e).label, 'caps', caps, 'kernel', kernel); %#ok<AGROW>
    end
    groupEvents{g} = compiled;
    groupStates{g} = states;
end

marginals = cell(1, nG);
for g = 1:nG
    n = size(groupStates{g}, 1);
    marginals{g} = ones(1, n) / n;
end
converged = false;
residual = Inf;
iteration = 0;
for iteration = 1:maxIter
    updated = groupLocalSolve(partition, groupEvents, groupStates, labels, marginals);
    residual = 0;
    for g = 1:nG
        residual = max(residual, sum(abs(updated{g} - marginals{g})));
    end
    if residual <= tol
        converged = true;
        break
    end
    for g = 1:nG
        marginals{g} = (1 - damping) * marginals{g} + damping * updated{g};
    end
end
[~, tput] = groupLocalSolve(partition, groupEvents, groupStates, labels, marginals);
agentNames = {}; locals = {}; values = [];
for k = 1:numel(names)
    for g = 1:nG
        pos = find(strcmp(partition{g}, names{k}), 1);
        if ~isempty(pos), break; end
    end
    for v = 1:numel(agents(k).states)
        agentNames{end+1, 1} = names{k}; %#ok<AGROW>
        locals{end+1, 1} = agents(k).states{v}; %#ok<AGROW>
        values(end+1, 1) = sum(marginals{g}(groupStates{g}(:, pos) == v)); %#ok<AGROW>
    end
end
stateTable = table(agentNames, locals, values, 'VariableNames', {'Agent', 'State', 'Probability'});
actionTable = table(reshape(labels, [], 1), reshape(tput, [], 1), 'VariableNames', {'Action', 'Throughput'});
dist = struct('agents', partition, 'states', [], 'probabilities', []);
for g = 1:nG
    gidx = cellfun(@(nm) find(strcmp(names, nm), 1), partition{g});
    S = groupStates{g};
    rows = cell(size(S, 1), 1);
    for s = 1:size(S, 1)
        rows{s} = arrayfun(@(p) agents(gidx(p)).states{S(s, p)}, 1:size(S, 2), 'UniformOutput', false);
    end
    dist(g).states = rows;
    dist(g).probabilities = marginals{g};
end
diagnostics = struct('groups', {partition}, 'group_states', cellfun(@(S) size(S, 1), groupStates), ...
    'group_distributions', dist, 'approximation', 'independent group marginals', 'damping', damping, ...
    'fixed_point_residual', residual, 'product_form_certified', false);
prov = struct('method', 'grouped', 'exact', false, 'converged', converged, 'groups', {partition}, ...
    'fixed_point_residual', residual, 'product_form_certified', false);
stateTable.Properties.UserData = prov;
actionTable.Properties.UserData = prov;
result = struct('stateTable', stateTable, 'actionTable', actionTable, 'iterations', iteration, ...
    'converged', converged, 'residual', residual, 'diagnostics', diagnostics, ...
    'method', 'grouped', 'exact', false);
end

function n = nA_(agents)
n = numel(agents);
end

function [L, A, P] = putDecl(L, A, P, key, active, passive)
k = find(strcmp(L, key), 1);
if isempty(k)
    k = numel(L) + 1;
    L{k} = key;
end
A{k} = active;
P{k} = passive;
end

function [cap, targets, probs] = groupMoves(agents, state, parts)
% local branches of one event from a group state (port of transitions())
caps = [];
branchPos = zeros(1, numel(parts));
branchDest = cell(1, numel(parts));
branchW = cell(1, numel(parts));
targets = zeros(0, numel(state));
probs = zeros(0, 1);
for p = 1:numel(parts)
    a = agents(parts(p).agent);
    t = a.transitions;
    src = a.states{state(parts(p).pos)};
    sel = find(strcmp({t.role}, parts(p).role) & strcmp({t.action}, parts(p).action) ...
        & strcmp({t.source}, src) & [t.value] > 0);
    total = sum([t(sel).value]);
    if total <= 0
        cap = 0;
        return
    end
    if strcmp(parts(p).role, 'active')
        caps(end+1) = total; %#ok<AGROW>
    end
    branchPos(p) = parts(p).pos;
    [~, branchDest{p}] = ismember({t(sel).target}, a.states);
    branchW{p} = [t(sel).value] / total;
end
if isempty(caps), cap = Inf; else, cap = min(caps); end
sizes = cellfun(@numel, branchDest);
if prod(sizes) > 1000000
    line_error('LINE:unsupported:StateSpace', mfilename, 'Grouped event has more than 1000000 local branch combinations.');
end
combos = lal_cartesian(sizes);
targets = repmat(state, size(combos, 1), 1);
probs = ones(size(combos, 1), 1);
for p = 1:numel(parts)
    targets(:, branchPos(p)) = reshape(branchDest{p}(combos(:, p)), [], 1);
    probs = probs .* reshape(branchW{p}(combos(:, p)), [], 1);
end
end

function total = groupExpectation(dists, cutoff)
% expected minimum with Inf capacities (passive-only groups) ignored as
% breakpoints but retained in the survival probabilities
if nargin < 2, cutoff = []; end
if ~isempty(cutoff) && cutoff <= 0
    total = 0;
    return
end
points = [];
for d = 1:numel(dists)
    r = dists{d}{1};
    points = [points, reshape(r(r > 0 & r < Inf), 1, [])]; %#ok<AGROW>
end
if ~isempty(cutoff) && isfinite(cutoff)
    points = [points(points < cutoff), cutoff];
end
points = unique(points);
if isempty(points)
    % A finite cutoff is itself a point, so here the cutoff is absent or
    % infinite and no group offers a finite positive rate: the event is
    % disabled wherever some group reports a finite (zero) rate.
    for d = 1:numel(dists)
        if any(isfinite(dists{d}{1}))
            total = 0;
            return
        end
    end
    line_error('LINE:input:Argument', mfilename, 'event has no active rate');
end
total = 0;
last = 0;
for point = points
    probability = 1;
    for d = 1:numel(dists)
        probability = probability * sum(dists{d}{2}(dists{d}{1} >= point));
    end
    total = total + (point - last) * probability;
    last = point;
end
end

function [updated, tput] = groupLocalSolve(partition, groupEvents, groupStates, labels, marginals)
nG = numel(partition);
blocks = cell(1, nG);
for g = 1:nG
    n = size(groupStates{g}, 1);
    blocks{g} = zeros(n, n);
end
tput = zeros(1, numel(labels));
for e = 1:numel(labels)
    pg = []; pe = [];
    for g = 1:nG
        hit = find(strcmp({groupEvents{g}.label}, labels{e}), 1);
        if ~isempty(hit)
            pg(end+1) = g; pe(end+1) = hit; %#ok<AGROW>
        end
    end
    dists = cell(1, numel(pg));
    for q = 1:numel(pg)
        dists{q} = {groupEvents{pg(q)}(pe(q)).caps, marginals{pg(q)}};
    end
    tput(e) = groupExpectation(dists);
    for q = 1:numel(pg)
        ev = groupEvents{pg(q)}(pe(q));
        other = dists([1:q-1, q+1:numel(dists)]);
        factors = zeros(numel(ev.caps), 1);
        for s = 1:numel(ev.caps)
            if isfinite(ev.caps(s))
                factors(s) = groupExpectation(other, ev.caps(s));
            else
                factors(s) = groupExpectation(other);
            end
        end
        blocks{pg(q)} = blocks{pg(q)} + factors .* ev.kernel;
    end
end
updated = cell(1, nG);
for g = 1:nG
    off = blocks{g};
    off(1:size(off, 1)+1:end) = 0;
    if lal_scc_count(off) ~= 1
        line_error('LINE:unsupported:ReducibleCTMC', mfilename, ...
            'Grouped local chain (%s) is reducible; its stationary approximation is not unique.', ...
            strjoin(partition{g}, ', '));
    end
    updated{g} = lal_ag_ctmc_pi(off - diag(sum(off, 2)));
end
end
