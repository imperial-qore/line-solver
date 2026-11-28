function [stateTable, info] = lal_mdd_solve(snapshot, varargin)
% [STATETABLE, INFO] = LAL_MDD_SOLVE(SNAPSHOT, 'maxStates', N)
%
% MDD aggregation for a finite LAL active/passive composition (MATLAB port of
% line_solver.lal.mdd.solve_mdd). Builds a local-event descriptor, the exact
% reachable set in a decision diagram (mdd_reachset) and the Miner-Ciardo-
% Donatelli level marginals (mdd_mcd). The explicit-frontier reachability and
% the irreducibility check store states and edges, but never a global
% generator or probability vector. MCD aggregation is approximate unless its
% structural certificate (INFO.noAggregation) says otherwise. Reducible chains
% are refused, because the MCD initialization does not implement the
% absorption weights of an initial distribution.
%
% STATETABLE has columns Agent, State, Probability; INFO is the mdd_mcd output.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
o = lal_nv(varargin, {'maxstates'}, {});
maxStates = lal_getfield(o, 'maxstates', 100000);
lal_validate_model(snapshot, false);
if ~isempty(snapshot.min_syncs)
    error('LINE:unsupported:Synchronization', 'MDD has no descriptor for minimum-rate synchronization.');
end
agents = snapshot.agents;
K = numel(agents);
names = {agents.name};
for i = 1:K
    p = agents(i).initial_distribution;
    if ~isempty(p) && nnz(p) ~= 1
        error('LINE:unsupported:Initial', 'LAL MDD requires deterministic initial states.');
    end
end
init = zeros(1, K);
for i = 1:K
    p = agents(i).initial_distribution;
    if isempty(p)
        init(i) = find(strcmp(agents(i).states, agents(i).initial), 1) - 1;
    else
        init(i) = find(p, 1) - 1;
    end
end
syncKeys = arrayfun(@(x) x.active, snapshot.syncs, 'UniformOutput', false);
events = struct('lev', {}, 'W', {}, 'label', {});
for i = 1:K
    a = agents(i);
    n = numel(a.states);
    t = a.transitions;
    isAct = strcmp({t.role}, 'active');
    actions = unique({t(isAct).action}, 'stable');
    for ai = 1:numel(actions)
        action = actions{ai};
        active = zeros(n);
        for k = find(isAct & strcmp({t.action}, action))
            r = find(strcmp(a.states, t(k).source), 1);
            c = find(strcmp(a.states, t(k).target), 1);
            active(r, c) = active(r, c) + t(k).value;
        end
        levels = i; matrices = {sparse(active)};
        s = find(strcmp(syncKeys, [a.name '.' action]), 1);
        if ~isempty(s)
            passives = snapshot.syncs(s).passives;
            for q = 1:numel(passives)
                [other, label] = strtok(passives{q}, '.'); label = label(2:end);
                j = find(strcmp(names, other), 1);
                b = agents(j); nb = numel(b.states); tb = b.transitions;
                block = zeros(nb);
                for k = find(strcmp({tb.role}, 'passive') & strcmp({tb.action}, label))
                    r = find(strcmp(b.states, tb(k).source), 1);
                    c = find(strcmp(b.states, tb(k).target), 1);
                    block(r, c) = block(r, c) + tb(k).value;
                end
                sums = sum(block, 2);
                pos = sums > 0;
                block(pos, :) = block(pos, :) ./ sums(pos);
                block(~pos, :) = 0;
                levels(end+1) = j; %#ok<AGROW>
                matrices{end+1} = sparse(block); %#ok<AGROW>
            end
        end
        events(end+1) = struct('lev', levels, 'W', {matrices}, 'label', [a.name '.' action]); %#ok<AGROW>
    end
end
if isempty(events)
    error('LINE:unsupported:Structure', 'LAL MDD requires at least one active event.');
end

expanded = 0;
    function T = successors(state, check)
        if nargin < 2, check = true; end
        if check
            expanded = expanded + 1;
            if expanded > maxStates
                error('LINE:unsupported:StateSpace', 'LAL MDD reachability exceeds %d states.', maxStates);
            end
        end
        T = zeros(0, K);
        for e = 1:numel(events)
            ev = events(e);
            local = cell(1, numel(ev.lev));
            for l = 1:numel(ev.lev)
                local{l} = find(ev.W{l}(state(ev.lev(l)) + 1, :) > 0) - 1;
            end
            combos = lal_cartesian(cellfun(@numel, local));
            for r = 1:size(combos, 1)
                target = state;
                for l = 1:numel(ev.lev)
                    target(ev.lev(l)) = local{l}(combos(r, l));
                end
                T(end+1, :) = target; %#ok<AGROW>
            end
        end
        T = unique(T, 'rows', 'stable');
    end

domain = arrayfun(@(a) numel(a.states), agents);
mdd = mdd_reachset(domain, init, @(s) successors(s, true));
states = mdd.enumerate();
% Irreducibility without constructing the rate generator.
S = size(states, 1);
rows = []; cols = [];
for i = 1:S
    T = successors(states(i, :), false);
    for r = 1:size(T, 1)
        rows(end+1) = i; %#ok<AGROW>
        cols(end+1) = mdd.index(T(r, :)) + 1; %#ok<AGROW>
        if numel(rows) > 1000000
            error('LINE:unsupported:StateSpace', 'LAL MDD irreducibility check exceeds 1000000 edges.');
        end
    end
end
graph = digraph(sparse(rows, cols, 1, S, S) > 0);
if max(conncomp(graph, 'Type', 'strong')) ~= 1
    error('LINE:unsupported:ReducibleCTMC', 'LAL MDD currently requires an irreducible reachable chain.');
end
desc = struct('K', K, 'domain', domain, 'events', events);
info = mdd_mcd(mdd.toStruct(), desc);
agentCol = {}; stateCol = {}; probCol = [];
for i = 1:K
    k = K + 1 - i;   % paper level of agent i
    values = info.Mrows{k}(:, 2);
    marginal = accumarray(values + 1, info.pik{k}(:), [numel(agents(i).states), 1]);
    for j = 1:numel(agents(i).states)
        agentCol{end+1, 1} = agents(i).name; %#ok<AGROW>
        stateCol{end+1, 1} = agents(i).states{j}; %#ok<AGROW>
        probCol(end+1, 1) = marginal(j); %#ok<AGROW>
    end
end
stateTable = table(agentCol, stateCol, probCol, 'VariableNames', {'Agent', 'State', 'Probability'});
end
