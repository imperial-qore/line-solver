function traffic = lal_traffic_offered(snapshot, levelName, materialize)
% TRAFFIC = LAL_TRAFFIC_OFFERED(SNAPSHOT, LEVELNAME, MATERIALIZE)
%
% Exact superposed offered MMAP and mark provenance, or [] (MATLAB port of
% solver_mam.lal_traffic.offered_traffic). Each non-level agent must be a
% standalone active phase process whose marks synchronize solely with an
% input of the level agent. A min-sync, a passive source transition or any
% other dependency invalidates this decomposition. These MMAPs describe
% offered traffic before any queue blocking.
%
% TRAFFIC fields: kind ('offered'), method ('mmap_super'), exact (true),
% sources, marks, targets (cellstr), streams (cell of MMAP cells {D0, D1,
% D1c...}), matrices ([] when MATERIALIZE is false, else the superposed
% MMAP cell) and blocking.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 3, materialize = true; end
traffic = [];
if ~isempty(snapshot.min_syncs)
    return
end
agents = snapshot.agents;
allNames = {agents.name};
names = allNames(~strcmp(allNames, levelName));
if isempty(names)
    return
end
% sync map: active key -> {agent, action} pairs of its passive partners
syncKeys = {}; syncParts = {};
for k = 1:numel(snapshot.syncs)
    key = snapshot.syncs(k).active;
    ps = snapshot.syncs(k).passives;
    parts = cell(numel(ps), 2);
    for p = 1:numel(ps)
        [owner, rest] = strtok(ps{p}, '.');
        parts(p, :) = {owner, rest(2:end)};
    end
    idx = find(strcmp(syncKeys, key), 1);
    if isempty(idx)
        syncKeys{end+1} = key; syncParts{end+1} = parts; %#ok<AGROW>
    else
        syncParts{idx} = parts;
    end
end
streams = {}; labels = {}; targets = {};
for a = 1:numel(names)
    name = names{a};
    agent = agents(strcmp(allNames, name));
    n = numel(agent.states);
    expected = arrayfun(@(i) sprintf('phase_%d', i), 0:n-1, 'UniformOutput', false);
    if ~isequal(reshape(agent.states, 1, []), expected)
        return
    end
    tr = agent.transitions;
    if any(~strcmp({tr.role}, 'active'))
        return
    end
    acts = {tr.action};
    actions = unique(acts(~strcmp(acts, '_phase')), 'stable');
    if isempty(actions) || any(strcmp(syncKeys, [name '._phase']))
        return
    end
    for k = 1:numel(actions)
        idx = find(strcmp(syncKeys, [name '.' actions{k}]), 1);
        if isempty(idx) || size(syncParts{idx}, 1) ~= 1 || ~strcmp(syncParts{idx}{1, 1}, levelName)
            return
        end
    end
    d0 = zeros(n);
    marks = repmat({zeros(n)}, 1, numel(actions));
    for t = 1:numel(tr)
        i = find(strcmp(agent.states, tr(t).source), 1);
        j = find(strcmp(agent.states, tr(t).target), 1);
        if strcmp(tr(t).action, '_phase')
            if i ~= j
                d0(i, j) = d0(i, j) + tr(t).value;
            end
        else
            k = find(strcmp(actions, tr(t).action), 1);
            marks{k}(i, j) = marks{k}(i, j) + tr(t).value;
        end
    end
    agg = zeros(n);
    for k = 1:numel(marks), agg = agg + marks{k}; end
    d0(1:n+1:end) = -(sum(d0, 2) + sum(agg, 2));
    streams{end+1} = [{d0, agg}, marks]; %#ok<AGROW>
    for k = 1:numel(actions)
        labels{end+1} = [name '.' actions{k}]; %#ok<AGROW>
        idx = find(strcmp(syncKeys, [name '.' actions{k}]), 1);
        targets{end+1} = syncParts{idx}{1, 2}; %#ok<AGROW>
    end
end
% Any other synchronization involving a source would introduce dependence.
for k = 1:numel(syncKeys)
    [owner, rest] = strtok(syncKeys{k}, '.');
    if strcmp(owner, levelName) || ~any(strcmp(names, owner)) || strcmp(rest(2:end), '_phase')
        return
    end
    if size(syncParts{k}, 1) ~= 1 || ~strcmp(syncParts{k}{1, 1}, levelName)
        return
    end
end
for s = 1:numel(streams)
    if ~mmap_isfeasible(streams{s}, 1e-6)
        return
    end
end
combined = [];
if materialize
    combined = streams{1};
    for s = 2:numel(streams)
        combined = mmap_super(combined, streams{s}, 'default');
    end
    if ~mmap_isfeasible(combined, 1e-6)
        return
    end
end
traffic = struct('kind', 'offered', 'method', 'mmap_super', 'exact', true, ...
    'sources', {names}, 'marks', {labels}, 'targets', {targets}, 'streams', {streams}, ...
    'matrices', {combined}, 'blocking', 'Excluded: accepted traffic depends on queue state.');
end
