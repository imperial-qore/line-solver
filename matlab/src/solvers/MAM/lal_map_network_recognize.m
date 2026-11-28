function [match, reason] = lal_map_network_recognize(snapshot, allowSplit)
% [MATCH, REASON] = LAL_MAP_NETWORK_RECOGNIZE(SNAPSHOT, ALLOWSPLIT)
%
% Recognize a restricted open MAP/exponential (or MAP/PH) LAL network
% (MATLAB port of solver_mam.lal_map_network.recognize). MATCH is [] with
% REASON when the lowering does not apply, else a struct with fields
%   queues, sources  agent indices into SNAPSHOT.agents
%   marks            cell (one per source) of mark action names
%   syncKeys         active endpoints 'A.x' that feed a queue
%   syncTargets      the queue each such endpoint feeds
%   target           the queue fed by every source mark, or [] when split
%   clocks           struct array, one per PH-clocked queue: qname, agent
%                    (index), agentName, routes (struct array: action,
%                    input, partners, target, probability), T, alpha, mean,
%                    busy_phases, phase_dependent_routing, correlated_reset
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 2, allowSplit = false; end
match = [];
if ~isempty(snapshot.min_syncs)
    reason = 'MAP network lowering does not support minimum synchronizations.';
    return
end
agents = snapshot.agents;
allNames = {agents.name};
queues = find(arrayfun(@(a) ~isempty(a.queue_info), agents));
bad = numel(queues) < 2;
for q = queues
    bad = bad || ~isempty(agents(q).queue_info.capacity);
end
if bad
    reason = 'MAP network lowering requires at least two unbounded queues.';
    return
end
for q = queues
    if ~isempty(agents(q).queue_info.service_inputs) && agents(q).queue_info.servers ~= 1
        reason = 'MAP network PH-service lowering requires a single server per PH station.';
        return
    end
end
if numel(queues) > 100
    reason = 'MAP network lowering supports at most 100 queues.';
    return
end
qnames = allNames(queues);
nS = numel(snapshot.syncs);
syncActive = cell(1, nS); syncPartners = cell(1, nS);
for k = 1:nS
    syncActive{k} = snapshot.syncs(k).active;
    syncPartners{k} = reshape(snapshot.syncs(k).passives, 1, []);
end
% passive endpoint -> index of the (last) synchronization binding it
bindKeys = {}; bindIdx = [];
for k = 1:nS
    for p = 1:numel(syncPartners{k})
        idx = find(strcmp(bindKeys, syncPartners{k}{p}), 1);
        if isempty(idx)
            bindKeys{end+1} = syncPartners{k}{p}; bindIdx(end+1) = k; %#ok<AGROW>
        else
            bindIdx(idx) = k;
        end
    end
end
clocks = struct('qname', {}, 'agent', {}, 'agentName', {}, 'routes', {}, 'T', {}, 'alpha', {}, ...
    'mean', {}, 'busy_phases', {}, 'phase_dependent_routing', {}, 'correlated_reset', {});
clockNames = {};
for q = queues
    info = agents(q).queue_info;
    qn = agents(q).name;
    inputs = info.service_inputs;
    if isempty(inputs), continue; end
    bk = zeros(1, numel(inputs));
    for b = 1:numel(inputs)
        idx = find(strcmp(bindKeys, [qn '.' inputs{b}]), 1);
        if isempty(idx)
            reason = 'PH service completions must synchronize with their queue.';
            return
        end
        bk(b) = bindIdx(idx);
    end
    owners = unique(cellfun(@(x) strtok(x, '.'), syncActive(bk), 'UniformOutput', false));
    if numel(owners) ~= 1
        reason = 'Each PH queue needs one service clock agent.';
        return
    end
    name = owners{1};
    if any(strcmp(qnames, name)) || any(strcmp(clockNames, name)) || ~any(strcmp(allNames, name))
        reason = 'Each PH queue needs its own service clock agent.';
        return
    end
    ci = find(strcmp(allNames, name), 1);
    clock = agents(ci);
    ctr = clock.transitions;
    expected = arrayfun(@(i) sprintf('phase_%d', i), 0:numel(clock.states)-1, 'UniformOutput', false);
    if ~isequal(reshape(clock.states, 1, []), expected) || any(~strcmp({ctr.role}, 'active'))
        reason = 'PH service clocks must be matrix-valued phase agents.';
        return
    end
    cacts = {ctr.action};
    cmarks = unique(cacts(~strcmp(cacts, '_phase')));
    actions = unique(cellfun(@(x) afterDot(x), syncActive(bk), 'UniformOutput', false));
    if ~isequal(sort(cmarks), sort(actions)) || numel(actions) ~= numel(bk)
        reason = 'Every PH completion mark must have one queue service input.';
        return
    end
    routes = struct('action', {}, 'input', {}, 'partners', {}, 'target', {}, 'probability', {});
    for b = 1:numel(inputs)
        partners = syncPartners{bk(b)};
        arrivals = partners(~strcmp(partners, [qn '.' inputs{b}]));
        okArr = numel(arrivals) <= 1;
        for p = 1:numel(arrivals)
            [an, aa] = strtok(arrivals{p}, '.');
            okArr = okArr && any(strcmp(qnames, an)) && any(strcmp(agents(strcmp(allNames, an)).queue_info.arrivals, aa(2:end)));
        end
        if ~okArr
            reason = 'A PH completion may route to at most one queue.';
            return
        end
        tgt = [];
        if ~isempty(arrivals), tgt = strtok(arrivals{1}, '.'); end
        act = afterDot(syncActive{bk(b)});
        r = find(strcmp({routes.action}, act), 1);
        if isempty(r), r = numel(routes) + 1; end
        routes(r).action = act;
        routes(r).input = inputs{b};
        routes(r).partners = partners;
        routes(r).target = tgt;
        routes(r).probability = [];
    end
    progress = info.service_phase;
    hasPhase = any(strcmp(cacts, '_phase') & [ctr.value] > 0);
    if hasPhase
        okProg = ~isempty(progress);
        if okProg
            idx = find(strcmp(bindKeys, [qn '.' progress]), 1);
            okProg = ~isempty(idx) && strcmp(syncActive{bindIdx(idx)}, [name '._phase']) ...
                && isequal(syncPartners{bindIdx(idx)}, {[qn '.' progress]});
        end
        if ~okProg
            reason = 'PH service phase transitions must be enabled only while its queue is busy.';
            return
        end
    end
    n = numel(clock.states);
    if n > 256
        reason = 'PH service clock exceeds the 256-phase inspection limit.';
        return
    end
    T = zeros(n);
    marked = repmat({zeros(n)}, 1, numel(routes));
    for t = 1:numel(ctr)
        i = find(strcmp(clock.states, ctr(t).source), 1);
        j = find(strcmp(clock.states, ctr(t).target), 1);
        if strcmp(ctr(t).action, '_phase')
            if i ~= j, T(i, j) = T(i, j) + ctr(t).value; end
        else
            r = find(strcmp({routes.action}, ctr(t).action), 1);
            marked{r}(i, j) = marked{r}(i, j) + ctr(t).value;
        end
    end
    D1 = zeros(n);
    for r = 1:numel(marked), D1 = D1 + marked{r}; end
    exits = sum(D1, 2);
    T(1:n+1:end) = -(sum(T, 2) + exits);
    if ~any(exits > 0)
        reason = 'PH service must eventually complete.';
        return
    end
    [embedded, sing] = lal_mam_linsolve(-T, D1);
    if sing
        reason = 'PH service subgenerator must be transient.';
        return
    end
    if ~all(isfinite(embedded(:))) || min(embedded(:)) < -1e-10 || any(abs(sum(embedded, 2) - 1) > 1e-10)
        reason = 'Service completion phase transitions must form a stochastic matrix.';
        return
    end
    embedded = max(embedded, 0);
    embedded = embedded ./ sum(embedded, 2);
    graph = max(embedded, 0);
    graph(1:n+1:end) = 0;
    if ~lal_mam_unique_closed_class(graph)
        reason = 'The service completion phase chain must have one closed class.';
        return
    end
    alpha = reshape(lal_mam_stationary_generator(embedded - eye(n)), 1, []);
    if ~all(isfinite(alpha)) || min(alpha) < -1e-10 || sum(alpha) <= 0
        reason = 'Service completion phase probabilities are invalid.';
        return
    end
    alpha = max(alpha, 0);
    alpha = alpha / sum(alpha);
    [visits, sing] = lal_mam_linsolve(-T', alpha');
    if sing
        reason = 'PH service subgenerator must be transient.';
        return
    end
    visits = visits';
    mn = sum(visits);
    if ~isfinite(mn) || mn <= 0 || any(visits < -1e-10)
        reason = 'PH service subgenerator must be transient.';
        return
    end
    phaseDependent = false;
    markingScale = max(max(abs(D1(:))), realmin);
    for r = 1:numel(routes)
        prob = visits * marked{r} * ones(n, 1);
        if prob < -1e-10 || prob > 1 + 1e-10
            reason = 'PH completion routing probabilities are invalid.';
            return
        end
        routes(r).probability = max(0.0, min(1.0, prob));
        if max(max(abs(marked{r} - prob * D1))) > 1e-10 * markingScale
            phaseDependent = true;
        end
    end
    outer = exits * alpha;
    correlated = max(max(abs(D1 - outer))) > 1e-10 * markingScale;
    clocks(end+1) = struct('qname', qn, 'agent', ci, 'agentName', name, 'routes', routes, 'T', T, ...
        'alpha', alpha, 'mean', mn, 'busy_phases', visits / mn, 'phase_dependent_routing', phaseDependent, ...
        'correlated_reset', correlated); %#ok<AGROW>
    clockNames{end+1} = name; %#ok<AGROW>
end
sources = find(~ismember(allNames, [qnames, clockNames]));
if isempty(sources)
    reason = 'MAP network lowering requires independent MAP or MMAP sources.';
    return
end
marks = cell(1, numel(sources));
for s = 1:numel(sources)
    src = agents(sources(s));
    tr = src.transitions;
    expected = arrayfun(@(i) sprintf('phase_%d', i), 0:numel(src.states)-1, 'UniformOutput', false);
    if ~isequal(reshape(src.states, 1, []), expected) || any(~strcmp({tr.role}, 'active'))
        reason = 'MAP network lowering requires MAP or MMAP source agents.';
        return
    end
    acts = {tr.action};
    marks{s} = unique(acts(~strcmp(acts, '_phase')), 'stable');
    if isempty(marks{s})
        reason = 'Every MAP network source must have a mark.';
        return
    end
end
srcNames = allNames(sources);
syncKeys = {}; syncTargets = {};
for k = 1:nS
    active = syncActive{k};
    partners = syncPartners{k};
    [owner, rest] = strtok(active, '.');
    act = rest(2:end);
    c = find(strcmp(clockNames, owner), 1);
    if ~isempty(c)
        qn = clocks(c).qname;
        qinfo = agents(strcmp(allNames, qn)).queue_info;
        r = find(strcmp({clocks(c).routes.action}, act), 1);
        if ~isempty(r)
            route = clocks(c).routes(r);
            if ~isequal(partners, route.partners)
                reason = 'Unsupported PH completion synchronization.';
                return
            end
            if ~isempty(route.target)
                [syncKeys, syncTargets] = put(syncKeys, syncTargets, active, route.target);
            end
        elseif strcmp(act, '_phase')
            if isempty(qinfo.service_phase) || ~isequal(partners, {[qn '.' qinfo.service_phase]})
                reason = 'Unsupported PH progress synchronization.';
                return
            end
        else
            reason = 'Unsupported PH clock action.';
            return
        end
        continue
    end
    if numel(partners) ~= 1 || ~any(strcmp(qnames, strtok(partners{1}, '.')))
        reason = 'MAP network routing requires one queue input per synchronized event.';
        return
    end
    [target, prest] = strtok(partners{1}, '.');
    if ~any(strcmp(agents(strcmp(allNames, target)).queue_info.arrivals, prest(2:end)))
        reason = 'MAP network routing can only target queue arrivals.';
        return
    end
    s = find(strcmp(srcNames, owner), 1);
    if ~isempty(s)
        if ~any(strcmp(marks{s}, act))
            reason = 'The MAP phase action must not be synchronized.';
            return
        end
    elseif any(strcmp(qnames, owner))
        if ~any(strcmp(agents(strcmp(allNames, owner)).queue_info.routes.labels, act))
            reason = 'MAP network routing must use declared queue departures.';
            return
        end
    else
        reason = 'Unsupported MAP network synchronization.';
        return
    end
    [syncKeys, syncTargets] = put(syncKeys, syncTargets, active, target);
end
targets = {};
for s = 1:numel(sources)
    for k = 1:numel(marks{s})
        idx = find(strcmp(syncKeys, [srcNames{s} '.' marks{s}{k}]), 1);
        if isempty(idx)
            reason = 'Every MAP source mark must feed a queue.';
            return
        end
        targets{end+1} = syncTargets{idx}; %#ok<AGROW>
    end
end
targets = unique(targets);
if numel(targets) ~= 1 && ~allowSplit
    reason = 'All source marks must feed the same queue to preserve their shared phases.';
    return
end
target = [];
if numel(targets) == 1, target = targets{1}; end
match = struct('queues', queues, 'sources', sources, 'marks', {marks}, 'syncKeys', {syncKeys}, ...
    'syncTargets', {syncTargets}, 'target', target, 'clocks', clocks);
reason = '';
end

function s = afterDot(key)
[~, rest] = strtok(key, '.');
s = rest(2:end);
end

function [keys, vals] = put(keys, vals, key, val)
idx = find(strcmp(keys, key), 1);
if isempty(idx)
    keys{end+1} = key; vals{end+1} = val;
else
    vals{idx} = val;
end
end
