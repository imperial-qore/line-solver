function [match, reason] = lal_parallel_qbd_recognize(snapshot)
% [MATCH, REASON] = LAL_PARALLEL_QBD_RECOGNIZE(SNAPSHOT)
%
% Recognize independent unbounded stations sharing finite marked sources
% (MATLAB port of solver_mam.lal_parallel_qbd.recognize). MATCH has the
% fields of lal_map_network_recognize (queues, sources, marks, syncKeys,
% syncTargets, target, clocks), or is [] with REASON.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
[match, mapReason] = lal_map_network_recognize(snapshot, true);
agents = snapshot.agents;
allNames = {agents.name};
if isempty(match)
    % Outside the MAP-network form the parallel lowering takes exponential
    % (possibly multiserver) queues only, so it names its own constraint.
    queues = find(arrayfun(@(a) ~isempty(a.queue_info), agents));
    bad = numel(queues) < 2;
    for q = queues
        bad = bad || ~isempty(agents(q).queue_info.capacity);
    end
    if bad
        reason = 'Parallel QBD requires at least two unbounded queues.';
        return
    end
    clocked = {};
    for q = queues
        if ~isempty(agents(q).queue_info.service_inputs)
            clocked{end+1} = agents(q).name; %#ok<AGROW>
        end
    end
    if ~isempty(clocked)
        reason = ['Parallel QBD supports a queue driven by a PH service clock only in the ' ...
            'MAP-network form, which requires unbounded queues, single-server PH clocks ' ...
            'and no minimum synchronizations; PH-clocked queue(s): ' strjoin(sort(clocked), ', ') ...
            '. MAP-network form refused: ' mapReason];
        return
    end
    qnames = allNames(queues);
    sources = find(~ismember(allNames, qnames));
    if isempty(sources) || any([agents(sources).unbounded_queue])
        reason = 'Parallel QBD requires finite autonomous background agents.';
        return
    end
    for k = 1:numel(snapshot.syncs)
        if any(strcmp(qnames, strtok(snapshot.syncs(k).active, '.')))
            reason = 'Parallel QBD requires no synchronized queue departures.';
            return
        end
        if ~arrivalsOnly(snapshot.syncs(k).passives, agents, allNames, qnames)
            reason = 'Parallel QBD can only synchronize queue arrivals.';
            return
        end
    end
    for k = 1:numel(snapshot.min_syncs)
        act = snapshot.min_syncs(k).active;
        if any(cellfun(@(e) any(strcmp(qnames, strtok(e, '.'))), act))
            reason = 'Parallel QBD requires autonomous active background agents.';
            return
        end
        if ~arrivalsOnly(snapshot.min_syncs(k).passives, agents, allNames, qnames)
            reason = 'Parallel QBD can only synchronize queue arrivals.';
            return
        end
    end
    clocks = struct('qname', {}, 'agent', {}, 'agentName', {}, 'routes', {}, 'T', {}, 'alpha', {}, ...
        'mean', {}, 'busy_phases', {}, 'phase_dependent_routing', {}, 'correlated_reset', {});
    match = struct('queues', queues, 'sources', sources, 'marks', {{}}, 'syncKeys', {{}}, ...
        'syncTargets', {{}}, 'target', [], 'clocks', clocks);
    reason = '';
    return
end
clockQueues = {match.clocks.qname};
for q = match.queues
    qn = agents(q).name;
    c = find(strcmp(clockQueues, qn), 1);
    if ~isempty(c)
        routes = match.clocks(c).routes;
        if any(arrayfun(@(r) ~isempty(r.target), routes))
            match = [];
            reason = 'Parallel QBD requires no routing between queues.';
            return
        end
    else
        labels = agents(q).queue_info.routes.labels;
        if any(cellfun(@(a) any(strcmp(match.syncKeys, [qn '.' a])), labels))
            match = [];
            reason = 'Parallel QBD requires no routing between queues.';
            return
        end
    end
end
reason = '';
end

function ok = arrivalsOnly(passives, agents, allNames, qnames)
ok = true;
for p = 1:numel(passives)
    [name, rest] = strtok(passives{p}, '.');
    if any(strcmp(qnames, name)) && ~any(strcmp(agents(strcmp(allNames, name)).queue_info.arrivals, rest(2:end)))
        ok = false;
        return
    end
end
end
