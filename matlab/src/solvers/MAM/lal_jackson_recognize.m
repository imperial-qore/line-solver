function [match, reason] = lal_jackson_recognize(snapshot)
% [MATCH, REASON] = LAL_JACKSON_RECOGNIZE(SNAPSHOT)
%
% Conservatively recognize independent Poisson inputs and open M/M/c
% routing (MATLAB port of solver_mam.lal_jackson.recognize). MATCH is [] with
% REASON when the lowering does not apply, else a struct with fields queues
% and sources (agent indices into SNAPSHOT.agents), syncKeys (active
% endpoints 'A.x') and syncTargets (the queue each endpoint feeds).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
match = [];
if ~isempty(snapshot.min_syncs)
    reason = 'Jackson lowering does not support minimum synchronizations.';
    return
end
agents = snapshot.agents;
allNames = {agents.name};
queues = find(arrayfun(@(a) ~isempty(a.queue_info), agents));
bad = isempty(queues);
for q = queues
    qi = agents(q).queue_info;
    bad = bad || ~isempty(qi.capacity) || ~isempty(qi.service_inputs);
end
if bad
    reason = 'Jackson lowering requires unbounded exponential queue declarations.';
    return
end
qnames = allNames(queues);
sources = setdiff(1:numel(agents), queues);
for a = sources
    tr = agents(a).transitions;
    if numel(agents(a).states) ~= 1 || any(~strcmp({tr.role}, 'active') | ~strcmp({tr.source}, {tr.target}))
        reason = 'Jackson lowering requires independent one-phase Poisson source agents.';
        return
    end
end
syncKeys = {}; syncTargets = {};
for k = 1:numel(snapshot.syncs)
    active = snapshot.syncs(k).active;
    ps = snapshot.syncs(k).passives;
    if numel(ps) ~= 1 || ~any(strcmp(qnames, strtok(ps{1}, '.')))
        reason = 'Jackson routing requires one unbounded queue input per synchronized event.';
        return
    end
    [target, rest] = strtok(ps{1}, '.');
    qi = agents(strcmp(allNames, target)).queue_info;
    if ~any(strcmp(qi.arrivals, rest(2:end)))
        reason = 'Jackson routing can only target declared queue arrivals.';
        return
    end
    [owner, arest] = strtok(active, '.');
    if any(strcmp(qnames, owner)) && ~any(strcmp(agents(strcmp(allNames, owner)).queue_info.routes.labels, arest(2:end)))
        reason = 'Jackson routing can only synchronize declared queue departures.';
        return
    end
    idx = find(strcmp(syncKeys, active), 1);
    if isempty(idx)
        syncKeys{end+1} = active; syncTargets{end+1} = target; %#ok<AGROW>
    else
        syncTargets{idx} = target;
    end
end
match = struct('queues', queues, 'sources', sources, 'syncKeys', {syncKeys}, 'syncTargets', {syncTargets});
reason = '';
end
