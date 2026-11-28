function res = lal_parallel_qbd_solve(comp, maxPhases, maxStates, maxIter, tol)
% RES = LAL_PARALLEL_QBD_SOLVE(COMP, MAXPHASES, MAXSTATES, MAXITER, TOL)
%
% Exact marginal QBDs for independent unbounded stations that share marked
% finite sources (MATLAB port of solver_mam.lal_parallel_qbd.solve_composition).
% Each station is solved by an infinite QBD over the shared sources (and its
% own PH service clock, if any); the joint queue-state distribution is not
% computed.
%
% RES fields: state_table, action_table, queue_measures, residual,
% truncated, exact, traffic ([]), method ('parallelqbd'), fallback_reason
% ([]), unavailable ({'joint queue-state distribution'}), number_of_qbds.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 2 || isempty(maxPhases), maxPhases = 64; end
if nargin < 3 || isempty(maxStates), maxStates = 50000; end
if nargin < 4 || isempty(maxIter), maxIter = 100; end
if nargin < 5 || isempty(tol), tol = 1e-4; end
snapshot = comp.getModel();
lal_validate_model(snapshot, true);
[match, reason] = lal_parallel_qbd_recognize(snapshot);
if isempty(match)
    error('LINE:unsupported:Model', '%s', reason);
end
if numel(match.queues) > 100
    error('LINE:unsupported:StateSpace', 'Parallel QBD exceeds 100 queues.');
end
agents = snapshot.agents;
allNames = {agents.name};
srcNames = allNames(match.sources);
clockQueues = {match.clocks.qname};
stateNames = {}; stateFrames = {};
actKeys = {}; actVals = [];
queueFrames = {};
residual = 0.0;
for q = match.queues
    qn = agents(q).name;
    names = [srcNames, {qn}];
    c = find(strcmp(clockQueues, qn), 1);
    if ~isempty(c)
        names{end+1} = match.clocks(c).agentName; %#ok<AGROW>
    end
    keep = allNames(ismember(allNames, names));
    builders = cellfun(@(n) comp.getAgent(n), keep, 'UniformOutput', false);
    local = Composition(builders);
    for k = 1:numel(snapshot.syncs)
        active = snapshot.syncs(k).active;
        partners = snapshot.syncs(k).passives;
        partners = partners(cellfun(@(e) any(strcmp(keep, strtok(e, '.'))), partners));
        if any(strcmp(keep, strtok(active, '.'))) && ~isempty(partners)
            refs = cellfun(@(e) refOf(comp, e), partners, 'UniformOutput', false);
            local.synchronize(refOf(comp, active), refs{:});
        end
    end
    for k = 1:numel(snapshot.min_syncs)
        act = snapshot.min_syncs(k).active;
        if all(cellfun(@(e) any(strcmp(keep, strtok(e, '.'))), act))
            pas = snapshot.min_syncs(k).passives;
            pas = pas(cellfun(@(e) any(strcmp(keep, strtok(e, '.'))), pas));
            arefs = cellfun(@(e) refOf(comp, e), act, 'UniformOutput', false);
            prefs = cellfun(@(e) refOf(comp, e), pas, 'UniformOutput', false);
            local.synchronizeMin(arefs{:}, 'passives', prefs);
        end
    end
    solver = SolverMAM(local, 'method', 'infiniteqbd', 'lal_traffic_method', 'exact', ...
        'lal_max_phases', maxPhases, 'lal_max_states', maxStates, 'iter_max', maxIter, 'tol', tol);
    result = solver.getMAMResult();
    residual = max(residual, result.residual);
    st = result.state_table;
    order = unique(st.Agent, 'stable');
    for a = 1:numel(order)
        group = st(strcmp(st.Agent, order{a}), :);
        idx = find(strcmp(stateNames, order{a}), 1);
        if isempty(idx)
            stateNames{end+1} = order{a}; %#ok<AGROW>
            stateFrames{end+1} = group; %#ok<AGROW>
        elseif ~allclose(stateFrames{idx}.Probability, group.Probability)
            error('LINE:unsupported:Numerical', 'Shared source marginals disagree across QBDs.');
        end
    end
    at = result.action_table;
    for r = 1:height(at)
        idx = find(strcmp(actKeys, at.Action{r}), 1);
        if isempty(idx)
            actKeys{end+1} = at.Action{r}; %#ok<AGROW>
            actVals(end+1) = at.Throughput(r); %#ok<AGROW>
        else
            if ~allclose(actVals(idx), at.Throughput(r))
                error('LINE:unsupported:Numerical', 'Shared source rates disagree across QBDs.');
            end
            actVals(idx) = at.Throughput(r);
        end
    end
    queueFrames{end+1} = solver.getQueueTable(); %#ok<AGROW>
end
frames = cell(1, numel(allNames));
for a = 1:numel(allNames)
    frames{a} = stateFrames{strcmp(stateNames, allNames{a})};
end
stateTable = vertcat(frames{:});
K = lal_event_kernel(lal_mam_template(snapshot));
tputs = zeros(numel(K.labels), 1);
for e = 1:numel(K.labels)
    tputs(e) = actVals(strcmp(actKeys, K.labels{e}));
end
actionTable = table(reshape(K.labels, [], 1), tputs, 'VariableNames', {'Action', 'Throughput'});
queueTable = vertcat(queueFrames{:});
truncated = lal_mam_truncated(comp);
prov = struct('method', 'parallelqbd', 'exact', ~truncated, 'truncated', truncated, ...
    'fallback_reason', [], 'joint_queue_distribution', 'unavailable');
stateTable.Properties.UserData = prov;
actionTable.Properties.UserData = prov;
queueTable.Properties.UserData = prov;
res = struct('state_table', stateTable, 'action_table', actionTable, 'queue_measures', queueTable, ...
    'residual', residual, 'truncated', truncated, 'exact', ~truncated, 'traffic', [], ...
    'method', 'parallelqbd', 'fallback_reason', [], ...
    'unavailable', {{'joint queue-state distribution'}}, 'number_of_qbds', numel(match.queues));
end

function ref = refOf(comp, key)
[name, rest] = strtok(key, '.');
ref = comp.getAgent(name).action(rest(2:end));
end

function tf = allclose(a, b)
a = a(:); b = b(:);
tf = numel(a) == numel(b) && all(abs(a - b) <= 1e-10 + 1e-8 * abs(b));
end
