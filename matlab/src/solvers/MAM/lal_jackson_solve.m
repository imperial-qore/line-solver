function res = lal_jackson_solve(snapshot, maxStates, truncated)
% RES = LAL_JACKSON_SOLVE(SNAPSHOT, MAXSTATES, TRUNCATED)
%
% Lossless lowering of an open exponential LAL network to scalar M/M/c
% factors (MATLAB port of solver_mam.lal_jackson.solve_composition).
%
% RES fields: state_table, action_table, queue_means (containers.Map queue
% name -> mean queue length), residual (traffic balance), truncated, exact,
% traffic ([]), method ('jackson'), fallback_reason ([]), routing,
% residual_kind ('traffic_balance'), external_rates, queue_rates.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 3, truncated = false; end
lal_validate_model(snapshot, true);
[match, reason] = lal_jackson_recognize(snapshot);
if isempty(match)
    error('LINE:unsupported:Model', '%s', reason);
end
if ~(isnumeric(maxStates) && isscalar(maxStates) && ~islogical(maxStates) && maxStates > 0 ...
        && (isinf(maxStates) || maxStates == round(maxStates)))
    error('LINE:input:Option', '%s', 'lal_max_states must be a positive integer');
end
agents = snapshot.agents;
allNames = {agents.name};
queues = match.queues;
qnames = allNames(queues);
n = numel(queues);
if n > 512
    error('LINE:unsupported:StateSpace', '%s', 'Jackson traffic system exceeds 512 queues.');
end
external = zeros(n, 1);
srcKeys = {}; srcRates = [];
for a = match.sources
    tr = agents(a).transitions;
    for t = 1:numel(tr)
        key = [agents(a).name '.' tr(t).action];
        idx = find(strcmp(srcKeys, key), 1);
        if isempty(idx)
            srcKeys{end+1} = key; srcRates(end+1) = tr(t).value; %#ok<AGROW>
        else
            srcRates(idx) = srcRates(idx) + tr(t).value;
        end
    end
end
for k = 1:numel(srcKeys)
    idx = find(strcmp(match.syncKeys, srcKeys{k}), 1);
    if ~isempty(idx)
        q = strcmp(qnames, match.syncTargets{idx});
        external(q) = external(q) + srcRates(k);
    end
end
routing = zeros(n, n);
for i = 1:n
    rt = agents(queues(i)).queue_info.routes;
    for k = 1:numel(rt.labels)
        idx = find(strcmp(match.syncKeys, [qnames{i} '.' rt.labels{k}]), 1);
        if ~isempty(idx)
            j = strcmp(qnames, match.syncTargets{idx});
            routing(i, j) = routing(i, j) + rt.probs(k);
        end
    end
end
if max(abs(eig(routing))) >= 1 - 1e-12
    error('LINE:unsupported:Stability', '%s', 'Jackson routing must be open, with every job eventually departing.');
end
[rates, sing] = lal_mam_linsolve(eye(n) - routing', external);
if sing
    error('LINE:unsupported:Numerical', '%s', 'Jackson traffic equations are singular.');
end
residual = norm(rates - external - routing' * rates, inf);
if ~all(isfinite(rates)) || min(rates) < -1e-10 || residual > 1e-8 * max(1.0, max(rates))
    error('LINE:unsupported:Numerical', '%s', 'Jackson traffic equations produced invalid rates.');
end
rates = max(rates, 0);
queueMeans = containers.Map('KeyType', 'char', 'ValueType', 'double');
dists = cell(1, n); tails = zeros(1, n);
for i = 1:n
    qi = agents(queues(i)).queue_info;
    rate = rates(i); mu = double(qi.service_rate); servers = double(qi.servers);
    rho = rate / (servers * mu);
    if rho >= 1 - 1e-12
        error('LINE:unsupported:Stability', 'Jackson queue %s is unstable or critically loaded (utilization %s).', ...
            qnames{i}, lal_mam_g(rho));
    end
    if maxStates < servers + 1
        error('LINE:unsupported:StateSpace', '%s', 'Jackson display limit must exceed the number of servers.');
    end
    if rate == 0
        probs = 1.0; tail = 0.0; mn = 0.0;
    else
        a = rate / mu;
        lv = 0:servers;
        logw = lv * log(a) - gammaln(lv + 1);
        terms = [logw(1:end-1), logw(end) - log1p(-rho)];
        mx = max(terms);
        logNorm = mx + log(sum(exp(terms - mx)));
        pc = exp(logw(end) - logNorm);
        erlangC = pc / (1 - rho);
        mn = a + erlangC * rho / (1 - rho);
        probs = [];
        displayLimit = min(maxStates, max(1000, servers + 1));
        for k = 0:displayLimit - 1
            if k <= servers
                p = exp(logw(k + 1) - logNorm);
            else
                p = pc * rho^(k - servers);
            end
            probs(end+1) = p; %#ok<AGROW>
            if k >= servers && probs(end) * rho / (1 - rho) < 1e-10
                break
            end
        end
        tail = probs(end) * rho / (1 - rho);
    end
    dists{i} = probs; tails(i) = tail;
    queueMeans(qnames{i}) = mn;
end
agentCol = {}; stateCol = {}; probCol = [];
for a = 1:numel(agents)
    i = find(queues == a, 1);
    if ~isempty(i)
        probs = dists{i};
        for k = 1:numel(probs)
            agentCol{end+1, 1} = agents(a).name; stateCol{end+1, 1} = sprintf('n_%d', k - 1); %#ok<AGROW>
            probCol(end+1, 1) = probs(k); %#ok<AGROW>
        end
        agentCol{end+1, 1} = agents(a).name; stateCol{end+1, 1} = sprintf('n_ge_%d', numel(probs)); %#ok<AGROW>
        probCol(end+1, 1) = tails(i); %#ok<AGROW>
    else
        agentCol{end+1, 1} = agents(a).name; stateCol{end+1, 1} = agents(a).states{1}; %#ok<AGROW>
        probCol(end+1, 1) = 1.0; %#ok<AGROW>
    end
end
actKeys = srcKeys; actVals = srcRates;
for i = 1:n
    rt = agents(queues(i)).queue_info.routes;
    for k = 1:numel(rt.labels)
        key = [qnames{i} '.' rt.labels{k}];
        idx = find(strcmp(actKeys, key), 1);
        if isempty(idx)
            actKeys{end+1} = key; actVals(end+1) = rates(i) * rt.probs(k); %#ok<AGROW>
        else
            actVals(idx) = rates(i) * rt.probs(k);
        end
    end
end
labels = {};
for a = 1:numel(agents)
    tr = agents(a).transitions;
    for t = find(strcmp({tr.role}, 'active'))
        key = [agents(a).name '.' tr(t).action];
        if ~any(strcmp(labels, key)), labels{end+1} = key; end %#ok<AGROW>
    end
end
tputs = zeros(numel(labels), 1);
for k = 1:numel(labels)
    tputs(k) = actVals(strcmp(actKeys, labels{k}));
end
truncated = logical(truncated);
prov = struct('method', 'jackson', 'exact', ~truncated, 'truncated', truncated);
[stateTable, actionTable] = lal_mam_tables(agentCol, stateCol, probCol, labels, tputs, prov);
res = struct('state_table', stateTable, 'action_table', actionTable, 'queue_means', queueMeans, ...
    'residual', residual, 'truncated', truncated, 'exact', ~truncated);
res.traffic = [];
res.method = 'jackson';
res.fallback_reason = [];
res.routing = routing;
res.residual_kind = 'traffic_balance';
res.external_rates = external;
res.queue_rates = rates;
end
