function res = lal_map_network_solve(snapshot, opts, truncated)
% RES = LAL_MAP_NETWORK_SOLVE(SNAPSHOT, OPTS, TRUNCATED)
%
% Lower a restricted open MAP/exponential (or MAP/PH) LAL network to the
% native SolverMAM 'dec.source' decomposition (MATLAB port of
% solver_mam.lal_map_network.solve_composition).
%
% OPTS fields: tol, max_iter, verbose, max_phases, traffic_method ('auto',
% 'exact', 'compress' or 'interpos'), compress_method, fit_time,
% fit_tolerance.
%
% RES fields: state_table, action_table, queue_measures (Agent, QLen, Busy,
% Util, ArvR, Tput, RespT), residual, truncated, exact (false), method
% ('dec.source'), traffic, fallback_reason, native_method, residual_kind,
% approximation, phase_dependent_routing, correlated_service_reset,
% unavailable_clock_phases (cellstr), unavailable_busy_probabilities
% (multiserver queue names), native_time_scale, converged ([]),
% native_internal_fitting, tolerance, max_iterations, source_matrices
% ({D0, D1}), source_marks, routing, queue_rates.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 3, truncated = false; end
lal_validate_model(snapshot, true);
[match, reason] = lal_map_network_recognize(snapshot, false);
if isempty(match)
    error('LINE:unsupported:Model', '%s', reason);
end
agents = snapshot.agents;
allNames = {agents.name};
queues = match.queues; sources = match.sources; marks = match.marks; clocks = match.clocks;
qnames = allNames(queues);
srcNames = allNames(sources);
nQ = numel(queues);
phaseOrder = 1; markCount = 0; localBytes = 0;
for s = 1:numel(sources)
    ns = numel(agents(sources(s)).states);
    phaseOrder = phaseOrder * ns;
    markCount = markCount + numel(marks{s});
    localBytes = localBytes + ns^2 * (numel(marks{s}) + 2) * 8;
end
if nQ > 100 || markCount > 64 || localBytes > 32 * 1024 * 1024
    error('LINE:unsupported:StateSpace', '%s', 'MAP network exceeds its queue, mark or source-storage limit.');
end
streams = {}; srcDist = cell(1, numel(sources));
actKeys = {}; actVals = [];
offered = 0.0;
markLabels = {};
for s = 1:numel(sources)
    src = agents(sources(s));
    np = numel(src.states);
    d0 = zeros(np);
    marked = repmat({zeros(np)}, 1, numel(marks{s}));
    phaseReward = zeros(np, 1);
    for t = 1:numel(src.transitions)
        tr = src.transitions(t);
        i = find(strcmp(src.states, tr.source), 1);
        j = find(strcmp(src.states, tr.target), 1);
        if strcmp(tr.action, '_phase')
            phaseReward(i) = phaseReward(i) + tr.value;
            if i ~= j, d0(i, j) = d0(i, j) + tr.value; end
        else
            k = find(strcmp(marks{s}, tr.action), 1);
            marked{k}(i, j) = marked{k}(i, j) + tr.value;
        end
    end
    d1 = zeros(np);
    for k = 1:numel(marked), d1 = d1 + marked{k}; end
    d0(1:np+1:end) = -(sum(d0, 2) + sum(d1, 2));
    if ~lal_mam_irreducible(d0 + d1)
        error('LINE:unsupported:Model', '%s', 'MAP network source phase processes must be irreducible.');
    end
    pi = reshape(lal_mam_stationary_generator(d0 + d1), 1, []);
    srcDist{s} = pi;
    [actKeys, actVals] = put(actKeys, actVals, [srcNames{s} '._phase'], pi * phaseReward);
    for k = 1:numel(marked)
        rate = pi * marked{k} * ones(np, 1);
        [actKeys, actVals] = put(actKeys, actVals, [srcNames{s} '.' marks{s}{k}], rate);
        offered = offered + rate;
        markLabels{end+1} = [srcNames{s} '.' marks{s}{k}]; %#ok<AGROW>
    end
    streams{end+1} = [{d0, d1}, marked]; %#ok<AGROW>
end
if offered <= 0
    error('LINE:unsupported:Model', '%s', 'MAP network decomposition requires a positive offered arrival rate.');
end
maxPhases = opts.max_phases;
fittedDiag = [];
selected = opts.traffic_method;
if strcmp(selected, 'auto')
    if phaseOrder <= min(64, maxPhases)
        selected = 'exact';
    elseif numel(streams) > 1
        selected = 'interpos';
    else
        selected = 'compress';
    end
end
materialize = phaseOrder * phaseOrder * (markCount + 2) * 8 <= 32 * 1024 * 1024;
if strcmp(selected, 'exact') && phaseOrder > min(64, maxPhases)
    error('LINE:unsupported:StateSpace', '%s', 'MAP network exceeds the exact source phase limit.');
end
aggregate = [];
if materialize
    aggregate = streams{1};
    for s = 2:numel(streams)
        aggregate = mmap_super(aggregate, streams{s}, 'default');
    end
end
if ~strcmp(selected, 'exact')
    desc = struct('streams', {streams}, 'marks', {markLabels});
    fit = lal_traffic_fit(desc, aggregate, selected, opts.compress_method, opts.fit_time, opts.fit_tolerance);
    fallback = [];
    if strcmp(opts.traffic_method, 'auto')
        fallback = sprintf('Exact source superposition has %d phases.', phaseOrder);
    end
    fittedDiag = struct('kind', 'offered', 'method', selected, 'exact', false, 'feasible', true, ...
        'marks', {markLabels}, 'original_streams', {streams}, 'original_matrices', {aggregate}, ...
        'fitted_matrices', {fit.fitted}, 'fit_time', opts.fit_time, 'fit_tolerance', opts.fit_tolerance, ...
        'original_rates', fit.before_rate, 'fitted_rates', fit.after_rate, ...
        'original_count_covariance', fit.before_cov, 'fitted_count_covariance', fit.after_cov, ...
        'rate_error', fit.rate_error, 'count_covariance_error', fit.covariance_error, ...
        'fallback_reason', fallback);
    aggregate = fit.fitted;
end
if isempty(aggregate) || size(aggregate{1}, 1) > maxPhases
    error('LINE:unsupported:StateSpace', '%s', 'MAP network traffic exceeds the configured phase limit.');
end
for c = 1:numel(clocks)
    if size(aggregate{1}, 1) * numel(agents(clocks(c).agent).states) > maxPhases
        error('LINE:unsupported:StateSpace', '%s', 'MAP/PH station exceeds the configured phase limit.');
    end
end
d0 = aggregate{1}; d1 = aggregate{2};
clockQ = {clocks.qname};
routing = zeros(nQ);
for i = 1:nQ
    c = find(strcmp(clockQ, qnames{i}), 1);
    if ~isempty(c)
        for r = 1:numel(clocks(c).routes)
            rt = clocks(c).routes(r);
            if ~isempty(rt.target)
                j = strcmp(qnames, rt.target);
                routing(i, j) = routing(i, j) + rt.probability;
            end
        end
    else
        rt = agents(queues(i)).queue_info.routes;
        for k = 1:numel(rt.labels)
            idx = find(strcmp(match.syncKeys, [qnames{i} '.' rt.labels{k}]), 1);
            if ~isempty(idx)
                j = strcmp(qnames, match.syncTargets{idx});
                routing(i, j) = routing(i, j) + rt.probs(k);
            end
        end
    end
end
if max(abs(eig(routing))) >= 1 - 1e-12
    error('LINE:unsupported:Stability', '%s', 'MAP network routing must be open.');
end
external = zeros(nQ, 1);
tq = find(strcmp(qnames, match.target), 1);
external(tq) = offered;
[traffic, sing] = lal_mam_linsolve(eye(nQ) - routing', external);
if sing
    error('LINE:unsupported:Numerical', '%s', 'MAP network traffic equations are singular.');
end
if ~all(isfinite(traffic)) || any(traffic < -1e-10)
    error('LINE:unsupported:Numerical', '%s', 'MAP network traffic equations produced invalid rates.');
end
traffic = max(traffic, 0);
isClocked = ismember(qnames, clockQ);
if any(traffic(:)' <= 0 & isClocked)
    error('LINE:unsupported:Initial', '%s', 'A PH station with no arrivals can retain an initial-dependent idle phase.');
end
serviceMeans = zeros(nQ, 1);
for i = 1:nQ
    c = find(strcmp(clockQ, qnames{i}), 1);
    if ~isempty(c)
        serviceMeans(i) = clocks(c).mean;
    else
        serviceMeans(i) = 1 / agents(queues(i)).queue_info.service_rate;
    end
end
servers = zeros(nQ, 1);
for i = 1:nQ
    servers(i) = agents(queues(i)).queue_info.servers;
end
if any(traffic(:) .* serviceMeans >= servers * (1 - 1e-12))
    error('LINE:unsupported:Stability', '%s', 'A MAP network queue is unstable or critically loaded.');
end
if ~isempty(fittedDiag) && offered > 0
    fittedTraffic = traffic * (sum(fittedDiag.fitted_rates) / offered);
    if any(fittedTraffic(:) .* serviceMeans >= servers * (1 - 1e-12))
        error('LINE:unsupported:Stability', '%s', 'Traffic fitting makes a MAP network queue unstable.');
    end
end
nativeScale = max(max(abs(d0(:))), max(abs(d1(:))));
for i = 1:nQ
    c = find(strcmp(clockQ, qnames{i}), 1);
    if ~isempty(c)
        nativeScale = max(nativeScale, max(abs(clocks(c).T(:))));
    else
        nativeScale = max(nativeScale, agents(queues(i)).queue_info.service_rate);
    end
end
if ~isfinite(nativeScale) || nativeScale <= 0
    error('LINE:unsupported:Numerical', '%s', 'MAP network has an invalid time scale.');
end
network = Network('LAL_MAP_Network');
nativeSource = Source(network, 'LALSource');
nativeQueues = cell(1, nQ);
for i = 1:nQ
    nativeQueues{i} = Queue(network, sprintf('LALQueue%d', i - 1), SchedStrategy.FCFS);
end
sink = Sink(network, 'LALSink');
job = OpenClass(network, 'LALClass');
nativeSource.setArrival(job, MAP(d0 / nativeScale, d1 / nativeScale));
for i = 1:nQ
    nativeQueues{i}.setNumberOfServers(servers(i));
    c = find(strcmp(clockQ, qnames{i}), 1);
    if ~isempty(c)
        nativeQueues{i}.setService(job, PH(clocks(c).alpha, clocks(c).T / nativeScale));
    else
        nativeQueues{i}.setService(job, Exp(agents(queues(i)).queue_info.service_rate / nativeScale));
    end
end
P = network.initRoutingMatrix();
srcIdx = 1; qIdx = 1 + (1:nQ); sinkIdx = nQ + 2;
P{1, 1}(srcIdx, qIdx(tq)) = 1.0;
for i = 1:nQ
    exitProb = 1.0 - sum(routing(i, :));
    for j = 1:nQ
        if routing(i, j) ~= 0
            P{1, 1}(qIdx(i), qIdx(j)) = routing(i, j);
        end
    end
    if exitProb > 1e-14
        P{1, 1}(qIdx(i), sinkIdx) = exitProb;
    end
end
network.link(P);
nopts = SolverMAM.defaultOptions();
nopts.method = 'dec.source';
nopts.tol = opts.tol;
nopts.iter_max = opts.max_iter;
nopts.verbose = opts.verbose;
nopts.config.space_max = maxPhases;
avg = lal_mam_native_avg_table(network, nopts);
stations = cellstr(string(avg.Station));
agentCol = cell(nQ, 1); QLen = zeros(nQ, 1); Busy = zeros(nQ, 1); Util = zeros(nQ, 1);
ArvR = zeros(nQ, 1); RespT = zeros(nQ, 1);
for i = 1:nQ
    row = find(strcmp(stations, sprintf('LALQueue%d', i - 1)), 1);
    qlen = avg.QLen(row);
    if ~isfinite(qlen) || qlen < 0
        error('LINE:unsupported:Numerical', '%s', 'Native MAM decomposition returned an invalid queue length.');
    end
    nativeThroughput = avg.Tput(row) * nativeScale;
    if ~isempty(fittedDiag) && offered > 0
        expectedThroughput = fittedTraffic(i);
    else
        expectedThroughput = traffic(i);
    end
    throughputScale = max(abs(expectedThroughput), realmin);
    if ~isfinite(nativeThroughput) || abs(nativeThroughput - expectedThroughput) > 1e-6 * throughputScale
        error('LINE:unsupported:Numerical', '%s', 'Native MAM decomposition did not preserve the station traffic rate.');
    end
    % The flow rates and mean busy fraction follow exactly from conservation
    % and exponential service, independently of the queue approximation.
    agentCol{i} = qnames{i};
    QLen(i) = qlen;
    Util(i) = traffic(i) * serviceMeans(i) / servers(i);
    if servers(i) == 1
        Busy(i) = Util(i);
    else
        Busy(i) = NaN;
    end
    ArvR(i) = traffic(i);
    if traffic(i) > 0
        RespT(i) = qlen / traffic(i);
    else
        RespT(i) = NaN;
    end
end
queueTable = table(agentCol, QLen, Busy, Util, ArvR, ArvR, RespT, ...
    'VariableNames', {'Agent', 'QLen', 'Busy', 'Util', 'ArvR', 'Tput', 'RespT'});
clockAgents = {clocks.agentName};
sAgent = {}; sState = {}; sProb = [];
for a = 1:numel(agents)
    name = agents(a).name;
    s = find(strcmp(srcNames, name), 1);
    c = find(strcmp(clockAgents, name), 1);
    if ~isempty(s)
        for k = 1:numel(agents(a).states)
            sAgent{end+1, 1} = name; sState{end+1, 1} = agents(a).states{k}; sProb(end+1, 1) = srcDist{s}(k); %#ok<AGROW>
        end
    elseif isempty(c)
        sAgent{end+1, 1} = name; sState{end+1, 1} = 'unavailable'; sProb(end+1, 1) = NaN; %#ok<AGROW>
    else
        clk = clocks(c);
        util = traffic(strcmp(qnames, clk.qname)) * clk.mean;
        if clk.correlated_reset || clk.phase_dependent_routing
            probs = nan(1, numel(agents(a).states));
        else
            probs = (1 - util) * clk.alpha + util * clk.busy_phases;
        end
        for k = 1:numel(agents(a).states)
            sAgent{end+1, 1} = name; sState{end+1, 1} = agents(a).states{k}; sProb(end+1, 1) = probs(k); %#ok<AGROW>
        end
    end
end
for i = 1:nQ
    c = find(strcmp(clockQ, qnames{i}), 1);
    if ~isempty(c)
        clk = clocks(c);
        for r = 1:numel(clk.routes)
            [actKeys, actVals] = put(actKeys, actVals, [clk.agentName '.' clk.routes(r).action], ...
                traffic(i) * clk.routes(r).probability);
        end
        cag = agents(clk.agent);
        phaseReward = zeros(numel(cag.states), 1);
        for t = 1:numel(cag.transitions)
            if strcmp(cag.transitions(t).action, '_phase')
                k = find(strcmp(cag.states, cag.transitions(t).source), 1);
                phaseReward(k) = phaseReward(k) + cag.transitions(t).value;
            end
        end
        [actKeys, actVals] = put(actKeys, actVals, [clk.agentName '._phase'], ...
            traffic(i) * clk.mean * clk.busy_phases * phaseReward);
    else
        rt = agents(queues(i)).queue_info.routes;
        for k = 1:numel(rt.labels)
            [actKeys, actVals] = put(actKeys, actVals, [qnames{i} '.' rt.labels{k}], traffic(i) * rt.probs(k));
        end
    end
end
labels = activeLabels(agents);
tputs = zeros(numel(labels), 1);
for k = 1:numel(labels)
    tputs(k) = actVals(strcmp(actKeys, labels{k}));
end
truncated = logical(truncated);
prov = struct('method', 'dec.source', 'exact', false, 'truncated', truncated);
[stateTable, actionTable] = lal_mam_tables(sAgent, sState, sProb, labels, tputs, prov);
qprov = prov; qprov.fallback_reason = [];
queueTable.Properties.UserData = qprov;
residual = norm(traffic - external - routing' * traffic, inf);
res = struct('state_table', stateTable, 'action_table', actionTable, 'queue_measures', queueTable, ...
    'residual', residual, 'truncated', truncated, 'exact', false);
res.method = 'dec.source';
if isempty(fittedDiag)
    res.traffic = struct('kind', 'offered', 'method', 'mmap_super', 'exact', true, 'marks', {markLabels}, ...
        'original_streams', {streams}, 'matrices', {aggregate});
    res.fallback_reason = [];
else
    res.traffic = fittedDiag;
    res.fallback_reason = fittedDiag.fallback_reason;
end
res.native_method = 'dec.source';
res.native_time_scale = nativeScale;
res.residual_kind = 'traffic_balance';
res.approximation = 'Native MAM network decomposition; queue-state distributions unavailable.';
res.phase_dependent_routing = clockQ([clocks.phase_dependent_routing]);
res.correlated_service_reset = clockQ([clocks.correlated_reset]);
res.unavailable_clock_phases = clockAgents([clocks.correlated_reset] | [clocks.phase_dependent_routing]);
res.unavailable_busy_probabilities = qnames(servers(:)' > 1);
if ~isempty(res.phase_dependent_routing)
    res.approximation = [res.approximation ' Service-phase-dependent routing is replaced by its mean probabilities.'];
end
if ~isempty(res.correlated_service_reset)
    res.approximation = [res.approximation ' Correlated service resets are replaced by independent PH services.'];
end
res.converged = []; % the native analyzer does not expose a convergence certificate
res.native_internal_fitting = 'not exposed by native dec.source';
res.tolerance = opts.tol;
res.max_iterations = opts.max_iter;
res.source_matrices = {d0, d1};
res.source_marks = markLabels;
res.routing = routing;
res.queue_rates = traffic;
end

function labels = activeLabels(agents)
labels = {};
for a = 1:numel(agents)
    tr = agents(a).transitions;
    for t = find(strcmp({tr.role}, 'active'))
        key = [agents(a).name '.' tr(t).action];
        if ~any(strcmp(labels, key)), labels{end+1} = key; end %#ok<AGROW>
    end
end
end

function [keys, vals] = put(keys, vals, key, val)
idx = find(strcmp(keys, key), 1);
if isempty(idx)
    keys{end+1} = key; vals(end+1) = val;
else
    vals(idx) = val;
end
end
