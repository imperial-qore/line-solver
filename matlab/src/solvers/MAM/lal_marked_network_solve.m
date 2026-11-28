function res = lal_marked_network_solve(snapshot, opts, truncated)
% RES = LAL_MARKED_NETWORK_SOLVE(SNAPSHOT, OPTS, TRUNCATED)
%
% Marked-source network decomposition with explicit visit thinning (MATLAB
% port of solver_mam.lal_marked_network.solve_composition). Each station is
% fed by the thinned superposition of the marked source streams and solved
% as an isolated MAP/PH/1 (or MAP/M/1) queue by the native SolverMAM
% 'dec.source' analyzer.
%
% OPTS fields as in LAL_MAP_NETWORK_SOLVE. RES carries the same fields as
% the 'dec.source' result plus poissonised_visit_excess (containers.Map
% from station to a containers.Map of 'Source.mark' -> rate) and
% native_time_scales (containers.Map from queue name to the time scale the
% native station was solved on, [] for a station that receives no traffic).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 3, truncated = false; end
lal_validate_model(snapshot, true);
[match, reason] = lal_map_network_recognize(snapshot, true);
if isempty(match)
    error('LINE:unsupported:Model', '%s', reason);
end
agents = snapshot.agents;
allNames = {agents.name};
queues = match.queues; sources = match.sources; marks = match.marks; clocks = match.clocks;
qnames = allNames(queues);
srcNames = allNames(sources);
count = numel(queues);
markCount = 0; sourceBytes = 0;
for s = 1:numel(sources)
    ns = numel(agents(sources(s)).states);
    markCount = markCount + numel(marks{s});
    sourceBytes = sourceBytes + ns^2 * (numel(marks{s}) + 2) * 8;
end
if count > 100 || markCount > 64 || sourceBytes > 32 * 1024 * 1024
    error('LINE:unsupported:StateSpace', '%s', 'Marked network exceeds its queue or mark limit.');
end
clockQ = {clocks.qname};
routing = zeros(count);
for i = 1:count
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
    error('LINE:unsupported:Stability', '%s', 'Marked network routing must be open.');
end
[visits, sing] = lal_mam_linsolve(eye(count) - routing, eye(count));
if sing
    error('LINE:unsupported:Numerical', '%s', 'Marked network visit equations are singular.');
end
streams = struct('src', {}, 'd0', {}, 'marked', {}, 'marks', {});
srcDist = cell(1, numel(sources));
actKeys = {}; actVals = [];
for s = 1:numel(sources)
    src = agents(sources(s));
    n = numel(src.states);
    if n * n * (numel(marks{s}) + 2) * 8 > 32 * 1024 * 1024
        error('LINE:unsupported:StateSpace', '%s', 'Marked source exceeds the storage limit.');
    end
    d0 = zeros(n);
    marked = repmat({zeros(n)}, 1, numel(marks{s}));
    phaseReward = zeros(n, 1);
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
    agg = zeros(n);
    for k = 1:numel(marked), agg = agg + marked{k}; end
    d0(1:n+1:end) = -(sum(d0, 2) + sum(agg, 2));
    if ~lal_mam_irreducible(d0 + agg)
        error('LINE:unsupported:Model', '%s', 'Marked source phases must be irreducible.');
    end
    pi = reshape(lal_mam_stationary_generator(d0 + agg), 1, []);
    srcDist{s} = pi;
    [actKeys, actVals] = put(actKeys, actVals, [srcNames{s} '._phase'], pi * phaseReward);
    for k = 1:numel(marked)
        [actKeys, actVals] = put(actKeys, actVals, [srcNames{s} '.' marks{s}{k}], pi * marked{k} * ones(n, 1));
    end
    streams(end+1) = struct('src', srcNames{s}, 'd0', d0, 'marked', {marked}, 'marks', {marks{s}}); %#ok<AGROW>
end
external = zeros(count, 1);
for s = 1:numel(streams)
    for k = 1:numel(streams(s).marks)
        key = [streams(s).src '.' streams(s).marks{k}];
        q = strcmp(qnames, syncTarget(match, key));
        external(q) = external(q) + getv(actKeys, actVals, key);
    end
end
rates = visits' * external;
if ~all(isfinite(rates)) || any(rates < -1e-10)
    error('LINE:unsupported:Numerical', '%s', 'Marked network traffic equations produced invalid rates.');
end
rates = max(rates, 0);
isClocked = ismember(qnames, clockQ);
if any(rates(:)' <= 0 & isClocked)
    error('LINE:unsupported:Initial', '%s', 'A PH station with no arrivals can retain an initial-dependent idle phase.');
end
means = zeros(count, 1);
for i = 1:count
    c = find(strcmp(clockQ, qnames{i}), 1);
    if ~isempty(c)
        means(i) = clocks(c).mean;
    else
        means(i) = 1 / agents(queues(i)).queue_info.service_rate;
    end
end
servers = zeros(count, 1);
for i = 1:count
    servers(i) = agents(queues(i)).queue_info.servers;
end
if any(rates(:) .* means >= servers * (1 - 1e-12))
    error('LINE:unsupported:Stability', '%s', 'A marked network queue is unstable or critically loaded.');
end
maxPhases = opts.max_phases;
agentCol = cell(count, 1); QLen = zeros(count, 1); Util = zeros(count, 1); Busy = zeros(count, 1);
RespT = zeros(count, 1);
stationFits = cell(1, count);
% keyed by queue name as Python's dict: a struct field would refuse a name
% starting with '_' or longer than namelengthmax
nativeScales = containers.Map('KeyType', 'char', 'ValueType', 'any');
feedbackRates = cell(1, count);
for j = 1:count
    inputs = {}; labels = {};
    fbKeys = {}; fbVals = [];
    for s = 1:numel(streams)
        st = streams(s);
        n = size(st.d0, 1);
        nm = numel(st.marks);
        prob = zeros(1, nm); rate = zeros(1, nm);
        for k = 1:nm
            key = [st.src '.' st.marks{k}];
            prob(k) = visits(strcmp(qnames, syncTarget(match, key)), j);
            rate(k) = getv(actKeys, actVals, key);
        end
        if any(prob < -1e-10)
            error('LINE:unsupported:Numerical', '%s', 'Marked network produced a negative visit count.');
        end
        excess = max(0, prob - 1) .* rate;
        for k = 1:nm
            if excess(k) > 0
                fbKeys{end+1} = [st.src '.' st.marks{k}]; fbVals(end+1) = excess(k); %#ok<AGROW>
            end
        end
        clipped = max(0, min(1, prob));
        kept = cell(1, nm);
        anyPos = false;
        hidden = zeros(n); visible = zeros(n);
        for k = 1:nm
            kept{k} = clipped(k) * st.marked{k} + excess(k) * eye(n);
            anyPos = anyPos || any(kept{k}(:) > 0);
            hidden = hidden + (1 - clipped(k)) * st.marked{k};
            visible = visible + kept{k};
        end
        if ~anyPos
            continue
        end
        inputs{end+1} = [{st.d0 + hidden - sum(excess) * eye(n), visible}, kept]; %#ok<AGROW>
        for k = 1:nm
            labels{end+1} = [st.src '.' st.marks{k}]; %#ok<AGROW>
        end
    end
    if isempty(fbKeys)
        feedbackRates{j} = containers.Map('KeyType', 'char', 'ValueType', 'double');
    else
        feedbackRates{j} = containers.Map(fbKeys, num2cell(fbVals));
    end
    if isempty(inputs) || rates(j) <= 0
        qlen = 0.0;
        stationFits{j} = [];
        nativeScales(qnames{j}) = [];
    else
        order = 1;
        for k = 1:numel(inputs), order = order * size(inputs{k}{1}, 1); end
        selected = opts.traffic_method;
        if strcmp(selected, 'auto')
            if order <= min(64, maxPhases)
                selected = 'exact';
            elseif numel(inputs) > 1
                selected = 'interpos';
            else
                selected = 'compress';
            end
        end
        materialize = order * order * (numel(labels) + 2) * 8 <= 32 * 1024 * 1024;
        aggregate = [];
        if materialize
            aggregate = inputs{1};
            for k = 2:numel(inputs)
                aggregate = mmap_super(aggregate, inputs{k}, 'default');
            end
        end
        fit = [];
        if ~strcmp(selected, 'exact')
            desc = struct('streams', {inputs}, 'marks', {labels});
            f = lal_traffic_fit(desc, aggregate, selected, opts.compress_method, opts.fit_time, opts.fit_tolerance);
            fit = struct('method', selected, 'marks', {labels}, 'original_rates', f.before_rate, ...
                'fitted_rates', f.after_rate, 'original_count_covariance', f.before_cov, ...
                'fitted_count_covariance', f.after_cov, 'rate_error', f.rate_error, ...
                'count_covariance_error', f.covariance_error, 'fit_time', opts.fit_time, ...
                'fit_tolerance', opts.fit_tolerance);
            aggregate = f.fitted;
        end
        if isempty(aggregate) || size(aggregate{1}, 1) > maxPhases
            error('LINE:unsupported:StateSpace', '%s', 'A marked station exceeds the phase limit.');
        end
        c = find(strcmp(clockQ, qnames{j}), 1);
        if ~isempty(c) && size(aggregate{1}, 1) * numel(agents(clocks(c).agent).states) > maxPhases
            error('LINE:unsupported:StateSpace', '%s', 'A marked MAP/PH station exceeds the phase limit.');
        end
        if isempty(fit)
            fittedRate = rates(j);
        else
            fittedRate = sum(fit.fitted_rates);
        end
        if fittedRate * means(j) >= servers(j) * (1 - 1e-12)
            error('LINE:unsupported:Stability', '%s', 'A fitted marked station is unstable.');
        end
        if ~isempty(c)
            serviceScale = max(abs(clocks(c).T(:)));
        else
            serviceScale = agents(queues(j)).queue_info.service_rate;
        end
        nativeScale = max([max(abs(aggregate{1}(:))), max(abs(aggregate{2}(:))), serviceScale]);
        if ~isfinite(nativeScale) || nativeScale <= 0
            error('LINE:unsupported:Numerical', '%s', 'Marked station has an invalid time scale.');
        end
        nativeScales(qnames{j}) = nativeScale;
        network = Network('LAL_Marked_Station');
        nsrc = Source(network, 'Source');
        node = Queue(network, 'Queue', SchedStrategy.FCFS);
        nsink = Sink(network, 'Sink');
        node.setNumberOfServers(servers(j));
        job = OpenClass(network, 'Class');
        nsrc.setArrival(job, MAP(aggregate{1} / nativeScale, aggregate{2} / nativeScale));
        if ~isempty(c)
            node.setService(job, PH(clocks(c).alpha, clocks(c).T / nativeScale));
        else
            node.setService(job, Exp(agents(queues(j)).queue_info.service_rate / nativeScale));
        end
        network.link(Network.serialRouting(nsrc, node, nsink));
        nopts = SolverMAM.defaultOptions();
        nopts.method = 'dec.source';
        nopts.tol = opts.tol;
        nopts.iter_max = opts.max_iter;
        nopts.verbose = opts.verbose;
        nopts.config.space_max = maxPhases;
        avg = lal_mam_native_avg_table(network, nopts);
        nativeRow = strcmp(cellstr(string(avg.Station)), 'Queue');
        qlen = avg.QLen(nativeRow);
        if ~isfinite(qlen) || qlen < 0
            error('LINE:unsupported:Numerical', '%s', 'Marked station decomposition returned invalid queue length.');
        end
        nativeThroughput = avg.Tput(nativeRow) * nativeScale;
        throughputScale = max(abs(fittedRate), realmin);
        if ~isfinite(nativeThroughput) || abs(nativeThroughput - fittedRate) > 1e-6 * throughputScale
            error('LINE:unsupported:Numerical', '%s', 'Native MAM station did not preserve the fitted traffic rate.');
        end
        stationFits{j} = fit;
    end
    agentCol{j} = qnames{j};
    QLen(j) = qlen;
    Util(j) = rates(j) * means(j) / servers(j);
    if servers(j) == 1
        Busy(j) = Util(j);
    else
        Busy(j) = NaN;
    end
    if rates(j) > 0
        RespT(j) = qlen / rates(j);
    else
        RespT(j) = NaN;
    end
end
queueTable = table(agentCol, QLen, Busy, Util, rates, rates, RespT, ...
    'VariableNames', {'Agent', 'QLen', 'Busy', 'Util', 'ArvR', 'Tput', 'RespT'});
clockAgents = {clocks.agentName};
sAgent = {}; sState = {}; sProb = [];
for a = 1:numel(agents)
    name = agents(a).name;
    s = find(strcmp(srcNames, name), 1);
    if ~isempty(s)
        for k = 1:numel(agents(a).states)
            sAgent{end+1, 1} = name; sState{end+1, 1} = agents(a).states{k}; sProb(end+1, 1) = srcDist{s}(k); %#ok<AGROW>
        end
    elseif any(strcmp(qnames, name))
        sAgent{end+1, 1} = name; sState{end+1, 1} = 'unavailable'; sProb(end+1, 1) = NaN; %#ok<AGROW>
    else
        clk = clocks(find(strcmp(clockAgents, name), 1));
        util = rates(strcmp(qnames, clk.qname)) * clk.mean;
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
for j = 1:count
    c = find(strcmp(clockQ, qnames{j}), 1);
    if ~isempty(c)
        clk = clocks(c);
        for r = 1:numel(clk.routes)
            [actKeys, actVals] = put(actKeys, actVals, [clk.agentName '.' clk.routes(r).action], ...
                rates(j) * clk.routes(r).probability);
        end
        cag = agents(clk.agent);
        reward = zeros(numel(cag.states), 1);
        for t = 1:numel(cag.transitions)
            if strcmp(cag.transitions(t).action, '_phase')
                k = find(strcmp(cag.states, cag.transitions(t).source), 1);
                reward(k) = reward(k) + cag.transitions(t).value;
            end
        end
        [actKeys, actVals] = put(actKeys, actVals, [clk.agentName '._phase'], ...
            rates(j) * means(j) * clk.busy_phases * reward);
    else
        rt = agents(queues(j)).queue_info.routes;
        for k = 1:numel(rt.labels)
            [actKeys, actVals] = put(actKeys, actVals, [qnames{j} '.' rt.labels{k}], rates(j) * rt.probs(k));
        end
    end
end
labels = activeLabels(agents);
tputs = zeros(numel(labels), 1);
for k = 1:numel(labels)
    tputs(k) = getv(actKeys, actVals, labels{k});
end
truncated = logical(truncated);
prov = struct('method', 'marked.thinning', 'exact', false, 'truncated', truncated);
[stateTable, actionTable] = lal_mam_tables(sAgent, sState, sProb, labels, tputs, prov);
qprov = prov; qprov.fallback_reason = [];
queueTable.Properties.UserData = qprov;
residual = norm(rates - external - routing' * rates, inf);
res = struct('state_table', stateTable, 'action_table', actionTable, 'queue_measures', queueTable, ...
    'residual', residual, 'truncated', truncated, 'exact', false);
res.method = 'marked.thinning';
res.fallback_reason = [];
res.native_method = 'dec.source';
res.approximation = ['Visit thinning ignores queue-induced changes to source correlations and network delays; ' ...
    'visits beyond the first are approximated as independent Poisson events.'];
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
% Expected visits of a mark beyond the first are clipped from the marked
% stream and re-injected as independent Poisson traffic; name them so the
% fidelity report shows how much of each station's input lost correlation.
excessMap = containers.Map('KeyType', 'char', 'ValueType', 'any');
excessOrder = {};
total = 0;
for j = 1:count
    if feedbackRates{j}.Count > 0
        excessMap(qnames{j}) = feedbackRates{j};
        excessOrder{end+1} = qnames{j}; %#ok<AGROW>
        v = cell2mat(values(feedbackRates{j}));
        total = total + sum(v);
    end
end
res.poissonised_visit_excess = excessMap;
if ~isempty(excessOrder)
    res.approximation = [res.approximation sprintf(' Poissonised visit excess (rate %s in total) at: ', ...
        lal_mam_g(total, '.6g')) strjoin(excessOrder, ', ') '.'];
end
res.residual_kind = 'traffic_balance';
res.converged = [];
res.native_internal_fitting = 'not exposed by native dec.source';
res.routing = routing;
res.queue_rates = rates;
res.native_time_scales = nativeScales;
res.traffic = struct('method', 'marked.thinning', 'exact', false, 'visits', visits, ...
    'stations', {qnames}, 'station_fits', {stationFits}, 'feedback_poisson_rates', {feedbackRates}, ...
    'poissonised_visit_excess', excessMap);
end

function t = syncTarget(match, key)
t = match.syncTargets{find(strcmp(match.syncKeys, key), 1)};
end

function v = getv(keys, vals, key)
v = vals(find(strcmp(keys, key), 1));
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
