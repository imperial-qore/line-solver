function res = lal_traffic_solve_reduced(comp, levelName, method, compressMethod, fitTime, fitTolerance, maxPhases, maxStates, maxIter, tol)
% RES = LAL_TRAFFIC_SOLVE_REDUCED(COMP, LEVELNAME, METHOD, COMPRESSMETHOD, FITTIME, FITTOLERANCE, MAXPHASES, MAXSTATES, MAXITER, TOL)
%
% Explicitly fit the independent offered streams of the Composition COMP,
% then solve the reduced QBD (MATLAB port of
% solver_mam.lal_traffic.solve_reduced). METHOD is 'compress' or 'interpos'.
%
% Original source phase probabilities and internal transition rates have no
% generally valid inverse mapping and are reported as unavailable (NaN):
% every row of every source (non-level) agent in state_table, every
% '<source>._phase' row of action_table, and any other label the reduced
% composition does not fire. Treat these NaNs as "not computed", never as
% zero; res.traffic.unavailable names them.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 9 || isempty(maxIter), maxIter = 100; end
if nargin < 10 || isempty(tol), tol = 1e-4; end
if ~isfinite(fitTime) || fitTime <= 0
    error('LINE:input:Option', '%s', 'lal_fit_time must be finite and positive');
end
if ~isfinite(fitTolerance) || fitTolerance < 0
    error('LINE:input:Option', '%s', 'lal_fit_tolerance must be finite and nonnegative');
end
snapshot = comp.getModel();
agents = snapshot.agents;
names = {agents.name};
others = find(~strcmp(names, levelName));
phaseOrder = 1;
labelCount = 0;
localBytes = 0;
for a = others
    tr = agents(a).transitions;
    acts = {tr(strcmp({tr.role}, 'active')).action};
    nact = numel(unique(acts));
    ns = numel(agents(a).states);
    phaseOrder = phaseOrder * ns;
    labelCount = labelCount + nact;
    localBytes = localBytes + ns^2 * (2 + nact) * 8;
end
materialize = phaseOrder * phaseOrder * (labelCount + 2) * 8 <= 32 * 1024 * 1024;
if strcmp(method, 'compress') && ~materialize
    refuse('The original offered MMAP exceeds the 32 MiB compression diagnostics limit; use interposition.');
end
if localBytes > 32 * 1024 * 1024 || labelCount > 64
    refuse('The individual offered streams or their mark statistics exceed the fit-diagnostics limit.');
end
traffic = lal_traffic_offered(snapshot, levelName, materialize);
if isempty(traffic)
    refuse('Traffic fitting requires independent marked sources synchronized only with the chosen level agent.');
end
original = [];
if materialize
    original = traffic.matrices;
end
fit = lal_traffic_fit(traffic, original, method, compressMethod, fitTime, fitTolerance);
fitted = fit.fitted;
levelBuilder = [];
for a = 1:numel(comp.agents)
    if strcmp(comp.agents{a}.name, levelName)
        levelBuilder = comp.agents{a};
        break
    end
end
syntheticName = '_MAMTraffic';
if any(strcmp(names, syntheticName))
    refuse('Agent name _MAMTraffic is reserved for reduced traffic analysis.');
end
nm = numel(traffic.marks);
marks = cell(nm, 2);
for i = 1:nm
    marks(i, :) = {sprintf('mark_%d', i - 1), fitted{i + 2}};
end
synthetic = LALRecords.mmap(syntheticName, fitted{1}, marks);
reduced = Composition(synthetic, levelBuilder);
for i = 1:nm
    reduced.synchronize(synthetic.action(sprintf('mark_%d', i - 1)), levelBuilder.action(traffic.targets{i}));
end
redSnap = reduced.getModel();
lvIdx = strcmp({redSnap.agents.name}, levelName);
if redSnap.agents(lvIdx).unbounded_queue
    res = lal_infinite_qbd_solve(redSnap, maxPhases, maxStates, levelName, maxIter, tol);
else
    res = lal_qbd_solve(redSnap, maxPhases, maxStates, levelName);
end
redLabels = res.action_table.Action;
redTput = res.action_table.Throughput;
markLabels = arrayfun(@(i) sprintf('%s.mark_%d', syntheticName, i - 1), 1:nm, 'UniformOutput', false);
valKeys = {}; valVals = [];
for k = 1:numel(redLabels)
    lab = redLabels{k};
    if strcmp(lab, [syntheticName '._phase']), continue; end
    mi = find(strcmp(markLabels, lab), 1);
    if ~isempty(mi), lab = traffic.marks{mi}; end
    idx = find(strcmp(valKeys, lab), 1);
    if isempty(idx)
        valKeys{end+1} = lab; valVals(end+1) = redTput(k); %#ok<AGROW>
    else
        valVals(idx) = redTput(k);
    end
end
K = lal_event_kernel(lal_mam_template(snapshot));
labels = K.labels;
tputs = nan(numel(labels), 1);
for k = 1:numel(labels)
    idx = find(strcmp(valKeys, labels{k}), 1);
    if ~isempty(idx), tputs(k) = valVals(idx); end
end
lvRows = strcmp(res.state_table.Agent, levelName);
agentCol = {}; stateCol = {}; probCol = [];
for a = 1:numel(agents)
    if strcmp(agents(a).name, levelName)
        agentCol = [agentCol; res.state_table.Agent(lvRows)]; %#ok<AGROW>
        stateCol = [stateCol; res.state_table.State(lvRows)]; %#ok<AGROW>
        probCol = [probCol; res.state_table.Probability(lvRows)]; %#ok<AGROW>
    else
        for s = 1:numel(agents(a).states)
            agentCol{end+1, 1} = agents(a).name; %#ok<AGROW>
            stateCol{end+1, 1} = agents(a).states{s}; %#ok<AGROW>
            probCol(end+1, 1) = NaN; %#ok<AGROW>
        end
    end
end
truncated = lal_mam_truncated(comp);
prov = res.state_table.Properties.UserData;
prov.exact = false;
prov.truncated = truncated;
prov.traffic_method = method;
prov.fit_time = fitTime;
prov.fit_tolerance = fitTolerance;
[res.state_table, res.action_table] = lal_mam_tables(agentCol, stateCol, probCol, labels, tputs, prov);
res.exact = false;
res.truncated = truncated;
compression = [];
if strcmp(method, 'compress'), compression = compressMethod; end
res.traffic = struct('kind', 'offered', 'method', method, 'compression', compression, 'feasible', true, ...
    'exact', false, 'marks', {traffic.marks}, 'original_matrices', {original}, ...
    'original_streams', {traffic.streams}, 'fitted_matrices', {fitted}, 'fit_time', fitTime, ...
    'fit_tolerance', fitTolerance, 'original_rates', fit.before_rate, 'fitted_rates', fit.after_rate, ...
    'original_count_covariance', fit.before_cov, 'fitted_count_covariance', fit.after_cov, ...
    'rate_error', fit.rate_error, 'count_covariance_error', fit.covariance_error, ...
    'unavailable', 'Original source phase probabilities and internal action throughputs.');
end

function refuse(msg)
error('LINE:unsupported:Model', '%s', msg);
end
