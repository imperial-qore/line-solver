function result = lal_meanfield_solve(snapshot, tol, maxIter, damping)
% RESULT = LAL_MEANFIELD_SOLVE(SNAPSHOT, TOL, MAXITER, DAMPING)
%
% Finite LAL mean-field approximation for general atomic synchronizations
% (port of line_solver.solvers.solver_ag.lal_meanfield.solve_composition).
% Joint agent states are approximated by independent local marginals; event
% rates are averaged over the other participants, retaining local state
% dependence and the declared minimum rule. This is not an RCAT certificate.
%
% RESULT fields: stateTable, actionTable, iterations, converged, residual,
% diagnostics, method ('meanfield'), exact (false).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 4, damping = 0.5; end
lal_validate_model(snapshot, false);
if ~(isscalar(tol) && isfinite(tol) && tol > 0) || ~(isscalar(maxIter) && maxIter == round(maxIter) && maxIter > 0)
    line_error('LINE:input:Argument', mfilename, 'Mean-field tolerance and maximum iterations must be positive');
end
agents = snapshot.agents;
names = {agents.name};
nA = numel(agents);
K = lal_event_kernel(snapshot);
labels = K.labels;
syncActive = arrayfun(@(x) x.active, snapshot.syncs, 'UniformOutput', false);
minMembers = {};
for m = 1:numel(snapshot.min_syncs)
    minMembers = [minMembers, reshape(snapshot.min_syncs(m).active, 1, [])]; %#ok<AGROW>
end
evLabels = {};
evActive = {};
evPassive = {};
for k = 1:nA
    for lab = lal_ag_active_labels(agents(k))
        key = [names{k} '.' lab{1}];
        if any(strcmp(minMembers, key))
            continue
        end
        passive = {};
        s = find(strcmp(syncActive, key), 1);
        if ~isempty(s)
            for p = 1:numel(snapshot.syncs(s).passives)
                passive{end+1} = endpointBlock(agents, names, snapshot.syncs(s).passives{p}, 'passive'); %#ok<AGROW>
            end
        end
        [evLabels, evActive, evPassive] = putEvent(evLabels, evActive, evPassive, key, ...
            {endpointBlock(agents, names, key, 'active')}, passive);
    end
end
for m = 1:numel(snapshot.min_syncs)
    act = snapshot.min_syncs(m).active;
    pas = snapshot.min_syncs(m).passives;
    ab = cell(1, numel(act));
    for e = 1:numel(act)
        ab{e} = endpointBlock(agents, names, act{e}, 'active');
    end
    pb = cell(1, numel(pas));
    for e = 1:numel(pas)
        pb{e} = endpointBlock(agents, names, pas{e}, 'passive');
    end
    [evLabels, evActive, evPassive] = putEvent(evLabels, evActive, evPassive, act{1}, ab, pb);
end
events = struct('labels', {evLabels}, 'active', {evActive}, 'passive', {evPassive});

marginals = cell(1, nA);
for k = 1:nA
    n = numel(agents(k).states);
    marginals{k} = ones(1, n) / n;
end
converged = false;
residual = Inf;
iteration = 0;
for iteration = 1:maxIter
    updated = localSolve(agents, labels, events, marginals);
    residual = 0;
    for k = 1:nA
        residual = max(residual, sum(abs(updated{k} - marginals{k})));
    end
    if residual <= tol
        converged = true;
        break
    end
    for k = 1:nA
        marginals{k} = (1 - damping) * marginals{k} + damping * updated{k};
    end
end
[~, tput] = localSolve(agents, labels, events, marginals);
stateTable = lal_ag_state_table(agents, marginals);
actionTable = table(reshape(labels, [], 1), reshape(tput, [], 1), 'VariableNames', {'Action', 'Throughput'});
prov = struct('method', 'meanfield', 'exact', false, 'converged', converged, ...
    'fixed_point_residual', residual, 'product_form_certified', false);
stateTable.Properties.UserData = prov;
actionTable.Properties.UserData = prov;
diagnostics = struct('product_form_certified', false, 'fixed_point_residual', residual, ...
    'approximation', 'independent local marginals', 'damping', damping, ...
    'certificate_reason', 'Mean-field independence is an approximation, not an RCAT proof.');
result = struct('stateTable', stateTable, 'actionTable', actionTable, 'iterations', iteration, ...
    'converged', converged, 'residual', residual, 'diagnostics', diagnostics, ...
    'method', 'meanfield', 'exact', false);
end

function [L, A, P] = putEvent(L, A, P, key, active, passive)
% dict assignment: a later declaration replaces an earlier one in place
k = find(strcmp(L, key), 1);
if isempty(k)
    k = numel(L) + 1;
    L{k} = key;
end
A{k} = active;
P{k} = passive;
end

function b = endpointBlock(agents, names, key, role)
% struct(i, totals, probability) of an endpoint 'Agent.action' in ROLE
[owner, action] = lal_ag_endpoint(key);
i = find(strcmp(names, owner), 1);
M = lal_ag_block(agents(i), action, role);
totals = sum(M, 2);
prob = zeros(size(M));
pos = totals > 0;
prob(pos, :) = M(pos, :) ./ totals(pos);
b = struct('i', i, 'totals', reshape(totals, 1, []), 'probability', prob);
end

function [updated, tput] = localSolve(agents, labels, events, marginals)
nA = numel(agents);
blocks = cell(1, nA);
for k = 1:nA
    n = numel(agents(k).states);
    blocks{k} = zeros(n, n);
end
tput = zeros(1, numel(labels));
for e = 1:numel(labels)
    ev = find(strcmp(events.labels, labels{e}), 1);
    active = events.active{ev};
    passive = events.passive{ev};
    dists = cell(1, numel(active));
    for a = 1:numel(active)
        dists{a} = {active{a}.totals, marginals{active{a}.i}};
    end
    activeRate = lal_expected_min(dists);
    enabled = zeros(1, numel(passive));
    for p = 1:numel(passive)
        enabled(p) = sum(marginals{passive{p}.i}(passive{p}.totals > 0));
    end
    tput(e) = activeRate * prod(enabled);
    for a = 1:numel(active)
        others = dists([1:a-1, a+1:numel(dists)]);
        factors = zeros(numel(active{a}.totals), 1);
        for s = 1:numel(active{a}.totals)
            factors(s) = lal_expected_min(others, active{a}.totals(s));
        end
        blocks{active{a}.i} = blocks{active{a}.i} + factors * prod(enabled) .* active{a}.probability;
    end
    for p = 1:numel(passive)
        otherEnabled = prod(enabled([1:p-1, p+1:numel(enabled)]));
        factors = double(reshape(passive{p}.totals, [], 1) > 0) * activeRate * otherEnabled;
        blocks{passive{p}.i} = blocks{passive{p}.i} + factors .* passive{p}.probability;
    end
end
updated = cell(1, nA);
for k = 1:nA
    off = blocks{k};
    off(1:size(off, 1)+1:end) = 0;
    if lal_scc_count(off) ~= 1
        line_error('LINE:unsupported:ReducibleCTMC', mfilename, ['Mean-field local chain for %s is reducible; ' ...
            'the stationary approximation is not uniquely determined.'], agents(k).name);
    end
    updated{k} = lal_ag_ctmc_pi(off - diag(sum(off, 2)));
end
end
