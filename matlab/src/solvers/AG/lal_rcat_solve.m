function result = lal_rcat_solve(original, tol, maxIter, method)
% RESULT = LAL_RCAT_SOLVE(SNAPSHOT, TOL, MAXITER, METHOD)
%
% Finite-agent RCAT reversed-rate fixed point of a LAL model record (port of
% line_solver.solvers.solver_ag.lal_rcat.solve_composition). METHOD is
% 'inap' or 'inaprc'. Every isolated agent carries its local transitions,
% its own synchronized active transitions, and each passive kernel it takes
% part in scaled by the action's current reversed rate. The result is an
% approximation unless further product-form conditions are established (see
% lal_rcat_certify_result). Passive actions must be enabled in every state.
%
% RESULT fields: stateTable, actionTable, reversedRates, rcatResidual,
% iterations, converged, method, exact (false), diagnostics.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
lal_validate_model(original, false);
if ~any(strcmp(method, {'inap', 'inaprc'}))
    line_error('LINE:input:Argument', mfilename, 'finite LAL RCAT method must be inap or inaprc');
end
[ok, reason] = lal_rcat_structural_support(original, method);
if ~ok
    line_error('LINE:unsupported:Synchronization', mfilename, '%s', reason);
end
[snapshot, transformations] = lal_rcat_lower_minimum(original);
[renFrom, renTo] = lal_ag_renames(transformations);
if ~(isscalar(tol) && isfinite(tol) && tol > 0) || ~(isscalar(maxIter) && maxIter == round(maxIter) && maxIter > 0)
    line_error('LINE:input:Argument', mfilename, 'RCAT tolerance and maximum iterations must be positive');
end
agents = snapshot.agents;
names = {agents.name};
nA = numel(agents);
activeSynced = arrayfun(@(x) x.active, snapshot.syncs, 'UniformOutput', false);
local = cell(1, nA);
for k = 1:nA
    n = numel(agents(k).states);
    local{k} = zeros(n, n);
    t = agents(k).transitions;
    for q = 1:numel(t)
        if strcmp(t(q).role, 'active') && ~any(strcmp(activeSynced, [names{k} '.' t(q).action]))
            i = find(strcmp(agents(k).states, t(q).source), 1);
            j = find(strcmp(agents(k).states, t(q).target), 1);
            local{k}(i, j) = local{k}(i, j) + t(q).value;
        end
    end
end
nS = numel(snapshot.syncs);
actions = struct('ai', cell(1, nS), 'partners', [], 'active', [], 'label', []);
for s = 1:nS
    [aname, alabel] = lal_ag_endpoint(snapshot.syncs(s).active);
    ai = find(strcmp(names, aname), 1);
    partners = snapshot.syncs(s).passives;
    pm = struct('pi', cell(1, numel(partners)), 'matrix', []);
    for p = 1:numel(partners)
        [pname, plabel] = lal_ag_endpoint(partners{p});
        pidx = find(strcmp(names, pname), 1);
        M = lal_ag_block(agents(pidx), plabel, 'passive');
        totals = sum(M, 2);
        if any(totals <= 0)
            line_error('LINE:unsupported:Blocking', mfilename, '%s.%s must be enabled in every state.', pname, plabel);
        end
        pm(p).pi = pidx;
        pm(p).matrix = M ./ totals;
    end
    actions(s).ai = ai;
    actions(s).partners = pm;
    actions(s).active = lal_ag_block(agents(ai), alabel, 'active');
    actions(s).label = rename([aname '.' alabel]);
end

rates = ones(1, nS);
converged = nS == 0;
iterations = 0;
diff = 0;
marginals = stationary(rates);
if nS > 0
    for iterations = 1:maxIter
        newRates = zeros(1, nS);
        for s = 1:nS
            piA = marginals{actions(s).ai};
            incoming = piA * actions(s).active;
            if strcmp(method, 'inaprc')
                newRates(s) = sum(incoming);
            else
                valid = (sum(actions(s).active, 1) > 0) & (piA > 0) & (incoming > 0);
                if any(valid)
                    newRates(s) = mean(incoming(valid) ./ piA(valid));
                else
                    newRates(s) = 0;
                end
            end
        end
        nextMarginals = stationary(newRates);
        dpi = 0;
        for k = 1:nA
            dpi = max(dpi, sum(abs(nextMarginals{k} - marginals{k})));
        end
        diff = max(max(abs(newRates - rates)), dpi);
        rates = newRates;
        marginals = nextMarginals;
        if diff <= tol
            converged = true;
            break
        end
    end
end
residual = 0;
for s = 1:nS
    piA = marginals{actions(s).ai};
    residual = max(residual, norm(piA * actions(s).active - rates(s) * piA, 1));
end
actionDiagnostics = cell(1, nS);
for s = 1:nS
    piA = marginals{actions(s).ai};
    incoming = piA * actions(s).active;
    byState = NaN(size(incoming));
    pos = piA > 0;
    byState(pos) = incoming(pos) ./ piA(pos);
    if all(isfinite(byState))
        res = max(abs(byState - rates(s)));
    else
        res = Inf;
    end
    pnames = names([actions(s).partners.pi]);
    if numel(pnames) == 1
        single = pnames{1};
    else
        single = [];
    end
    actionDiagnostics{s} = struct('action', actions(s).label, 'active_agent', names{actions(s).ai}, ...
        'passive_agent', single, 'passive_agents', {pnames}, 'effective_rate', rates(s), ...
        'reversed_rates_by_state', byState, 'reversed_rate_residual', res);
end
autonomous = struct('agent', names, 'irreducible', false);
for k = 1:nA
    autonomous(k).irreducible = lal_scc_count(local{k}) == 1;
end
pairwise = true;
for s = 1:nS
    pairwise = pairwise && numel(actions(s).partners) == 1;
end
diagnostics = struct();
diagnostics.structural_conditions = struct('pairwise', pairwise, ...
    'passive_always_enabled', ok, 'isolated_agents_irreducible', ok);
diagnostics.transformations = transformations;
diagnostics.autonomous_irreducible = autonomous;
diagnostics.actions = actionDiagnostics;
diagnostics.fixed_point_change = diff;
diagnostics.product_form_certified = false;
diagnostics.certificate_reason = ['Numerical residuals alone do not establish all product-form ' ...
    'conditions or global uniqueness.'];

stateTable = lal_ag_state_table(agents, marginals);
rowLabels = {}; rowValues = [];
for k = 1:nA
    t = agents(k).transitions;
    for lab = lal_ag_active_labels(agents(k))
        v = 0;
        for q = 1:numel(t)
            if strcmp(t(q).role, 'active') && strcmp(t(q).action, lab{1})
                v = v + marginals{k}(strcmp(agents(k).states, t(q).source)) * t(q).value;
            end
        end
        rowLabels{end+1, 1} = rename([names{k} '.' lab{1}]); %#ok<AGROW>
        rowValues(end+1, 1) = v; %#ok<AGROW>
    end
end
K = lal_event_kernel(original);
labels = reshape(K.labels, [], 1);
tput = zeros(numel(labels), 1);
for e = 1:numel(labels)
    tput(e) = rowValues(find(strcmp(rowLabels, labels{e}), 1, 'last'));
end
actionTable = table(labels, tput, 'VariableNames', {'Action', 'Throughput'});
prov = struct('method', method, 'exact', false, 'converged', converged, 'rcat_residual', residual, ...
    'product_form_certified', false);
stateTable.Properties.UserData = prov;
actionTable.Properties.UserData = prov;
result = struct('stateTable', stateTable, 'actionTable', actionTable, 'reversedRates', rates, ...
    'rcatResidual', residual, 'iterations', iterations, 'converged', converged, ...
    'method', method, 'exact', false, 'diagnostics', diagnostics);

    function key = rename(key)
        r = find(strcmp(renFrom, key), 1);
        if ~isempty(r), key = renTo{r}; end
    end

    function out = stationary(x)
        out = cell(1, nA);
        for kk = 1:nA
            off = local{kk};
            for ss = 1:nS
                if actions(ss).ai == kk
                    off = off + actions(ss).active;
                end
                for pp = 1:numel(actions(ss).partners)
                    if actions(ss).partners(pp).pi == kk
                        off = off + x(ss) * actions(ss).partners(pp).matrix;
                    end
                end
            end
            off(1:size(off, 1)+1:end) = 0;
            if lal_scc_count(off) ~= 1
                line_error('LINE:unsupported:ReducibleCTMC', mfilename, ...
                    'SolverAG LAL %s requires an irreducible isolated agent; %s is reducible.', method, names{kk});
            end
            out{kk} = lal_ag_ctmc_pi(off - diag(sum(off, 2)));
        end
    end
end
