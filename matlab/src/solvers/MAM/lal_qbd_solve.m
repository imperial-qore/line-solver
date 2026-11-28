function res = lal_qbd_solve(snapshot, maxPhases, maxStates, levelName, truncated)
% RES = LAL_QBD_SOLVE(SNAPSHOT, MAXPHASES, MAXSTATES, LEVELNAME, TRUNCATED)
%
% Exact finite, level-dependent QBD analysis of a LAL model record (MATLAB
% port of solver_mam.lal_qbd.solve_composition). The level agent has states
% n_0..n_K; all other agents form the phase. Events come directly from the
% LAL event kernel, including observable self-events.
%
% RES fields: state_table, action_table, level_probabilities (levels x m),
% phase_states (m x (nA-1) local indices), level_agent, residual, truncated,
% exact, method ('finiteqbd'), traffic ([] or offered-traffic struct).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 4, levelName = []; end
if nargin < 5, truncated = false; end
[lv, reason] = lal_mam_structure(snapshot, maxPhases, maxStates, levelName);
if isempty(lv)
    error('LINE:unsupported:Model', '%s', reason);
end
agents = snapshot.agents;
nA = numel(agents);
nst = arrayfun(@(a) numel(a.states), agents);
phaseAgents = setdiff(1:nA, lv);
phases = lal_cartesian(nst(phaseAgents));
m = size(phases, 1);
levels = nst(lv);
strides = lal_mam_strides(nst(phaseAgents));
K = lal_event_kernel(snapshot);
L = numel(K.labels);
estimated = 8 * (5 * levels * m * m + L * levels * m);
if estimated > 256 * 1024 * 1024
    error('LINE:unsupported:StateSpace', '%s', 'Finite QBD block storage exceeds 256 MiB.');
end
D = zeros(m, m, levels); U = zeros(m, m, levels); W = zeros(m, m, levels);
rewards = zeros(levels, m, L);
eventCount = 0;
for n = 1:levels
    for i = 1:m
        s = zeros(1, nA);
        s(phaseAgents) = phases(i, :);
        s(lv) = n;
        [T, Lb, R] = K.outgoing(s, []);
        for e = 1:numel(R)
            eventCount = eventCount + 1;
            if eventCount > 5000000
                error('LINE:unsupported:StateSpace', '%s', 'Finite QBD exceeds the event-branch limit.');
            end
            if R(e) <= 0, continue; end
            delta = T(e, lv) - n;
            if abs(delta) > 1
                error('LINE:unsupported:Model', '%s', 'Finite QBD requires every event to change the level by at most one.');
            end
            j = 1 + (T(e, phaseAgents) - 1) * strides';
            rewards(n, i, Lb(e)) = rewards(n, i, Lb(e)) + R(e);
            if delta == 0
                if i ~= j
                    D(i, j, n) = D(i, j, n) + R(e);
                end
            elseif delta == 1
                U(i, j, n) = U(i, j, n) + R(e);
            else
                W(i, j, n) = W(i, j, n) + R(e);
            end
        end
    end
    Dn = D(:, :, n);
    Dn(1:m+1:end) = -(sum(D(:, :, n), 2) + sum(U(:, :, n), 2) + sum(W(:, :, n), 2));
    D(:, :, n) = Dn;
end
% One closed class gives a unique stationary distribution even if the
% Cartesian descriptor also contains transient states.
rows = []; cols = [];
for n = 1:levels
    blocks = {D(:, :, n), U(:, :, n), W(:, :, n)};
    tl = [n, n + 1, n - 1];
    for b = 1:3
        if tl(b) < 1 || tl(b) > levels, continue; end
        [ii, jj] = find(blocks{b} > 0);
        rows = [rows; (n - 1) * m + ii]; %#ok<AGROW>
        cols = [cols; (tl(b) - 1) * m + jj]; %#ok<AGROW>
    end
end
G = sparse(rows, cols, 1, levels * m, levels * m);
if ~lal_mam_unique_closed_class(G)
    error('LINE:unsupported:Model', '%s', ['Finite QBD requires a unique closed class; use SolverCTMC ', ...
        'for reducible models with multiple closed classes.']);
end
schur = D;
ratios = zeros(m, m, max(levels - 1, 0));
for n = levels - 1:-1:1
    [X, singular] = lal_mam_linsolve(schur(:, :, n + 1), -U(:, :, n), 'right');
    if singular
        error('LINE:unsupported:Numerical', '%s', 'Finite QBD block elimination failed due to a singular block.');
    end
    ratios(:, :, n) = X;
    schur(:, :, n) = schur(:, :, n) + X * W(:, :, n + 1);
end
P = zeros(levels, m);
P(1, :) = reshape(lal_mam_stationary_generator(schur(:, :, 1)), 1, []);
for n = 1:levels - 1
    P(n + 1, :) = P(n, :) * ratios(:, :, n);
end
if ~all(isfinite(P(:))) || min(P(:)) < -1e-10 || sum(P(:)) <= 0
    error('LINE:unsupported:Numerical', '%s', 'Finite QBD produced invalid stationary probabilities.');
end
P = max(P, 0);
P = P / sum(P(:));
residual = 0;
for n = 1:levels
    r = P(n, :) * D(:, :, n);
    if n > 1, r = r + P(n - 1, :) * U(:, :, n - 1); end
    if n < levels, r = r + P(n + 1, :) * W(:, :, n + 1); end
    residual = residual + sum(abs(r));
end
dg = zeros(1, levels);
for n = 1:levels, dg(n) = max(-diag(D(:, :, n))); end
scale = max(realmin, max(dg));
if residual > 1e-8 * scale
    error('LINE:unsupported:Numerical', 'Finite QBD residual %s is too large.', lal_mam_g(residual));
end
agentCol = {}; stateCol = {}; probCol = [];
for a = 1:nA
    for s = 1:nst(a)
        if a == lv
            p = sum(P(s, :));
        else
            pos = find(phaseAgents == a);
            p = sum(sum(P(:, phases(:, pos) == s)));
        end
        agentCol{end+1, 1} = agents(a).name; %#ok<AGROW>
        stateCol{end+1, 1} = agents(a).states{s}; %#ok<AGROW>
        probCol(end+1, 1) = p; %#ok<AGROW>
    end
end
tputs = zeros(L, 1);
for e = 1:L
    tputs(e) = sum(sum(P .* rewards(:, :, e)));
end
truncated = logical(truncated);
prov = struct('method', 'finiteqbd', 'exact', ~truncated, 'truncated', truncated);
[stateTable, actionTable] = lal_mam_tables(agentCol, stateCol, probCol, K.labels, tputs, prov);
traffic = [];
if 8 * m * m * (L + 2) <= 32 * 1024 * 1024
    traffic = lal_traffic_offered(snapshot, agents(lv).name);
end
res = struct('state_table', stateTable, 'action_table', actionTable, 'level_probabilities', P, ...
    'phase_states', phases, 'level_agent', agents(lv).name, 'residual', residual, ...
    'truncated', truncated, 'exact', ~truncated, 'method', 'finiteqbd');
res.traffic = traffic;
end
