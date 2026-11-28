function res = lal_infinite_qbd_solve(snapshot, maxPhases, maxStates, levelName, maxIter, tol, truncated)
% RES = LAL_INFINITE_QBD_SOLVE(SNAPSHOT, MAXPHASES, MAXSTATES, LEVELNAME, MAXITER, TOL, TRUNCATED)
%
% Matrix-geometric analysis of one structured unbounded LAL queue (MATLAB
% port of solver_mam.lal_infinite_qbd.solve_composition). SNAPSHOT is the
% model record of the Composition; the unbounded queue's template states
% n_0..n_{c+1} end with a finite sentinel, and the level before it is
% homogeneous because all servers are busy from there onwards.
%
% RES has the fields of lal_qbd_solve with method 'infiniteqbd', plus
% rate_matrix, rate_matrix_residual, spectral_radius, drift,
% tail_probability and mean_level. The queue's state rows list the explicit
% levels n_0..n_{N-1} and the exact matrix-geometric tail n_ge_N.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 4, levelName = []; end
if nargin < 5 || isempty(maxIter), maxIter = 100; end
if nargin < 6 || isempty(tol), tol = 1e-4; end
if nargin < 7, truncated = false; end
agents = snapshot.agents;
nA = numel(agents);
ub = find([agents.unbounded_queue]);
if numel(ub) ~= 1 || (~isempty(levelName) && ~strcmp(levelName, agents(ub(1)).name))
    error('LINE:unsupported:Model', '%s', 'Infinite QBD requires exactly one selected unbounded queue.');
end
pos = ub;
qname = agents(pos).name;
nst = arrayfun(@(a) numel(a.states), agents);
phaseAgents = setdiff(1:nA, pos);
m = prod(nst(phaseAgents));
threshold = nst(pos) - 2;
if ~poslimit(maxPhases) || ~poslimit(maxStates)
    error('LINE:input:Option', '%s', 'lal_max_phases and lal_max_states must be positive integers');
end
if ~(isnumeric(maxIter) && isscalar(maxIter) && ~islogical(maxIter) && maxIter > 0 && maxIter == round(maxIter)) ...
        || ~isfinite(tol) || tol <= 0
    error('LINE:input:Option', '%s', 'max_iter and tol must be positive');
end
if m > maxPhases || (threshold + 2) * m > maxStates
    error('LINE:unsupported:StateSpace', '%s', 'Infinite QBD exceeds the phase or boundary-state limit.');
end
if 8 * (threshold + 2) * m * m * 5 > 256 * 1024 * 1024
    error('LINE:unsupported:StateSpace', '%s', 'Infinite QBD block storage exceeds 256 MiB.');
end
phases = lal_cartesian(nst(phaseAgents));
strides = lal_mam_strides(nst(phaseAgents));
K = lal_event_kernel(lal_mam_template(snapshot));
labels = K.labels;
nL = numel(labels);
count = threshold + 1;
if 8 * (5 * (count + 1) * m * m + nL * count * m) > 256 * 1024 * 1024
    error('LINE:unsupported:StateSpace', '%s', 'Infinite QBD block and reward storage exceeds 256 MiB.');
end
D = zeros(m, m, count); U = zeros(m, m, count); W = zeros(m, m, count);
rewards = zeros(count, m, nL);
ef = []; et = [];
eventCount = 0;
% Include the blocked sentinel only for a conservative irreducibility test.
for n = 1:count + 1
    for i = 1:m
        s = zeros(1, nA);
        s(phaseAgents) = phases(i, :);
        s(pos) = n;
        [T, Lb, R] = K.outgoing(s, []);
        for e = 1:numel(R)
            eventCount = eventCount + 1;
            if eventCount > 5000000
                error('LINE:unsupported:StateSpace', '%s', 'Infinite QBD exceeds the event-branch limit.');
            end
            if R(e) <= 0, continue; end
            dest = T(e, pos);
            delta = dest - n;
            if abs(delta) > 1
                error('LINE:unsupported:Model', '%s', 'Infinite QBD requires level jumps of at most one.');
            end
            j = 1 + (T(e, phaseAgents) - 1) * strides';
            if dest ~= n || j ~= i
                ef(end+1, 1) = (n - 1) * m + i; %#ok<AGROW>
                et(end+1, 1) = (dest - 1) * m + j; %#ok<AGROW>
            end
            if n == count + 1, continue; end
            rewards(n, i, Lb(e)) = rewards(n, i, Lb(e)) + R(e);
            if delta == 0
                if i ~= j, D(i, j, n) = D(i, j, n) + R(e); end
            elseif delta == 1
                U(i, j, n) = U(i, j, n) + R(e);
            else
                W(i, j, n) = W(i, j, n) + R(e);
            end
        end
    end
    if n <= count
        Dn = D(:, :, n);
        Dn(1:m+1:end) = -(sum(D(:, :, n), 2) + sum(U(:, :, n), 2) + sum(W(:, :, n), 2));
        D(:, :, n) = Dn;
    end
end
G = sparse(ef, et, 1, (count + 1) * m, (count + 1) * m);
if ~lal_mam_unique_closed_class(G)
    error('LINE:unsupported:Model', '%s', 'Infinite QBD requires a unique closed boundary/phase class.');
end
B = W(:, :, count); L = D(:, :, count); F = U(:, :, count);
phaseGen = B + L + F;
pg = double(phaseGen > 0); pg(1:m+1:end) = 0;
if ~lal_mam_unique_closed_class(pg)
    error('LINE:unsupported:Model', '%s', 'Infinite QBD requires a unique closed homogeneous phase class.');
end
theta = reshape(lal_mam_stationary_generator(phaseGen), 1, []);
drift = theta * (F - B) * ones(m, 1);
rateScale = max([realmin, max(-diag(L)), norm(F, inf), norm(B, inf)]);
if drift >= -1e-12 * rateScale
    error('LINE:unsupported:Stability', 'Infinite QBD is unstable or critically loaded (drift %s).', lal_mam_g(drift));
end
w = warning('off', 'MATLAB:singularMatrix');
w2 = warning('off', 'MATLAB:nearlySingularMatrix');
cleaner = onCleanup(@() warning([w, w2])); %#ok<NASGU>
R = qbd_R_logred(B, L, F, maxIter);
Rres = norm(F + R * L + R * R * B, inf);
rho = max(abs(eig(R)));
scale = max([realmin, norm(F, inf), norm(L, inf), norm(B, inf)]);
if ~all(isfinite(R(:))) || min(R(:)) < -1e-10 || rho >= 1 || Rres > 1e-8 * scale
    error('LINE:unsupported:Numerical', '%s', 'Infinite QBD rate matrix failed stability or residual checks.');
end
R = max(R, 0);
[Z, sing] = lal_mam_linsolve(eye(m) - R, eye(m));
if sing, singularError(); end
schur = D;
schur(:, :, count) = schur(:, :, count) + R * B;
ratios = zeros(m, m, max(threshold, 0));
for n = threshold:-1:1
    [X, sing] = lal_mam_linsolve(schur(:, :, n + 1), -U(:, :, n), 'right');
    if sing, singularError(); end
    ratios(:, :, n) = X;
    schur(:, :, n) = schur(:, :, n) + X * W(:, :, n + 1);
end
bnd = zeros(count, m);
bnd(1, :) = reshape(lal_mam_stationary_generator(schur(:, :, 1)), 1, []);
for n = 1:threshold
    bnd(n + 1, :) = bnd(n, :) * ratios(:, :, n);
end
e = ones(m, 1);
bnd = bnd / (sum(sum(bnd(1:end-1, :))) + bnd(end, :) * Z * e);
if ~all(isfinite(bnd(:))) || min(bnd(:)) < -1e-10
    error('LINE:unsupported:Numerical', '%s', 'Infinite QBD produced invalid probabilities.');
end
bnd = max(bnd, 0);
bnd = bnd / (sum(sum(bnd(1:end-1, :))) + bnd(end, :) * Z * e);
residual = 0;
for n = 1:count
    row = bnd(n, :) * D(:, :, n);
    if n > 1, row = row + bnd(n - 1, :) * U(:, :, n - 1); end
    if n < count
        row = row + bnd(n + 1, :) * W(:, :, n + 1);
    else
        row = row + (bnd(n, :) * R) * B;
    end
    residual = residual + sum(abs(row));
end
if residual > 1e-8 * scale
    error('LINE:unsupported:Numerical', '%s', 'Infinite QBD boundary residual is too large.');
end
phaseMarg = sum(bnd(1:end-1, :), 1) + bnd(end, :) * Z;
rates = zeros(nL, 1);
for k = 1:nL
    rw = rewards(:, :, k);
    rates(k) = sum(sum(bnd(1:end-1, :) .* rw(1:end-1, :))) + (bnd(end, :) * Z) * rw(end, :)';
end
% Display explicit levels until the remaining exact matrix-geometric tail
% is tiny, or until the presentation limit is reached.
vectors = bnd;
limit = min(1000, max(threshold + 1, floor(maxStates / m) - 1));
while size(vectors, 1) < limit
    nxt = vectors(end, :) * R;
    if nxt * Z * e < 1e-10
        break
    end
    vectors(end+1, :) = nxt; %#ok<AGROW>
end
tail = vectors(end, :) * R * Z * e;
agentCol = {}; stateCol = {}; probCol = [];
for a = 1:nA
    if a == pos
        for n = 1:size(vectors, 1)
            agentCol{end+1, 1} = qname; stateCol{end+1, 1} = sprintf('n_%d', n - 1); %#ok<AGROW>
            probCol(end+1, 1) = sum(vectors(n, :)); %#ok<AGROW>
        end
        agentCol{end+1, 1} = qname; stateCol{end+1, 1} = sprintf('n_ge_%d', size(vectors, 1)); %#ok<AGROW>
        probCol(end+1, 1) = tail; %#ok<AGROW>
    else
        p = find(phaseAgents == a);
        for s = 1:nst(a)
            agentCol{end+1, 1} = agents(a).name; stateCol{end+1, 1} = agents(a).states{s}; %#ok<AGROW>
            probCol(end+1, 1) = sum(phaseMarg(phases(:, p) == s)); %#ok<AGROW>
        end
    end
end
truncated = logical(truncated);
prov = struct('method', 'infiniteqbd', 'exact', ~truncated, 'truncated', truncated, 'level_tail', tail);
[stateTable, actionTable] = lal_mam_tables(agentCol, stateCol, probCol, labels, rates, prov);
res = struct('state_table', stateTable, 'action_table', actionTable, 'level_probabilities', vectors, ...
    'phase_states', phases, 'level_agent', qname, 'residual', residual, ...
    'truncated', truncated, 'exact', ~truncated, 'method', 'infiniteqbd');
res.traffic = [];
res.rate_matrix = R;
res.rate_matrix_residual = Rres;
res.spectral_radius = rho;
res.drift = drift;
res.tail_probability = tail;
res.mean_level = sum((0:count - 2)' .* sum(bnd(1:end-1, :), 2)) + threshold * (bnd(end, :) * Z * e) ...
    + bnd(end, :) * R * Z * Z * e;
if 8 * m * m * (nL + 2) <= 32 * 1024 * 1024
    res.traffic = lal_traffic_offered(snapshot, qname);
end
end

function singularError()
error('LINE:unsupported:Numerical', '%s', 'Infinite QBD matrix solution is singular.');
end

function tf = poslimit(x)
tf = isnumeric(x) && isscalar(x) && ~islogical(x) && x > 0 && (isinf(x) || x == round(x));
end
