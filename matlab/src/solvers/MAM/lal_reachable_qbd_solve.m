function res = lal_reachable_qbd_solve(snapshot, maxPhases, maxStates, levelName, truncated)
% RES = LAL_REACHABLE_QBD_SOLVE(SNAPSHOT, MAXPHASES, MAXSTATES, LEVELNAME, TRUNCATED)
%
% Finite QBD blocks restricted to the states reachable from the LAL initial
% law (MATLAB port of solver_mam.lal_reachable_qbd.solve_composition). Each
% closed class reached from the initial law is solved by level-wise block
% elimination and weighted by its absorption probability.
%
% RES has the fields of lal_qbd_solve with method 'reachableqbd', plus
% reachable_states (count) and closed_class_weights (column vector).
% phase_states holds one row per reachable phase tuple (1-based local
% indices of the non-level agents), in order of discovery.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 4, levelName = []; end
if nargin < 5, truncated = false; end
[lv, reason] = lal_mam_structure(snapshot, Inf, Inf, levelName);
if isempty(lv)
    error('LINE:unsupported:Model', '%s', reason);
end
if ~poslimit(maxPhases) || ~poslimit(maxStates)
    error('LINE:input:Option', '%s', 'lal_max_phases and lal_max_states must be positive integers');
end
agents = snapshot.agents;
nA = numel(agents);
nLevels = numel(agents(lv).states);
K = lal_event_kernel(snapshot);
labels = K.labels;
nL = numel(labels);
choiceIdx = cell(1, nA); choiceP = cell(1, nA);
for a = 1:nA
    if isempty(agents(a).initial_distribution)
        choiceIdx{a} = find(strcmp(agents(a).states, agents(a).initial), 1);
        choiceP{a} = 1.0;
    else
        p = double(agents(a).initial_distribution);
        choiceIdx{a} = find(p > 0);
        choiceP{a} = p(p > 0);
    end
end
sizes = cellfun(@numel, choiceIdx);
if prod(sizes) > maxStates
    error('LINE:unsupported:StateSpace', '%s', 'Initial support exceeds the reachable QBD state limit.');
end
combos = lal_cartesian(sizes);
nInit = size(combos, 1);
states = zeros(nInit, nA);
initProb = ones(nInit, 1);
for r = 1:nInit
    for a = 1:nA
        states(r, a) = choiceIdx{a}(combos(r, a));
        initProb(r) = initProb(r) * choiceP{a}(combos(r, a));
    end
end
lookup = containers.Map('KeyType', 'char', 'ValueType', 'double');
for r = 1:nInit
    lookup(skey(states(r, :))) = r;
end
nStates = nInit;
eventRows = {};
ei = []; ej = []; ev = [];
eventCount = 0;
i = 0;
while i < nStates
    i = i + 1;
    s = states(i, :);
    [T, Lb, R] = K.outgoing(s, []);
    rowJ = []; rowL = []; rowR = [];
    for e = 1:numel(R)
        eventCount = eventCount + 1;
        if eventCount > 5000000
            error('LINE:unsupported:StateSpace', '%s', 'Reachable QBD exceeds the event-branch limit.');
        end
        if R(e) <= 0, continue; end
        t = T(e, :);
        if abs(t(lv) - s(lv)) > 1
            error('LINE:unsupported:Model', '%s', 'Reachable QBD requires level jumps of at most one.');
        end
        key = skey(t);
        if ~isKey(lookup, key)
            if nStates >= maxStates
                error('LINE:unsupported:StateSpace', '%s', 'Reachable QBD exceeds the state limit.');
            end
            nStates = nStates + 1;
            states(nStates, :) = t;
            lookup(key) = nStates;
        end
        j = lookup(key);
        rowJ(end+1) = j; rowL(end+1) = Lb(e); rowR(end+1) = R(e); %#ok<AGROW>
        if i ~= j
            ei(end+1) = i; ej(end+1) = j; ev(end+1) = R(e); %#ok<AGROW>
        end
    end
    eventRows{i} = struct('j', rowJ, 'label', rowL, 'rate', rowR); %#ok<AGROW>
end
states = states(1:nStates, :);
phaseAgents = setdiff(1:nA, lv);
[phaseRows, ~, phaseOf] = unique(states(:, phaseAgents), 'rows', 'stable');
if size(phaseRows, 1) > maxPhases
    error('LINE:unsupported:StateSpace', '%s', 'Reachable QBD exceeds the phase limit.');
end
graph = sparse(ei, ej, 1, nStates, nStates);
component = conncomp(digraph(double(graph ~= 0)), 'Type', 'strong');
count = max(component);
openClass = false(1, count);
cross = component(ei) ~= component(ej);
openClass(component(ei(cross))) = true;
closed = find(~openClass);
recurrent = ismember(component, closed);
transient = find(~recurrent);
initVec = zeros(nStates, 1);
initVec(1:nInit) = initProb;
weights = zeros(numel(closed), 1);
for k = 1:numel(closed)
    weights(k) = sum(initVec(component == closed(k)));
end
if ~isempty(transient)
    if numel(transient) * numel(closed) * 8 > 256 * 1024 * 1024
        error('LINE:unsupported:StateSpace', '%s', 'QBD absorption weights exceed the 256 MiB limit.');
    end
    off = sparse(ei, ej, ev, nStates, nStates);
    gen = off - spdiags(full(sum(off, 2)), 0, nStates, nStates);
    transQ = gen(transient, transient);
    for k = 1:numel(closed)
        members = component == closed(k);
        rates = full(sum(gen(transient, members), 2));
        w = warning('off', 'MATLAB:singularMatrix');
        w2 = warning('off', 'MATLAB:nearlySingularMatrix');
        pk = full(-transQ \ rates);
        warning(w); warning(w2);
        if ~all(isfinite(pk)) || any(pk < -1e-9) || any(pk > 1 + 1e-9)
            error('LINE:unsupported:Numerical', '%s', 'QBD absorption probabilities are numerically invalid.');
        end
        weights(k) = weights(k) + initVec(transient)' * pk;
    end
end
if ~all(isfinite(weights)) || min(weights) < -1e-10 || abs(sum(weights) - 1) > 1e-8
    error('LINE:unsupported:Numerical', '%s', 'QBD closed-class weights are numerically invalid.');
end
weights = max(weights, 0);
weights = weights / sum(weights);
joint = zeros(nStates, 1);
residual = 0;
for k = 1:numel(closed)
    c = closed(k);
    weight = weights(k);
    members = find(component == c);
    groups = cell(1, nLevels);
    localIdx = zeros(nStates, 1);
    for i = members
        n = states(i, lv);
        groups{n}(end+1) = i;
        localIdx(i) = numel(groups{n});
    end
    nonempty = find(~cellfun(@isempty, groups));
    low = min(nonempty); high = max(nonempty);
    if any(cellfun(@isempty, groups(low:high)))
        error('LINE:unsupported:Model', '%s', 'A closed QBD class has noncontiguous levels.');
    end
    gs = cellfun(@numel, groups);
    estimate = 8 * (sum(4 * gs.^2) + nL * nStates);
    if estimate > 256 * 1024 * 1024
        error('LINE:unsupported:StateSpace', '%s', 'Reachable QBD blocks exceed 256 MiB.');
    end
    Dg = cell(1, nLevels); Up = cell(1, nLevels); Dn = cell(1, nLevels);
    for n = 1:nLevels
        Dg{n} = zeros(gs(n), gs(n));
        if n < nLevels, Up{n} = zeros(gs(n), gs(n + 1)); end
        if n > 1, Dn{n} = zeros(gs(n), gs(n - 1)); end
    end
    for i = members
        n = states(i, lv); x = localIdx(i);
        row = eventRows{i};
        for e = 1:numel(row.j)
            j = row.j(e);
            if i == j, continue; end
            if component(j) ~= c
                error('LINE:unsupported:Numerical', '%s', 'Invalid closed QBD class.');
            end
            tl = states(j, lv); y = localIdx(j);
            if tl == n
                Dg{n}(x, y) = Dg{n}(x, y) + row.rate(e);
            elseif tl == n + 1
                Up{n}(x, y) = Up{n}(x, y) + row.rate(e);
            else
                Dn{n}(x, y) = Dn{n}(x, y) + row.rate(e);
            end
        end
    end
    for n = low:high
        exits = sum(Dg{n}, 2);
        if n < high, exits = exits + sum(Up{n}, 2); end
        if n > low, exits = exits + sum(Dn{n}, 2); end
        Dg{n}(1:gs(n)+1:end) = -exits;
    end
    schur = Dg;
    ratios = cell(1, nLevels);
    for n = high - 1:-1:low
        [X, sing] = lal_mam_linsolve(schur{n + 1}, -Up{n}, 'right');
        if sing, singularError(); end
        ratios{n} = X;
        schur{n} = schur{n} + X * Dn{n + 1};
    end
    probs = cell(1, nLevels);
    for n = 1:nLevels, probs{n} = zeros(1, gs(n)); end
    probs{low} = reshape(lal_mam_stationary_generator(schur{low}), 1, []);
    for n = low:high - 1
        probs{n + 1} = probs{n} * ratios{n};
    end
    total = sum(cellfun(@sum, probs));
    if ~isfinite(total) || total <= 0 || any(cellfun(@(p) any(p < -1e-10), probs))
        error('LINE:unsupported:Numerical', '%s', 'Reachable QBD produced invalid probabilities.');
    end
    probs = cellfun(@(p) max(p, 0), probs, 'UniformOutput', false);
    total = sum(cellfun(@sum, probs));
    probs = cellfun(@(p) p / total, probs, 'UniformOutput', false);
    classResidual = 0;
    for n = low:high
        r = probs{n} * Dg{n};
        if n > low, r = r + probs{n - 1} * Up{n - 1}; end
        if n < high, r = r + probs{n + 1} * Dn{n + 1}; end
        classResidual = classResidual + sum(abs(r));
    end
    scale = realmin;
    for n = low:high
        scale = max(scale, max(-diag(Dg{n})));
    end
    if classResidual > 1e-8 * scale
        error('LINE:unsupported:Numerical', '%s', 'Reachable QBD residual is too large.');
    end
    residual = residual + weight * classResidual;
    for n = 1:nLevels
        for x = 1:gs(n)
            joint(groups{n}(x)) = weight * probs{n}(x);
        end
    end
end
matrix = zeros(nLevels, size(phaseRows, 1));
for i = 1:nStates
    matrix(states(i, lv), phaseOf(i)) = joint(i);
end
rewards = zeros(nStates, nL);
for i = 1:nStates
    row = eventRows{i};
    for e = 1:numel(row.j)
        rewards(i, row.label(e)) = rewards(i, row.label(e)) + row.rate(e);
    end
end
agentCol = {}; stateCol = {}; probCol = [];
for a = 1:nA
    for s = 1:numel(agents(a).states)
        agentCol{end+1, 1} = agents(a).name; %#ok<AGROW>
        stateCol{end+1, 1} = agents(a).states{s}; %#ok<AGROW>
        probCol(end+1, 1) = sum(joint(states(:, a) == s)); %#ok<AGROW>
    end
end
tputs = (joint' * rewards)';
truncated = logical(truncated);
prov = struct('method', 'reachableqbd', 'exact', ~truncated, 'truncated', truncated);
[stateTable, actionTable] = lal_mam_tables(agentCol, stateCol, probCol, labels, tputs, prov);
res = struct('state_table', stateTable, 'action_table', actionTable, 'level_probabilities', matrix, ...
    'phase_states', phaseRows, 'level_agent', agents(lv).name, 'residual', residual, ...
    'truncated', truncated, 'exact', ~truncated, 'method', 'reachableqbd');
res.traffic = [];
res.reachable_states = nStates;
res.closed_class_weights = weights;
cart = prod(arrayfun(@(a) numel(agents(a).states), phaseAgents));
if 8 * cart * cart * (nL + 2) <= 32 * 1024 * 1024
    res.traffic = lal_traffic_offered(snapshot, agents(lv).name);
end
end

function k = skey(s)
k = sprintf('%d,', s);
end

function singularError()
error('LINE:unsupported:Numerical', '%s', 'Reachable QBD block elimination is singular.');
end

function tf = poslimit(x)
tf = isnumeric(x) && isscalar(x) && ~islogical(x) && x > 0 && (isinf(x) || x == round(x));
end
