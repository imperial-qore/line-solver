function C = lal_compile_model(model, varargin)
% C = LAL_COMPILE_MODEL(MODEL, 'reachable_only', B, 'max_states', N, 'max_dense_bytes', M)
%
% MATLAB port of line_solver.lal.core.compile_model: the labelled finite
% CTMC of a LAL model record. Returns
%   C.agentNames           1xA cellstr
%   C.states               SxA cellstr of local state names (joint states;
%                          an embedded LINE model shows its global state index)
%   C.stateIndex           SxA local state indices (global state indices for
%                          an embedded model), 1-based
%   C.initial              1-based index of the first initial joint state
%   C.initialDistribution  1xS initial distribution (product of agents')
%   C.generator            SxS generator, self-events excluded
%   C.eventLabels          1xE labels, C.events 1xE cell of SxS rate matrices
%                          (self-events included)
%   C.vanishingEliminated  number of vanishing states eliminated
% Matrices contain nonnegative event rates. Vanishing states (an immediate
% event enabled, or a vanishing state of an embedded LINE model) are
% eliminated by stochastic complementation (lal_complement): the generator
% and the label matrices are returned over the tangible states, each label
% matrix crediting the firings made inside vanishing excursions to the
% tangible state the excursion started from and the one it ends in. Without
% reachable_only the joint space is the full Cartesian product with the last
% agent varying fastest; an embedded model forces reachable_only. A resource
% limit raises LINE:unsupported:StateSpace with the Python
% StateSpaceLimitError message.
o = lal_nv(varargin, {'reachableonly','maxstates','maxdensebytes'}, {});
reachable = logical(lal_getfield(o, 'reachableonly', false));
maxStates = lal_getfield(o, 'maxstates', []);
maxBytes = lal_getfield(o, 'maxdensebytes', []);
lal_validate_model(model, false);
K = lal_events(model);
features = lal_model_features(model);
if any(strcmp(features, 'embedded'))
    reachable = true;
end
nL = numel(K.labels);
limitNote = '';
if reachable && ~isempty(maxBytes)
    x = floor(maxBytes / (8 * (nL + 4)));
    cap = floor(sqrt(x));
    while cap * cap > x, cap = cap - 1; end
    while (cap + 1) * (cap + 1) <= x, cap = cap + 1; end
    cap = max(1, cap);
    if isempty(maxStates) || cap < maxStates
        maxStates = cap;
        limitNote = sprintf(' (set by the dense matrix storage limit of %d bytes)', maxBytes);
    end
end
agents = model.agents;
nA = numel(agents);
choiceIdx = cell(1, nA); choiceP = cell(1, nA);
for i = 1:nA
    if K.isEmbedded(i)
        choiceIdx{i} = agents(i).embedded.getInitial();
        choiceP{i} = 1.0;
    elseif isempty(agents(i).initial_distribution)
        choiceIdx{i} = find(strcmp(agents(i).states, agents(i).initial));
        choiceP{i} = 1.0;
    else
        p = double(agents(i).initial_distribution);
        choiceIdx{i} = find(p > 0); choiceP{i} = p(p > 0);
    end
end
csz = cellfun(@numel, choiceIdx);
if reachable && ~isempty(maxStates) && prod(csz) > maxStates
    error('LINE:unsupported:StateSpace', 'initial support exceeds reachable state space limit %d%s', maxStates, limitNote);
end
combos = lal_cartesian(csz);
init = zeros(size(combos, 1), nA); initP = ones(size(combos, 1), 1);
for i = 1:nA
    init(:, i) = choiceIdx{i}(combos(:, i));
    initP = initP .* reshape(choiceP{i}(combos(:, i)), [], 1);
end
lookup = containers.Map('KeyType', 'char', 'ValueType', 'double');
keyOf = @(s) sprintf('%d,', s);
vanParts = find(K.isEmbedded);
vanParts = vanParts(arrayfun(@(i) agents(i).embedded.hasVanishing(), vanParts));
rows = []; cols = []; rates = []; labs = {};
if reachable
    if ~isempty(maxStates) && size(init, 1) > maxStates
        error('LINE:unsupported:StateSpace', 'reachable state space exceeds limit %d%s', maxStates, limitNote);
    end
    for r = 1:size(init, 1)
        lookup(keyOf(init(r, :))) = r;
    end
    S = zeros(max(16, 2 * size(init, 1)), nA); S(1:size(init, 1), :) = init; nS = size(init, 1);
    vanish = false(size(S, 1), 1);
    q = 1;
    while q <= nS
        [T, LC, R, isV] = enabled(S(q, :));
        vanish(q) = isV;
        for m = 1:numel(R)
            k = keyOf(T(m, :));
            if isKey(lookup, k)
                j = lookup(k);
            else
                if ~isempty(maxStates) && nS >= maxStates
                    error('LINE:unsupported:StateSpace', 'reachable state space exceeds limit %d%s', maxStates, limitNote);
                end
                nS = nS + 1;
                if nS > size(S, 1)
                    S(2 * size(S, 1), nA) = 0;
                    vanish(size(S, 1)) = false;
                end
                S(nS, :) = T(m, :); lookup(k) = nS; j = nS;
            end
            add_arc(q, j, R(m), LC{m});
        end
        q = q + 1;
    end
    S = S(1:nS, :);
    vanish = vanish(1:nS);
else
    S = lal_cartesian(K.nstates);
    nS = size(S, 1);
    for r = 1:nS, lookup(keyOf(S(r, :))) = r; end
    vanish = false(nS, 1);
    for q = 1:nS
        [T, LC, R, isV] = enabled(S(q, :));
        vanish(q) = isV;
        for m = 1:numel(R)
            add_arc(q, lookup(keyOf(T(m, :))), R(m), LC{m});
        end
    end
end
estimate = nS * nS * 8 * (nL + 4);
if ~isempty(maxBytes) && estimate > maxBytes
    error('LINE:unsupported:StateSpace', 'estimated dense matrix storage is %d bytes; limit is %d', estimate, maxBytes);
end
initDist = zeros(1, nS);
for r = 1:size(init, 1)
    j = lookup(keyOf(init(r, :)));
    initDist(j) = initDist(j) + initP(r);
end
% Retain declared labels even when an action is disabled in every state.
events = cell(1, nL);
eRows = cell(1, nL); eCols = cell(1, nL); eVals = cell(1, nL);
for m = 1:numel(rates)
    for l = labs{m}
        eRows{l}(end+1) = rows(m); eCols{l}(end+1) = cols(m); eVals{l}(end+1) = rates(m);
    end
end
for e = 1:nL
    events{e} = full(sparse(eRows{e}, eCols{e}, eVals{e}, nS, nS));
end
allrates = full(sparse(rows, cols, rates, nS, nS));
names = cell(nS, nA);
for i = 1:nA
    if K.isEmbedded(i)
        names(:, i) = arrayfun(@(x) sprintf('%d', x), S(:, i), 'UniformOutput', false);
    else
        names(:, i) = reshape(agents(i).states(S(:, i)), [], 1);
    end
end
if ~any(vanish)
    Q = allrates;
    Q(1:nS+1:end) = 0;
    Q(1:nS+1:end) = -sum(Q, 2);
    C = struct('agentNames', {K.names}, 'states', {names}, 'stateIndex', S, ...
        'initial', lookup(keyOf(init(1, :))), 'initialDistribution', initDist, 'generator', Q, ...
        'eventLabels', {K.labels}, 'events', {events}, 'vanishingEliminated', 0);
    return
end
[tangible, initial, Q, events, p0, nV] = lal_complement(events, allrates, vanish, initDist);
C = struct('agentNames', {K.names}, 'states', {names(tangible, :)}, 'stateIndex', S(tangible, :), ...
    'initial', initial, 'initialDistribution', p0, 'generator', Q, ...
    'eventLabels', {K.labels}, 'events', {events}, 'vanishingEliminated', nV);

    function [T, LC, R, isV] = enabled(s)
        [T, LC, R, IMM, PRI] = K.outgoing(s);
        pos = R > 0;
        T = T(pos, :); LC = LC(pos); R = R(pos); IMM = IMM(pos); PRI = PRI(pos);
        isV = any(IMM);
        for vp = vanParts
            if agents(vp).embedded.isVanishing(s(vp))
                isV = true;
                break
            end
        end
        if isV
            keep = lal_selected(IMM, PRI);
            T = T(keep, :); LC = LC(keep); R = R(keep);
        end
    end

    function add_arc(i, j, r, lab)
        rows(end+1) = i;
        cols(end+1) = j;
        rates(end+1) = r;
        labs{end+1} = lab;
    end
end
