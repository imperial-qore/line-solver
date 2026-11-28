function part = lal_embed_part(model, prefix, cutoff)
% PART = LAL_EMBED_PART(MODEL, PREFIX, CUTOFF) turn a LINE model object into a LAL part
%
% MATLAB port of line_solver.lal.embed.embed_part. PART is an Agent or an
% embedded model:
%   Network          EmbeddedNetwork, one agent per node;
%   Environment      EmbeddedEnvironment, a stage agent plus its stage models;
%   LayeredNetwork   EmbeddedNetwork of LINE's own LQN2QN translation;
%   MarkovProcess    one Agent with a timed action T_i_j per generator entry,
%                    labelled '<agent>.T[i->j]' (states named by the rows of
%                    its state space when given), starting uniformly;
%   MarkovChain      one DISCRETE-time Agent: transition probabilities are
%                    per-step weights, self-steps included; a DTMC with matrix
%                    P has the stationary law of the CTMC with generator P - I,
%                    so throughputs read as per-step frequencies;
%   Workflow         one renewal Agent labelled by activity through the
%                    series-parallel tree (Workflow.getSPTree), composed with
%                    the operators toPH uses (serial, AND-parallel, OR-mixture,
%                    geometric loop); the completion of activity A is the event
%                    '<agent>.A' and the completion of the whole workflow
%                    '<agent>.complete'; zero-time activities and skipped loop
%                    branches are immediate actions. A workflow that is not
%                    series-parallel carries LINE's block-reduced law with the
%                    completion as its only event.
% PREFIX names the part (default: the model name when it is an identifier);
% CUTOFF bounds open classes and applies to Network, Environment and
% LayeredNetwork only. Every law must be Markovian
% (LINE:unsupported:NonMarkovian).
if nargin < 2, prefix = []; end
if nargin < 3, cutoff = []; end
if isa(model, 'Network')
    part = EmbeddedNetwork(model, prefix, cutoff);
    return
end
if ~isempty(cutoff) && ~(isa(model, 'Environment') || isa(model, 'LayeredNetwork'))
    error('LINE:input:Model', 'cutoff applies to models with open classes');
end
if isa(model, 'MarkovProcess')
    part = markov_process_agent(model, prefix);
elseif isa(model, 'MarkovChain')
    part = markov_chain_agent(model, prefix);
elseif isa(model, 'Workflow')
    part = workflow_agent(model, prefix);
elseif isa(model, 'Environment')
    lal_check_environment(model);
    part = EmbeddedEnvironment(model, prefix, cutoff);
elseif isa(model, 'LayeredNetwork')
    lal_check_layered(model);
    network = LQN2QN(model);
    name = prefix;
    if isempty(name)
        name = identifier_from(model.getName(), 'LQN');
    end
    part = EmbeddedNetwork(network, name, cutoff);
else
    error('LINE:input:Model', ['LAL cannot embed a %s; expected a Network, Environment, LayeredNetwork, ' ...
        'MarkovProcess, MarkovChain or Workflow'], class(model));
end
end

function agent = markov_process_agent(mp, prefix)
q = full(double(mp.infGen));
if ~isempty(mp.isfinite) && ~mp.isfinite
    error('LINE:unsupported:Model', 'LAL embeds finite MarkovProcess objects only.');
end
if ~ismatrix(q) || size(q, 1) ~= size(q, 2) || ~all(isfinite(q(:)))
    error('LINE:input:Model', 'MarkovProcess generator must be a finite square matrix.');
end
name = prefix;
if isempty(name)
    name = identifier_from(mp.name, 'MarkovProcess');
end
n = size(q, 1);
states = arrayfun(@(i) sprintf('s%d', i - 1), 1:n, 'UniformOutput', false);
agent = Agent(name, 'states', states, 'initial', states{1});
agent.setInitialDistribution_(ones(1, n) / n);
tags = state_tags(mp.stateSpace, n);
for i = 1:n
    for j = 1:n
        if i ~= j && q(i, j) > 0
            agent.active(states{i}, sprintf('T_%d_%d', i - 1, j - 1), 'rate', q(i, j), 'target', states{j}, ...
                'label', sprintf('%s.T[%s->%s]', name, tags{i}, tags{j}));
        end
    end
end
end

function agent = markov_chain_agent(mc, prefix)
p = full(double(mc.getTransMat()));
if ~ismatrix(p) || size(p, 1) ~= size(p, 2) || any(p(:) < 0) || any(abs(sum(p, 2) - 1) > 1e-8)
    error('LINE:input:Model', 'MarkovChain transition matrix must be square and stochastic.');
end
name = prefix;
if isempty(name)
    name = identifier_from(mc.name, 'MarkovChain');
end
n = size(p, 1);
states = arrayfun(@(i) sprintf('s%d', i - 1), 1:n, 'UniformOutput', false);
agent = Agent(name, 'states', states, 'initial', states{1});
agent.setInitialDistribution_(ones(1, n) / n);
agent.discrete_ = true;
tags = state_tags(mc.stateSpace, n);
for i = 1:n
    for j = 1:n
        if p(i, j) > 0
            agent.active(states{i}, sprintf('T_%d_%d', i - 1, j - 1), 'rate', p(i, j), 'target', states{j}, ...
                'label', sprintf('%s.T[%s->%s]', name, tags{i}, tags{j}));
        end
    end
end
end

function tags = state_tags(space, n)
tags = arrayfun(@(i) sprintf('%d', i - 1), 1:n, 'UniformOutput', false);
if isempty(space) || size(space, 1) ~= n
    return
end
for i = 1:n
    if iscell(space)
        row = space(i, :);
        parts = cellfun(@(v) value_text(v), row, 'UniformOutput', false);
    else
        parts = arrayfun(@(v) sprintf('%g', v), space(i, :), 'UniformOutput', false);
    end
    tags{i} = ['(' strjoin(parts, ',') ')'];
end
end

function s = value_text(v)
if isnumeric(v) && isscalar(v)
    s = sprintf('%g', v);
else
    s = char(string(v));
end
end

function name = identifier_from(name, fallback)
if ~((ischar(name) || (isstring(name) && isscalar(name))) && ...
        ~isempty(regexp(char(name), '^[A-Za-z_][A-Za-z_0-9]*$', 'once')))
    name = fallback;
end
name = char(name);
end

%% Workflow embedding: labelled absorbing phase-type automata
function agent = workflow_agent(wf, prefix)
wname = '';
try
    wname = wf.getName();
catch
end
if isempty(wname), wname = 'Workflow'; end
for k = 1:numel(wf.activities)
    act = wf.activities{k};
    laws = lal_object_laws(act, [wname '.' act.name]);
    for j = 1:size(laws, 1)
        lal_markov_check(laws{j, 2}, laws{j, 1});
    end
end
name = prefix;
if isempty(name)
    name = identifier_from(wname, 'Workflow');
end
tree = wf.getSPTree();
if isempty(tree)
    % Not series-parallel: LINE's own law for it is the block reduction,
    % whose phases are not attributed to activities, so the agent carries
    % that law with the workflow completion as its event.
    ph = wf.toPH();
    lph = lph_leaf([name '.complete'], ph.getInitProb(), ph.getSubgenerator(), false);
    for k = 1:numel(lph.exits)
        lph.exits(k).l = {};
    end
    agent = lph_agent(name, lph);
    return
end
agent = lph_agent(name, build(tree.root));

    function out = build(k)
        kind = tree.type{k};
        kids = tree.kids{k};
        switch kind
            case 'leaf'
                act = wf.activities{tree.act(k)};
                [alpha, T] = act.getPHRepresentation();
                zero = act.hostDemandMean <= GlobalConstants.FineTol;
                out = lph_leaf([name '.' act.name], alpha, T, zero);
            case 'serial'
                out = build(kids(1));
                for c = kids(2:end)
                    out = lph_serial(out, build(c));
                end
            case 'par'
                out = build(kids(1));
                for c = kids(2:end)
                    out = lph_parallel(out, build(c));
                end
            case 'or'
                parts = arrayfun(@(c) build(c), kids, 'UniformOutput', false);
                out = lph_mixture(parts, tree.probs{k});
            case 'loop'
                out = lph_loop(build(kids(1)), tree.count(k));
            otherwise
                error('LINE:unsupported:Model', 'unknown workflow node type ''%s''', kind);
        end
    end
end

function lph = lph_make(n, alpha, internal, exits, immediate)
% A labelled absorbing phase-type automaton: INTERNAL moves (i, j, r, l,
% imm) and EXITS absorptions (i, r, l, imm); an immediate move carries a
% weight; IMMEDIATE(i) marks a zero-time state.
lph = struct('n', n, 'alpha', reshape(alpha, 1, []), 'internal', internal, 'exits', exits, ...
    'immediate', reshape(logical(immediate), 1, []));
end

function m = lph_moves()
m = struct('i', {}, 'j', {}, 'r', {}, 'l', {}, 'imm', {});
end

function x = lph_exits()
x = struct('i', {}, 'r', {}, 'l', {}, 'imm', {});
end

function lph = lph_leaf(label, alpha, T, zeroTime)
alpha = reshape(double(alpha), 1, []);
T = double(T);
n = size(T, 1);
if zeroTime
    exits = lph_exits();
    exits(1) = struct('i', 1, 'r', 1.0, 'l', {{label}}, 'imm', true);
    lph = lph_make(1, 1.0, lph_moves(), exits, true);
    return
end
internal = lph_moves();
for i = 1:n
    for j = 1:n
        if i ~= j && T(i, j) > 0
            internal(end+1) = struct('i', i, 'j', j, 'r', T(i, j), 'l', {{}}, 'imm', false); %#ok<AGROW>
        end
    end
end
exitRates = -sum(T, 2);
exits = lph_exits();
for i = 1:n
    if exitRates(i) > 0
        exits(end+1) = struct('i', i, 'r', exitRates(i), 'l', {{label}}, 'imm', false); %#ok<AGROW>
    end
end
lph = lph_make(n, alpha / sum(alpha), internal, exits, false(1, n));
end

function lph = lph_skip()
exits = lph_exits();
exits(1) = struct('i', 1, 'r', 1.0, 'l', {{}}, 'imm', true);
lph = lph_make(1, 1.0, lph_moves(), exits, true);
end

function [internal, exits] = lph_shifted(lph, k)
internal = lph.internal;
for m = 1:numel(internal)
    internal(m).i = internal(m).i + k;
    internal(m).j = internal(m).j + k;
end
exits = lph.exits;
for m = 1:numel(exits)
    exits(m).i = exits(m).i + k;
end
end

function out = lph_serial(a, b)
n = a.n;
[internal, ~] = lph_shifted(a, 0);
[bi, be] = lph_shifted(b, n);
for x = 1:numel(a.exits)
    ex = a.exits(x);
    for j = find(b.alpha > 0)
        internal(end+1) = struct('i', ex.i, 'j', n + j, 'r', ex.r * b.alpha(j), 'l', {ex.l}, 'imm', ex.imm); %#ok<AGROW>
    end
end
out = lph_make(n + b.n, [a.alpha, zeros(1, b.n)], [internal, bi], be, [a.immediate, b.immediate]);
end

function out = lph_parallel(a, b)
n1 = a.n; n2 = b.n;
both = @(i, j) (i - 1) * n2 + j;
only1 = @(i) n1 * n2 + i;
only2 = @(j) n1 * n2 + n1 + j;
internal = lph_moves(); exits = lph_exits();
for m = 1:numel(a.internal)
    mv = a.internal(m);
    for j = 1:n2
        internal(end+1) = struct('i', both(mv.i, j), 'j', both(mv.j, j), 'r', mv.r, 'l', {mv.l}, 'imm', mv.imm); %#ok<AGROW>
    end
    internal(end+1) = struct('i', only1(mv.i), 'j', only1(mv.j), 'r', mv.r, 'l', {mv.l}, 'imm', mv.imm); %#ok<AGROW>
end
for m = 1:numel(b.internal)
    mv = b.internal(m);
    for i = 1:n1
        internal(end+1) = struct('i', both(i, mv.i), 'j', both(i, mv.j), 'r', mv.r, 'l', {mv.l}, 'imm', mv.imm); %#ok<AGROW>
    end
    internal(end+1) = struct('i', only2(mv.i), 'j', only2(mv.j), 'r', mv.r, 'l', {mv.l}, 'imm', mv.imm); %#ok<AGROW>
end
for m = 1:numel(a.exits)
    ex = a.exits(m);
    for j = 1:n2
        internal(end+1) = struct('i', both(ex.i, j), 'j', only2(j), 'r', ex.r, 'l', {ex.l}, 'imm', ex.imm); %#ok<AGROW>
    end
    exits(end+1) = struct('i', only1(ex.i), 'r', ex.r, 'l', {ex.l}, 'imm', ex.imm); %#ok<AGROW>
end
for m = 1:numel(b.exits)
    ex = b.exits(m);
    for i = 1:n1
        internal(end+1) = struct('i', both(i, ex.i), 'j', only1(i), 'r', ex.r, 'l', {ex.l}, 'imm', ex.imm); %#ok<AGROW>
    end
    exits(end+1) = struct('i', only2(ex.i), 'r', ex.r, 'l', {ex.l}, 'imm', ex.imm); %#ok<AGROW>
end
alpha = zeros(1, n1 * n2 + n1 + n2);
alpha(1:n1 * n2) = kron(a.alpha, b.alpha);
immBoth = false(1, n1 * n2);
for i = 1:n1
    for j = 1:n2
        immBoth(both(i, j)) = a.immediate(i) || b.immediate(j);
    end
end
out = lph_make(numel(alpha), alpha, internal, exits, [immBoth, a.immediate, b.immediate]);
end

function out = lph_mixture(kids, probs)
internal = lph_moves(); exits = lph_exits(); immediate = false(1, 0); alpha = zeros(1, 0); k = 0;
for c = 1:numel(kids)
    kid = kids{c};
    [ki, ke] = lph_shifted(kid, k);
    internal = [internal, ki]; %#ok<AGROW>
    exits = [exits, ke]; %#ok<AGROW>
    immediate = [immediate, kid.immediate]; %#ok<AGROW>
    alpha = [alpha, double(probs(c)) * kid.alpha]; %#ok<AGROW>
    k = k + kid.n;
end
out = lph_make(k, alpha, internal, exits, immediate);
end

function out = lph_loop(lph, count)
% Geometric repetition of mean COUNT, as Workflow.composeLoopGeometric.
if count <= 0
    out = lph_skip();
    return
end
if count < 1
    out = lph_mixture({lph, lph_skip()}, [count, 1 - count]);
    return
end
p = 1 - 1 / count;
[internal, exits] = lph_shifted(lph, 0);
exitsOut = lph_exits();
for m = 1:numel(exits)
    ex = exits(m);
    for j = find(lph.alpha > 0)
        internal(end+1) = struct('i', ex.i, 'j', j, 'r', ex.r * p * lph.alpha(j), 'l', {ex.l}, 'imm', ex.imm); %#ok<AGROW>
    end
    exitsOut(end+1) = struct('i', ex.i, 'r', ex.r * (1 - p), 'l', {ex.l}, 'imm', ex.imm); %#ok<AGROW>
end
out = lph_make(lph.n, lph.alpha, internal, exitsOut, lph.immediate);
end

function agent = lph_agent(name, lph)
% Renewal agent of a labelled phase-type automaton: absorption restarts it.
states = arrayfun(@(i) sprintf('p%d', i - 1), 1:lph.n, 'UniformOutput', false);
[~, start] = max(lph.alpha);
agent = Agent(name, 'states', states, 'initial', states{start});
done = [name '.complete'];
trans = lal_empty_transitions();
for k = 1:numel(lph.internal)
    mv = lph.internal(k);
    if mv.r > 0
        label = [];
        if ~isempty(mv.l)
            label = mv.l;
        end
        trans(end+1) = lal_transition(states{mv.i}, sprintf('m%d', k - 1), role_of(mv.imm), mv.r, ...
            states{mv.j}, 0, label); %#ok<AGROW>
    end
end
for k = 1:numel(lph.exits)
    ex = lph.exits(k);
    for j = find(lph.alpha > 0)
        rate = ex.r * lph.alpha(j);
        if rate > 0
            trans(end+1) = lal_transition(states{ex.i}, 'complete', role_of(ex.imm), rate, states{j}, 0, ...
                [{done}, reshape(ex.l, 1, [])]); %#ok<AGROW>
        end
    end
end
agent.setRaw_(trans, lph.alpha / sum(lph.alpha));
end

function r = role_of(imm)
if imm
    r = 'immediate';
else
    r = 'active';
end
end
