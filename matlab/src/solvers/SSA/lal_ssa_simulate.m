function result = lal_ssa_simulate(snapshot, varargin)
% RESULT = LAL_SSA_SIMULATE(SNAPSHOT, 'events', N, 'seed', S, 'warmupfrac', W, 'method', M)
%
% On-demand Gillespie simulation of a finite LAL composition (MATLAB port of
% line_solver.lal.ssa.simulate). The joint state space is never constructed:
% the enabled events are enumerated from the current state through the
% shared LAL event kernel, so SSA and CTMC have the same event semantics.
%
% METHOD is 'ssa' (serial Gillespie race) or 'nrm' (next-reaction clocks
% with dependency-based updates: only the events reading an agent changed by
% the last firing are refreshed). Draws come from a private mt19937ar stream
% seeded with S, so results are reproducible but not identical to numpy.
%
% A composition with immediate, functional or embedded actions (or a
% multi-label transition) is simulated serially on the extended kernel
% (lal_events): immediate events fire in zero time with maximal progress
% and priorities, as in lal_compile_model, and their firings are counted in
% the throughputs but take no time; NRM refuses such a composition
% (LINE:unsupported:Method), and a discrete-time composition (an embedded
% MarkovChain) is refused, having no holding times to sample.
%
% RESULT fields: stateTable (Agent, State, Probability), actionTable
% (Action, Throughput; hidden labels left out), events (measured events),
% duration, absorbed, method, rewards (struct names/values of the rewards
% declared with Composition.setReward, averaged over the occupation). If
% the trajectory reaches an absorbing state before N events, the limiting
% occupation is that state and every throughput is zero.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
o = lal_nv(varargin, {'events', 'seed', 'warmupfrac', 'method'}, {});
events = lal_getfield(o, 'events', []);
seed = lal_getfield(o, 'seed', 0);
warmupfrac = lal_getfield(o, 'warmupfrac', 0);
method = lal_getfield(o, 'method', 'ssa');
if isempty(events) || ~isnumeric(events) || ~isscalar(events) || ~isreal(events) || ...
        ~isfinite(events) || events <= 0 || events ~= floor(events)
    error('LINE:input:Argument', 'SSA event budget must be a positive integer');
end
if ~isscalar(warmupfrac) || ~isfinite(warmupfrac) || warmupfrac < 0 || warmupfrac >= 1
    error('LINE:input:Argument', 'warmupfrac must be in [0, 1)');
end
if ~any(strcmp(method, {'ssa', 'nrm'}))
    error('LINE:input:Argument', 'Unknown LAL SSA method');
end
if ~isempty(lal_model_features(snapshot)) || any(arrayfun(@(a) a.discrete, snapshot.agents))
    result = lal_ssa_simulate_extended(snapshot, events, seed, warmupfrac, method);
    return
end
K = lal_event_kernel(snapshot);
labels = K.labels;
L = numel(labels);
agents = snapshot.agents;
nA = numel(agents);
rng = RandStream('mt19937ar', 'Seed', seed);
state = zeros(1, nA);
for i = 1:nA
    p = agents(i).initial_distribution;
    if isempty(p)
        state(i) = find(strcmp(agents(i).states, agents(i).initial), 1);
    else
        c = cumsum(p(:)') / sum(p);
        pick = find(rand(rng) < c, 1);
        if isempty(pick), pick = numel(c); end
        state(i) = pick;
    end
end
warmup = floor(events * warmupfrac);
occupied = arrayfun(@(a) zeros(1, numel(a.states)), agents, 'UniformOutput', false);
% joint occupation, kept only when rewards need the joint states
trackJoint = isfield(snapshot, 'rewards') && ~isempty(snapshot.rewards);
jointIndex = containers.Map('KeyType', 'char', 'ValueType', 'double');
jointStates = zeros(0, nA); jointTime = zeros(0, 1);
counts = zeros(1, L);
elapsed = 0;
measured = 0;
steps = 0;

if strcmp(method, 'ssa')
    for step = 0:events-1
        [T, lab, R] = K.outgoing(state, []);
        keep = R > 0;
        T = T(keep, :); lab = lab(keep); R = R(keep);
        total = sum(R);
        if ~isfinite(total)
            error('LINE:input:Model', 'Total enabled event rate must be finite');
        end
        if total == 0
            break
        end
        duration = exprnd_(rng, 1 / total);
        choice = rand(rng) * total;
        idx = find(choice < cumsum(R), 1);
        if isempty(idx), idx = numel(R); end
        record(state, lab(idx), duration, step);
        state = T(idx, :);
        steps = steps + 1;
    end
else
    deps = lal_ssa_dependencies(snapshot, labels, K.names);
    time = 0;
    rates = zeros(1, L);
    scheduled = inf(1, L);
    groups = cell(1, L);     % per label: {deltas (cell), rates (vector)}
    refresh(true(1, L), state);
    for l = 1:L
        update(l, sum(groups{l}{2}), false);
    end
    for step = 0:events-1
        [eventTime, label] = min(scheduled);
        if ~isfinite(eventTime)
            break
        end
        duration = eventTime - time;
        time = eventTime;
        deltas = groups{label}{1}; grates = groups{label}{2};
        draw = rand(rng) * rates(label);
        idx = find(draw < cumsum(grates), 1);
        if isempty(idx), idx = numel(grates); end
        delta = deltas{idx};
        previous = state;
        state(delta(:, 1)) = delta(:, 2);
        record(previous, label, duration, step);
        steps = steps + 1;
        changed = find(previous ~= state);
        affected = false(1, L);
        for l = 1:L
            affected(l) = l == label || any(ismember(deps{l}, changed));
        end
        refresh(affected, state);
        for l = find(affected)
            update(l, sum(groups{l}{2}), l == label);
        end
    end
end

absorbed = false;
if steps < events
    % The limiting occupation is the reached absorbing state; all preceding
    % events have zero long-run throughput.
    for i = 1:nA
        occupied{i}(:) = 0;
        occupied{i}(state(i)) = 1;
    end
    counts(:) = 0;
    elapsed = Inf;
    absorbed = true;
    jointStates = state; jointTime = 1;
end
if ~absorbed && elapsed <= 0
    error('LINE:input:Model', 'SSA produced no positive measurement time');
end
agentCol = {}; stateCol = {}; probCol = [];
for i = 1:nA
    if absorbed, w = occupied{i}; else, w = occupied{i} / elapsed; end
    for j = 1:numel(agents(i).states)
        agentCol{end+1, 1} = agents(i).name; %#ok<AGROW>
        stateCol{end+1, 1} = agents(i).states{j}; %#ok<AGROW>
        probCol(end+1, 1) = w(j); %#ok<AGROW>
    end
end
if absorbed, tput = zeros(L, 1); else, tput = counts(:) / elapsed; end
shown = ~cellfun(@(l) lal_is_hidden(lal_getfield(snapshot, 'hidden', {}), l), labels);
result = struct();
result.stateTable = table(agentCol, stateCol, probCol, 'VariableNames', {'Agent', 'State', 'Probability'});
result.actionTable = table(reshape(labels(shown), [], 1), tput(shown), 'VariableNames', {'Action', 'Throughput'});
result.events = measured;
result.duration = elapsed;
result.absorbed = absorbed;
result.method = method;
if absorbed, w = jointTime; else, w = jointTime / elapsed; end
[rnames, rvalues] = lal_reward_values(snapshot, jointStates, w);
result.rewards = struct('names', {rnames}, 'values', rvalues);

    function record(current, labelIdx, dt, stepIdx)
        if stepIdx >= warmup
            for ii = 1:nA
                occupied{ii}(current(ii)) = occupied{ii}(current(ii)) + dt;
            end
            if trackJoint
                jk = sprintf('%d,', current);
                if isKey(jointIndex, jk)
                    jointTime(jointIndex(jk)) = jointTime(jointIndex(jk)) + dt;
                else
                    jointStates(end+1, :) = current;
                    jointTime(end+1, 1) = dt;
                    jointIndex(jk) = numel(jointTime);
                end
            end
            elapsed = elapsed + dt;
            counts(labelIdx) = counts(labelIdx) + 1;
            measured = measured + 1;
        end
    end

    function refresh(mask, current)
        % Store each move as the local updates it makes, not as a joint
        % target: an event is refreshed only when an agent it reads changes,
        % so a cached joint target would restore stale states of others.
        for ll = find(mask)
            groups{ll} = {{}, zeros(0, 1)};
        end
        [TT, LL, RR] = K.outgoing(current, mask);
        for rr = 1:numel(RR)
            if RR(rr) > 0
                moved = find(TT(rr, :) ~= current);
                g = groups{LL(rr)};
                g{1}{end+1} = [moved(:), reshape(TT(rr, moved), [], 1)];
                g{2}(end+1, 1) = RR(rr);
                groups{LL(rr)} = g;
            end
        end
    end

    function update(ll, newRate, fired)
        oldRate = rates(ll); oldTime = scheduled(ll);
        if ~isfinite(newRate)
            error('LINE:input:Model', 'Total enabled event rate must be finite');
        end
        if newRate == 0
            newTime = Inf;
        elseif fired || oldRate == 0
            newTime = time + exprnd_(rng, 1 / newRate);
        else
            newTime = time + (oldRate / newRate) * max(0, oldTime - time);
        end
        rates(ll) = newRate; scheduled(ll) = newTime;
    end
end

function x = exprnd_(rng, mu)
% Exponential variate with mean MU by inversion of one uniform draw.
x = -mu * log(1 - rand(rng));
end

function deps = lal_ssa_dependencies(snapshot, labels, names)
% Agents (indices) whose local state each event reads (Python
% lal.ssa._dependencies): the agent named by the label's prefix, plus the
% partners of the synchronization the label 'agent.action' drives.
deps = cell(1, numel(labels));
for l = 1:numel(labels)
    deps{l} = find(strcmp(names, strtok(labels{l}, '.')));
end
for s = 1:numel(snapshot.syncs)
    l = find(strcmp(labels, snapshot.syncs(s).active), 1);
    if isempty(l), continue; end
    owners = lal_endpoint_agents(snapshot.syncs(s).passives);
    deps{l} = union(deps{l}, find(ismember(names, owners)));
end
for m = 1:numel(snapshot.min_syncs)
    l = find(strcmp(labels, snapshot.min_syncs(m).active{1}), 1);
    if isempty(l), continue; end
    owners = lal_endpoint_agents([snapshot.min_syncs(m).active, snapshot.min_syncs(m).passives]);
    deps{l} = union(deps{l}, find(ismember(names, owners)));
end
end
