function result = lal_ssa_simulate_extended(snapshot, events, seed, warmupfrac, method)
% RESULT = LAL_SSA_SIMULATE_EXTENDED(SNAPSHOT, EVENTS, SEED, WARMUPFRAC, METHOD)
%
% Serial simulation of a LAL composition with immediate, functional or
% embedded actions (MATLAB port of line_solver.lal.ssa._simulate_extended),
% on the extended kernel lal_events. Immediate events fire in zero time with
% maximal progress and priorities, as in lal_compile_model; their firings
% are counted in the throughputs but take no time. Embedded LINE models
% contribute their own events, and a vanishing state of an embedded model
% fires its immediate events only. A run of more than 1e6 consecutive
% zero-time firings is reported as an immediate cycle. The next-reaction
% method is refused (LINE:unsupported:Method), as is a discrete-time
% composition (LINE:unsupported:Model). RESULT has the fields of
% lal_ssa_simulate.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
agents = snapshot.agents;
if any(arrayfun(@(a) a.discrete, agents))
    error('LINE:unsupported:Model', ['SolverSSA simulates continuous time; a discrete-time composition ' ...
        '(MarkovChain) has no holding times to sample.']);
end
if ~strcmp(method, 'ssa')
    error('LINE:unsupported:Method', ['the next-reaction method (nrm) supports timed hand-declared agents only; ' ...
        'use the serial method for immediate, functional or embedded actions.']);
end
E = lal_events(snapshot);
labels = E.labels;
L = numel(labels);
nA = numel(agents);
rng = RandStream('mt19937ar', 'Seed', seed);
state = zeros(1, nA);
for i = 1:nA
    if E.isEmbedded(i)
        state(i) = agents(i).embedded.getInitial();
        continue
    end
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
vanParts = find(E.isEmbedded);
vanParts = vanParts(arrayfun(@(i) agents(i).embedded.hasVanishing(), vanParts));
cycleLimit = 1000000;
warmup = floor(events * warmupfrac);
jointIndex = containers.Map('KeyType', 'char', 'ValueType', 'double');
jointStates = zeros(0, nA); jointTime = zeros(0, 1);
counts = zeros(1, L);
elapsed = 0; measured = 0; absorbed = false; zeroRun = 0;
for step = 0:events-1
    [T, LC, R, IMM, PRI] = E.outgoing(state);
    pos = R > 0;
    T = T(pos, :); LC = LC(pos); R = R(pos); IMM = IMM(pos); PRI = PRI(pos);
    if isempty(R)
        absorbed = true;
        break
    end
    immediate = any(IMM);
    vanishing = immediate;
    for vp = vanParts
        if agents(vp).embedded.isVanishing(state(vp))
            vanishing = true;
            break
        end
    end
    if vanishing
        keep = lal_selected(IMM, PRI);
        T = T(keep, :); LC = LC(keep); R = R(keep);
    end
    total = sum(R);
    if ~isfinite(total)
        error('LINE:input:Model', 'Total enabled event rate must be finite');
    end
    if immediate
        duration = 0;
        zeroRun = zeroRun + 1;
    else
        duration = -log(1 - rand(rng)) / total;
        zeroRun = 0;
    end
    if zeroRun > cycleLimit
        error('LINE:unsupported:Model', 'the immediate actions form a cycle that never returns to a tangible state.');
    end
    draw = rand(rng) * total;
    idx = find(draw < cumsum(R), 1);
    if isempty(idx), idx = numel(R); end
    if step >= warmup
        k = sprintf('%d,', state);
        if isKey(jointIndex, k)
            jointTime(jointIndex(k)) = jointTime(jointIndex(k)) + duration;
        else
            jointStates(end+1, :) = state; %#ok<AGROW>
            jointTime(end+1, 1) = duration; %#ok<AGROW>
            jointIndex(k) = numel(jointTime);
        end
        elapsed = elapsed + duration;
        counts(LC{idx}) = counts(LC{idx}) + 1;
        measured = measured + 1;
    end
    state = T(idx, :);
end
if absorbed
    jointStates = state;
    jointTime = 1;
    counts(:) = 0;
    elapsed = Inf;
end
if ~absorbed && elapsed <= 0
    error('LINE:input:Model', 'SSA produced no positive measurement time');
end
if absorbed
    weights = jointTime;
else
    weights = jointTime / elapsed;
end
[agentCol, stateCol, probCol] = lal_agent_state_rows(snapshot, jointStates, weights);
hidden = lal_getfield(snapshot, 'hidden', {});
shown = ~cellfun(@(l) lal_is_hidden(hidden, l), labels);
if absorbed
    tput = zeros(L, 1);
else
    tput = counts(:) / elapsed;
end
result = struct();
result.stateTable = table(agentCol, stateCol, probCol, 'VariableNames', {'Agent', 'State', 'Probability'});
result.actionTable = table(reshape(labels(shown), [], 1), tput(shown), 'VariableNames', {'Action', 'Throughput'});
result.events = measured;
result.duration = elapsed;
result.absorbed = absorbed;
result.method = method;
[rnames, rvalues] = lal_reward_values(snapshot, jointStates, weights);
result.rewards = struct('names', {rnames}, 'values', rvalues);
end
