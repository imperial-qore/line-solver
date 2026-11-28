function lal_validate_model(model, allowUnbounded)
% LAL_VALIDATE_MODEL(MODEL, ALLOWUNBOUNDED) validate a LAL model record
%
% MATLAB port of line_solver.lal.core.validate_model. MODEL is the record
% returned by Composition.getModel or lal_parse:
%   model.agents     struct array of records (lal_agent_record); a record
%                    with a non-empty EMBEDDED field is an embedded LINE model
%   model.syncs      struct array: active ('A.x'), passives (cellstr of hand
%                    endpoints) and nodes (cell of struct part/key: injected
%                    node arrivals)
%   model.min_syncs  struct array: active (cellstr, >= 2) and passives
%   model.ext_syncs  struct array (optional): part, key (LALNodeEvent
%                    pattern) and passives (cellstr of hand endpoints)
% An unbounded queue raises LINE:unsupported:Model unless ALLOWUNBOUNDED.
% A passive endpoint may appear in several synchronizations; an active one
% in only one.
if nargin < 2, allowUnbounded = false; end
agents = model.agents;
if isempty(agents)
    error('LINE:input:Model', 'At least one agent is required');
end
names = {agents.name};
isEmb = arrayfun(@(a) ~isempty(a.embedded), agents);
for i = 1:numel(agents)
    a = agents(i);
    if isEmb(i)
        if sum(strcmp(names, a.name)) ~= 1
            error('LINE:input:Model', 'Invalid embedded agent name %s', a.name);
        end
        continue
    end
    if a.unbounded_queue && ~allowUnbounded
        error('LINE:unsupported:Model', 'This method requires finite agents; the composition contains an unbounded queue.');
    end
    if sum(strcmp(names, a.name)) ~= 1 || isempty(a.states) || numel(unique(a.states)) ~= numel(a.states) || ...
            ~any(strcmp(a.states, a.initial))
        error('LINE:input:Model', 'Invalid states or initial state in %s', a.name);
    end
    if ~isempty(a.initial_distribution)
        p = double(a.initial_distribution);
        if numel(p) ~= numel(a.states) || ~all(isfinite(p)) || any(p < 0) || abs(sum(p) - 1) > 1e-12
            error('LINE:input:Model', 'Invalid initial distribution in %s', a.name);
        end
    end
    for k = 1:numel(a.transitions)
        t = a.transitions(k);
        if ~any(strcmp(a.states, t.source)) || ~any(strcmp(a.states, t.target))
            error('LINE:input:Model', 'Unknown state in %s', a.name);
        end
        if ~any(strcmp(t.role, {'active', 'passive', 'immediate'}))
            error('LINE:input:Model', 'Unknown action role ''%s''', t.role);
        end
        if isa(t.value, 'function_handle')
            continue
        end
        if ~isfinite(t.value) || t.value < 0 || (any(strcmp(t.role, {'passive', 'immediate'})) && t.value == 0)
            error('LINE:input:Model', 'Rates must be finite and nonnegative; passive and immediate weights must be positive');
        end
    end
end
extSyncs = lal_getfield(model, 'ext_syncs', struct('part', {}, 'key', {}, 'passives', {}));
if any(arrayfun(@(a) a.discrete, agents))
    if numel(agents) ~= 1 || ~isempty(model.syncs) || ~isempty(model.min_syncs) || ~isempty(extSyncs)
        error('LINE:unsupported:Model', ['a discrete-time agent (MarkovChain) must be the only part of its ' ...
            'composition: LINE has no composition of DTMCs.']);
    end
end
usedActive = {}; usedPassive = {};
for s = 1:numel(model.syncs)
    a = model.syncs(s).active;
    hand = reshape(model.syncs(s).passives, 1, []);
    nodes = {};
    if isfield(model.syncs, 'nodes')
        nodes = model.syncs(s).nodes;
    end
    owners = [lal_endpoint_agents([{a}, hand]), cellfun(@(n) n.part, nodes, 'UniformOutput', false)];
    if isempty(hand) && isempty(nodes) || ~all(ismember(owners, names)) || numel(unique(owners)) ~= numel(owners)
        error('LINE:input:Model', 'Synchronization requires distinct known agents');
    end
    if any(strcmp(usedActive, a)) || any(strcmp(usedPassive, a)) || any(ismember(hand, usedActive))
        error('LINE:input:Model', 'An endpoint can participate in only one synchronization');
    end
    usedActive{end+1} = a; %#ok<AGROW>
    usedPassive = [usedPassive, hand]; %#ok<AGROW>
    [owner, action] = split_endpoint(a);
    ai = find(strcmp(names, owner), 1);
    if isEmb(ai)
        error('LINE:input:Model', ['%s: an embedded node action cannot drive a hand-agent ' ...
            'synchronization; synchronize the node key with hand passives instead'], a);
    end
    r = endpoint_roles(agents(ai), action);
    if numel(r) ~= 1 || ~any(strcmp(r{1}, {'active', 'immediate'}))
        error('LINE:input:Model', '(''%s'', ''%s'') must have only active transitions', owner, action);
    end
    for b = 1:numel(hand)
        [owner, action] = split_endpoint(hand{b});
        bi = find(strcmp(names, owner), 1);
        if isEmb(bi)
            error('LINE:input:Model', '(''%s'', ''%s'') is not an action of the embedded agent %s', owner, action, owner);
        end
        rb = endpoint_roles(agents(bi), action);
        if numel(rb) ~= 1 || ~strcmp(rb{1}, 'passive')
            error('LINE:input:Model', '(''%s'', ''%s'') must have only passive transitions', owner, action);
        end
    end
    for b = 1:numel(nodes)
        bi = find(strcmp(names, nodes{b}.part), 1);
        if ~isEmb(bi)
            error('LINE:input:Model', '%s is not an embedded agent', nodes{b}.part);
        end
        agents(bi).embedded.checkInjection(nodes{b}.key);
    end
end
for s = 1:numel(model.min_syncs)
    act = reshape(model.min_syncs(s).active, 1, []);
    pas = reshape(model.min_syncs(s).passives, 1, []);
    endpoints = [act, pas];
    if numel(act) < 2
        error('LINE:input:Model', 'minimum synchronization requires at least two active endpoints');
    end
    if any(ismember(endpoints, [usedActive, usedPassive])) || numel(unique(endpoints)) ~= numel(endpoints)
        error('LINE:input:Model', 'An endpoint can participate in only one synchronization');
    end
    owners = lal_endpoint_agents(endpoints);
    if ~all(ismember(owners, names)) || numel(unique(owners)) ~= numel(endpoints)
        error('LINE:input:Model', 'Synchronization requires distinct known agents');
    end
    if any(isEmb(ismember(names, owners)))
        error('LINE:unsupported:Synchronization', ['synchronize_min cannot take an embedded node action: ' ...
            'it would retime LINE''s own event.']);
    end
    usedActive = [usedActive, act]; %#ok<AGROW>
    usedPassive = [usedPassive, pas]; %#ok<AGROW>
    roles = [repmat({'active'}, 1, numel(act)), repmat({'passive'}, 1, numel(pas))];
    for e = 1:numel(endpoints)
        [owner, action] = split_endpoint(endpoints{e});
        ts = agents(strcmp(names, owner)).transitions;
        ts = ts(strcmp({ts.action}, action));
        if isempty(ts) || any(~strcmp({ts.role}, roles{e}))
            error('LINE:input:Model', '(''%s'', ''%s'') must have only %s transitions', owner, action, roles{e});
        end
    end
end
for s = 1:numel(extSyncs)
    part = extSyncs(s).part;
    pi = find(strcmp(names, part), 1);
    if isempty(pi) || ~isEmb(pi)
        error('LINE:input:Model', '%s is not an embedded agent', part);
    end
    partners = reshape(extSyncs(s).passives, 1, []);
    owners = lal_endpoint_agents(partners);
    if isempty(partners) || ~all(ismember(owners, names)) || numel(unique([{part}, owners])) ~= numel(partners) + 1
        error('LINE:input:Model', 'Synchronization requires distinct known agents');
    end
    for b = 1:numel(partners)
        [owner, action] = split_endpoint(partners{b});
        bi = find(strcmp(names, owner), 1);
        rb = {};
        if ~isEmb(bi)
            rb = endpoint_roles(agents(bi), action);
        end
        if numel(rb) ~= 1 || ~strcmp(rb{1}, 'passive')
            error('LINE:input:Model', '(''%s'', ''%s'') must have only passive transitions', owner, action);
        end
    end
    usedPassive = [usedPassive, partners]; %#ok<AGROW>
end
for i = 1:numel(agents)
    if isEmb(i)
        continue
    end
    for k = 1:numel(agents(i).transitions)
        t = agents(i).transitions(k);
        if strcmp(t.role, 'passive') && ~any(strcmp(usedPassive, [agents(i).name '.' t.action]))
            error('LINE:input:Model', 'Unconnected passive action %s.%s', agents(i).name, t.action);
        end
    end
end
end

function [owner, action] = split_endpoint(key)
[owner, rest] = strtok(key, '.');
action = rest(2:end);
end

function r = endpoint_roles(agent, action)
% Distinct roles of the transitions of AGENT named ACTION.
t = agent.transitions;
if isempty(t)
    r = {};
    return
end
r = unique({t(strcmp({t.action}, action)).role});
end
