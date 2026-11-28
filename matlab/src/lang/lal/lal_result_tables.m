function result = lal_result_tables(snapshot, compiled, probs, method)
% RESULT = LAL_RESULT_TABLES(SNAPSHOT, COMPILED, PROBS, METHOD)
%
% Marginal state and action tables of a joint distribution PROBS over the
% joint states COMPILED.stateIndex. RESULT has fields states,
% probabilities, stateTable (Agent, State, Probability; embedded LINE models
% contribute one agent per stateful node, see lal_agent_state_rows),
% actionTable (Action, Throughput; labels hidden with Composition.hide are
% left out), rewards (struct with fields names and values, see
% lal_reward_values), discrete (true when the composition is a discrete-time
% MarkovChain part, whose throughputs are per-step frequencies) and method;
% both tables carry the provenance struct in Properties.UserData (method,
% exact, truncated, fallback_reason, and time = 'discrete' when discrete).
probs = reshape(double(probs), 1, []);
[names, locals, values] = lal_agent_state_rows(snapshot, compiled.stateIndex, probs);
stateTable = table(names, locals, values, 'VariableNames', {'Agent', 'State', 'Probability'});
hidden = lal_getfield(snapshot, 'hidden', {});
L = numel(compiled.eventLabels);
keep = true(1, L);
tput = zeros(L, 1);
for e = 1:L
    keep(e) = ~lal_is_hidden(hidden, compiled.eventLabels{e});
    tput(e) = probs * full(sum(compiled.events{e}, 2));
end
actionTable = table(reshape(compiled.eventLabels(keep), [], 1), tput(keep), ...
    'VariableNames', {'Action', 'Throughput'});
discrete = any(arrayfun(@(a) a.discrete, snapshot.agents));
prov = struct('method', method, 'exact', [], 'truncated', [], 'fallback_reason', []);
if discrete
    prov.time = 'discrete';
end
stateTable.Properties.UserData = prov;
actionTable.Properties.UserData = prov;
[rnames, rvalues] = lal_reward_values(snapshot, compiled.stateIndex, probs);
result = struct('states', {compiled.states}, 'probabilities', probs, ...
    'stateTable', stateTable, 'actionTable', actionTable, ...
    'rewards', struct('names', {rnames}, 'values', rvalues), 'discrete', discrete, 'method', method);
end
