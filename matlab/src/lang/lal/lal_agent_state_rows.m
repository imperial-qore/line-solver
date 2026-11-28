function [agentCol, stateCol, probCol] = lal_agent_state_rows(snapshot, S, probs)
% [AGENTCOL, STATECOL, PROBCOL] = LAL_AGENT_STATE_ROWS(SNAPSHOT, S, PROBS)
%
% Marginal state probabilities of every agent (MATLAB port of
% line_solver.lal.ctmc.agent_state_rows). S holds one joint state per row
% (1-based local indices; global state indices for an embedded model) and
% PROBS their probabilities. A hand agent contributes one row per state. An
% embedded LINE model contributes one agent per stateful node, whose state
% is the node's row of LINE's state space ('[v1 v2 ...]'), plus, for an
% embedded Environment, the stage agent 'Env'; their names carry the
% embedding prefix.
probs = reshape(double(probs), [], 1);
agents = snapshot.agents;
agentCol = {}; stateCol = {}; probCol = [];
for i = 1:numel(agents)
    a = agents(i);
    emb = a.embedded;
    if isempty(emb)
        for s = 1:numel(a.states)
            agentCol{end+1, 1} = a.name; %#ok<AGROW>
            stateCol{end+1, 1} = a.states{s}; %#ok<AGROW>
            probCol(end+1, 1) = sum(probs(S(:, i) == s)); %#ok<AGROW>
        end
        continue
    end
    prefix = '';
    if ~isempty(emb.prefix)
        prefix = [emb.prefix '.'];
    end
    if isa(emb, 'EmbeddedEnvironment')
        stages = arrayfun(@(x) emb.stageOf(x), S(:, i));
        names = emb.stageNames();
        for e = unique(stages(:))'
            agentCol{end+1, 1} = [prefix 'Env']; %#ok<AGROW>
            stateCol{end+1, 1} = names{e}; %#ok<AGROW>
            probCol(end+1, 1) = sum(probs(stages == e)); %#ok<AGROW>
        end
    end
    nodes = emb.nodeStates();
    for n = 1:size(nodes, 1)
        isf = nodes{n, 2};
        labels = arrayfun(@(x) emb.nodeStateLabel(x, isf), S(:, i), 'UniformOutput', false);
        [uniq, first, which] = unique(labels, 'first');
        [~, order] = sort(first);
        for u = reshape(order, 1, [])
            agentCol{end+1, 1} = [prefix nodes{n, 1}]; %#ok<AGROW>
            stateCol{end+1, 1} = uniq{u}; %#ok<AGROW>
            probCol(end+1, 1) = sum(probs(which == u)); %#ok<AGROW>
        end
    end
end
end
