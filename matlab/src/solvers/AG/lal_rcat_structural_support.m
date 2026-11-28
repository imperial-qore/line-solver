function [ok, reason] = lal_rcat_structural_support(snapshot, method)
% [OK, REASON] = LAL_RCAT_STRUCTURAL_SUPPORT(SNAPSHOT, METHOD)
%
% Decomposition constraints of the finite LAL RCAT methods, checked without
% building a global state space (port of lal_rcat.structural_support): a
% dominated minimum must lower to an ordinary synchronization, every passive
% partner must be enabled in every local state, and every isolated agent must
% be structurally irreducible. A model the LAL validator rejects raises.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 2, method = 'inaprc'; end
lal_validate_model(snapshot, false);
[snapshot, ~, reason] = lal_rcat_lower_minimum(snapshot);
ok = ~isempty(snapshot);
if ~ok
    return
end
names = {snapshot.agents.name};
for s = 1:numel(snapshot.syncs)
    partners = snapshot.syncs(s).passives;
    for p = 1:numel(partners)
        [pname, plabel] = lal_ag_endpoint(partners{p});
        agent = snapshot.agents(strcmp(names, pname));
        t = agent.transitions;
        sel = strcmp({t.role}, 'passive') & strcmp({t.action}, plabel) & [t.value] > 0;
        enabled = {t(sel).source};
        if ~all(ismember(agent.states, enabled))
            ok = false;
            reason = sprintf(['SolverAG LAL %s requires %s.%s to be enabled in every state; ' ...
                'use the finite CTMC path for blocking interactions.'], method, pname, plabel);
            return
        end
    end
end
for a = 1:numel(snapshot.agents)
    agent = snapshot.agents(a);
    if lal_scc_count(lal_ag_graph(agent, @(t) true)) ~= 1
        ok = false;
        reason = sprintf(['SolverAG LAL %s requires an irreducible isolated agent; ' ...
            '%s is structurally reducible.'], method, agent.name);
        return
    end
end
reason = '';
end
