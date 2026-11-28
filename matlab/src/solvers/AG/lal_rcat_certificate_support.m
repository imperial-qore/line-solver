function [ok, reason] = lal_rcat_certificate_support(snapshot)
% [OK, REASON] = LAL_RCAT_CERTIFICATE_SUPPORT(SNAPSHOT)
%
% Conservative structural prerequisites of the exact RCAT certificate (port
% of lal_rcat.certificate_support): at most 12 synchronizations and 12 local
% states per agent, and, when the autonomous transitions of some agent are
% not irreducible, a Cartesian state space within the 10000-state
% full-reachability limit.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
[snapshot, ~, reason] = lal_rcat_lower_minimum(snapshot);
ok = ~isempty(snapshot);
if ~ok
    return
end
agents = snapshot.agents;
nstates = arrayfun(@(a) numel(a.states), agents);
if numel(snapshot.syncs) > 12 || any(nstates > 12)
    ok = false;
    reason = 'Certificate supports at most 12 actions and 12 states per finite agent.';
    return
end
synced = arrayfun(@(x) x.active, snapshot.syncs, 'UniformOutput', false);
for a = 1:numel(agents)
    name = agents(a).name;
    G = lal_ag_graph(agents(a), @(t) strcmp(t.role, 'active') && ~any(strcmp(synced, [name '.' t.action])));
    if lal_scc_count(G) ~= 1 && prod(nstates) > 10000
        ok = false;
        reason = ['Autonomous transitions are not irreducible and full reachability ' ...
            'exceeds the 10000-state certificate limit.'];
        return
    end
end
reason = '';
end
