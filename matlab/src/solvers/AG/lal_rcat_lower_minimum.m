function [lowered, transformations, reason] = lal_rcat_lower_minimum(snapshot)
% [LOWERED, TRANSFORMATIONS, REASON] = LAL_RCAT_LOWER_MINIMUM(SNAPSHOT)
%
% Lower a provably dominated minimum synchronization to an ordinary one
% without changing its event law (port of lal_rcat._lower_minimum). For each
% minimum synchronization, the supplier whose largest local total rate is no
% larger than every other supplier's smallest total is the bottleneck: it
% becomes the active endpoint, and the other suppliers become passive
% partners. LOWERED is [] and REASON names the refusal when no supplier is a
% bottleneck in every combination of local states, or a supplier is disabled
% in some state.
%
% TRANSFORMATIONS is a cell of structs with fields type ('dominated_minimum'),
% active ({agent, action} of the trigger), event_label ({agent, action} of the
% first declared supplier, which names the event) and other_suppliers
% (cellstr of 'Agent.action').
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
lowered = snapshot;
transformations = {};
reason = '';
names = {snapshot.agents.name};
for m = 1:numel(snapshot.min_syncs)
    active = snapshot.min_syncs(m).active;
    passive = snapshot.min_syncs(m).passives;
    rates = cell(1, numel(active));
    for e = 1:numel(active)
        [owner, label] = lal_ag_endpoint(active{e});
        agent = snapshot.agents(strcmp(names, owner));
        t = agent.transitions;
        totals = zeros(1, numel(agent.states));
        for s = 1:numel(agent.states)
            sel = strcmp({t.role}, 'active') & strcmp({t.action}, label) & strcmp({t.source}, agent.states{s});
            totals(s) = sum([t(sel).value]);
        end
        if any(totals <= 0)
            lowered = []; transformations = {};
            reason = 'AG minimum-rate lowering requires each supplier to be enabled in every state.';
            return
        end
        rates{e} = totals;
    end
    bottleneck = 0;
    for i = 1:numel(rates)
        dominated = true;
        for j = 1:numel(rates)
            if j ~= i && ~(max(rates{i}) <= min(rates{j}))
                dominated = false;
                break
            end
        end
        if dominated
            bottleneck = i;
            break
        end
    end
    if bottleneck == 0
        lowered = []; transformations = {};
        reason = ['AG minimum-rate lowering requires one supplier to be the bottleneck ' ...
            'in every combination of local states.'];
        return
    end
    trigger = active{bottleneck};
    others = active([1:bottleneck-1, bottleneck+1:numel(active)]);
    for e = 1:numel(others)
        [owner, label] = lal_ag_endpoint(others{e});
        ai = find(strcmp(names, owner), 1);
        t = lowered.agents(ai).transitions;
        isEp = strcmp({t.action}, label) & strcmp({t.role}, 'active');
        drop = isEp & ([t.value] == 0);
        for k = find(isEp & ~drop)
            t(k).role = 'passive';
        end
        lowered.agents(ai).transitions = t(~drop);
    end
    lowered.syncs(end+1) = struct('active', trigger, 'passives', {[reshape(others, 1, []), reshape(passive, 1, [])]}, ...
        'nodes', {{}});
    [tOwner, tLabel] = lal_ag_endpoint(trigger);
    [eOwner, eLabel] = lal_ag_endpoint(active{1});
    transformations{end+1} = struct('type', 'dominated_minimum', 'active', {{tOwner, tLabel}}, ...
        'event_label', {{eOwner, eLabel}}, 'other_suppliers', {reshape(others, 1, [])}); %#ok<AGROW>
end
lowered.min_syncs = struct('active', {}, 'passives', {});
end
