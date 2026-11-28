function layout = ag_closed_chain_layout(sn)
% AG_CLOSED_CHAIN_LAYOUT How every closed chain sits on the stations.
%
% One entry per closed chain with a positive population: STATIONS it visits,
% KIND of each ('single' one chain class at a single server that is not PS or
% LCFS-PR; 'shared' a product-form single server; 'inf' an infinite server;
% 'blocked' a server the chain cannot be conditioned at), BLOCKED reasons the
% chain cannot be conditioned exactly at all (several chain classes at a single
% server that is not a product-form station) and APPROX reasons the
% conditioned answer is not the exact product form although population and
% flow balance still hold. Signals are judged on the RCAT model.
%
% Shared by closed_chain_condition (solver_ag) and AG_INF_SUPPORTS, so the
% gate admits an infinite-server station exactly when the conditioning can
% serve it.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

M = sn.nstations;
K = sn.nclasses;
layout = struct('chain', {}, 'Nc', {}, 'stations', {}, 'kind', {}, 'blocked', {}, 'approx', {});
hasProc = false(M, K);
for ist = 1:M
    if sn.nodetype(sn.stationToNode(ist)) == NodeType.Source
        continue
    end
    for r = 1:K
        hasProc(ist, r) = ~sn.issignal(r) && isfinite(sn.rates(ist, r)) && sn.rates(ist, r) > 0;
    end
end
for c = 1:sn.nchains
    inchain = sn.chains(c, :) > 0;
    Nc = sum(sn.njobs(inchain));
    if ~isfinite(Nc) || Nc <= 0
        continue
    end
    e = struct('chain', c, 'Nc', round(Nc), 'stations', [], 'kind', {{}}, ...
        'blocked', {{}}, 'approx', {{}});
    for ist = 1:M
        cls = find(inchain & hasProc(ist, :));
        if isempty(cls)
            continue
        end
        e.stations(end+1) = ist;
        name = sn.nodenames{sn.stationToNode(ist)};
        foreign = find(~inchain & hasProc(ist, :), 1);
        if ~isempty(foreign)
            e.approx{end+1} = sprintf(['station %s also serves class %s outside the chain, and ' ...
                'RCAT does not model a server shared across chains'], name, sn.classnames{foreign});
        end
        sched = sn.sched(ist);
        isExp = sn.phases(ist, cls) == 1;
        if sched == SchedStrategy.INF || isinf(sn.nservers(ist))
            e.kind{end+1} = 'inf';
        elseif sched == SchedStrategy.PS || sched == SchedStrategy.LCFSPR
            e.kind{end+1} = 'shared';
        elseif numel(cls) == 1
            e.kind{end+1} = 'single';
            if ~isExp
                e.approx{end+1} = sprintf(['class %s at station %s is not exponential, so its ' ...
                    'population-conditioned marginal is not a product form'], sn.classnames{cls}, name);
            end
        else
            mu = sn.rates(ist, cls);
            if all(isExp) && (sched == SchedStrategy.FCFS || sched == SchedStrategy.SIRO) && ...
                    all(abs(mu - mu(1)) <= 1e-12 * abs(mu(1)))
                e.kind{end+1} = 'shared';
            else
                e.kind{end+1} = 'blocked';
                e.blocked{end+1} = sprintf(['classes %s of the chain share the single server of ' ...
                    'station %s, which is not a product-form station (needs PS or LCFS-PR, or ' ...
                    'exponential service with equal rates under FCFS or SIRO)'], ...
                    strjoin(sn.classnames(cls), ', '), name);
            end
        end
    end
    layout(end+1) = e; %#ok<AGROW>
end
end
