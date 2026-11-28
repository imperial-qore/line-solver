function isoi = nc_is_oi_model(sn)
% ISOI = NC_IS_OI_NC_MODEL(SN)
%
% True when the model is a closed, open or mixed queueing network containing at
% least one order-independent (OI) station (SchedStrategy.OI, or PAS with an
% empty swap graph) and every other station is a BCMP product-form station:
% infinite server (delay), PS, LCFS-PR, SIRO, or class-independent-rate FCFS
% (plus the Source of an open or mixed model). Such models are solved exactly
% by SOLVER_NC_OI_ANALYZER (closed: pfqn_ncoi; open: SOLVER_OI_OPEN_ANALYZER
% and pfqn_oi_open; mixed: SOLVER_NC_OI_MIXED and pfqn_oi_mixed).
% The OI requirement keeps pure-BCMP networks on the standard (faster) paths.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
isoi = false;
hasOI = false;
for ist = 1:sn.nstations
    if sn.sched(ist) == SchedStrategy.INF || sn.nodetype(sn.stationToNode(ist)) == NodeType.Source
        continue
    elseif sn.sched(ist) == SchedStrategy.PAS || sn.sched(ist) == SchedStrategy.OI
        ind = sn.stationToNode(ist);
        if ind < 1 || ind > numel(sn.nodeparam) || ~isstruct(sn.nodeparam{ind}) ...
                || ~isfield(sn.nodeparam{ind}, 'swapGraph')
            return
        end
        sg = sn.nodeparam{ind}.swapGraph;
        if isempty(sg) || any(sg(:) ~= 0)
            return   % genuine pass-and-swap: not order-independent
        end
        hasOI = true;
    elseif any(sn.sched(ist) == [SchedStrategy.PS, SchedStrategy.LCFSPR, SchedStrategy.SIRO, SchedStrategy.FCFS])
        if any(sn.sched(ist) == [SchedStrategy.FCFS, SchedStrategy.SIRO])
            % Product form requires a class-independent FCFS/SIRO rate.
            rr = sn.rates(ist, :);
            rr = rr(isfinite(rr) & sn.njobs > 0);
            if ~isempty(rr) && (max(rr) - min(rr)) > 1e-9 * max(rr)
                return   % class-dependent FCFS/SIRO: not product form
            end
        end
    else
        return       % an unsupported (non-product-form) station
    end
end
isoi = hasOI;
end
