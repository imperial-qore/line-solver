function CN = fluid_sys_resptime(sn, RN, XN)
% CN = FLUID_SYS_RESPTIME(SN, RN, XN)
%
% System response time of every class, as the fluid analyzers report it.
%
% A CLOSED class keeps the cycle time N(k)/X(k), with X(k) its throughput at
% its reference station.
%
% An OPEN class reports the SUM OF ITS RESIDENCE TIMES over the stations, as
% the other solvers report the system response time of an open class. Dividing
% an infinite population by the throughput, which every fluid analyzer did
% before 2026-12-05, reported Inf for every open class whatever the model. The
% residence time is the one SN_GET_RESIDT_FROM_RESPT defines and the solver
% reports as WN: the per-visit response time weighted by the station's visits,
% normalized by the visits of the class's CHAIN at its reference station,
%
%     CN(k) = sum_{i ~= refstat(k)} RN(i,k) * V(i,k) / sum_{s} V(refstat(k), s)
%
% with s the chain's reference class when it names one, else every class of
% the chain. Summed over the classes of an open chain this is the chain system
% response time GETAVGSYS returns, and on an open chain of one class it is the
% Little's law ratio sum_i QN(i,k) / XN(k).
%
% Classes with no reference station (refstat <= 0, artificial classes) report 0.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

M = sn.nstations;
K = sn.nclasses;
CN = zeros(1, K);
V = [];
for k = 1:K
    ist0 = sn.refstat(k);
    if ist0 <= 0
        continue
    end
    if isfinite(sn.njobs(k))
        CN(k) = sn.njobs(k) ./ XN(k);
        continue
    end
    if isempty(V)
        % station-indexed visits, aggregated over the chains exactly as
        % SN_GET_RESIDT_FROM_RESPT aggregates them
        Vstateful = cellsum(sn.visits);
        V = zeros(M, K);
        for sf = 1:sn.nstateful
            ist = sn.statefulToStation(sf);
            if ~isnan(ist) && ist >= 1 && ist <= M
                V(ist, :) = V(ist, :) + Vstateful(sf, :);
            end
        end
    end
    c = find(sn.chains(:, k), 1);
    if sn.refclass(c) > 0
        vref = sum(V(ist0, sn.refclass(c)));
    else
        vref = sum(V(ist0, sn.inchain{c}));
    end
    if vref <= 0
        % a chain with no arrivals at its reference station has no residence
        % time per arrival to report
        continue
    end
    for ist = 1:M
        if ist ~= ist0 && V(ist, k) > 0
            CN(k) = CN(k) + RN(ist, k) * V(ist, k) / vref;
        end
    end
end
end
