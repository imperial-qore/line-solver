function [TN, RN, CN, XN] = ssa_imm_tput_balance(sn, QN, RN, TN, CN, XN)
% [TN, RN, CN, XN] = SSA_IMM_TPUT_BALANCE(SN, QN, RN, TN, CN, XN)
%
% Throughput of the station-class pairs whose service is Immediate, taken from
% flow balance rather than from the sample path.
%
% Such a station holds a job for zero time, so its departure rate IS its arrival
% rate. Both SSA engines estimate TN as the time integral of the departure rate
% (NRM: the propensity; serial: the empirical state distribution times the
% departure rates), which at an Immediate station is pure noise: each visit lasts
% ~Exp(Immediate) and contributes rate*dt ~ Exp(1) instead of one departure. On
% the Tutorial 6 cache model this left Client Tput 2.9944 against the ArvR 2.9214
% its feeders imply. TN is therefore replaced by the arrival rate given by the
% same flow balance that reports ArvR (sn_get_arvr_from_tput: the timed stations'
% integrals, the measured cache hit/miss split, routing through stateless
% nodes), sweeping until a chain of Immediate stations settles. The reference
% throughput XN, the response times RN of the replaced pairs and the cycle times
% CN follow. Skipped under JSQ/SQ routing, whose split is state dependent and is
% not in sn.rt.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

M = sn.nstations;
R = sn.nclasses;
isImm = false(M, R);
for ist = 1:M
    if sn.nodetype(sn.stationToNode(ist)) == NodeType.Source
        continue
    end
    for r = 1:R
        isImm(ist, r) = sn.procid(ist, r) == ProcessType.IMMEDIATE;
    end
end
if ~any(isImm(:)) || any(sn.routing(:) == RoutingStrategy.JSQ | sn.routing(:) == RoutingStrategy.SQ)
    return
end
for sweep = 1:M
    AN = sn_get_arvr_from_tput(sn, TN, TN);
    if isempty(AN) || max(abs(AN(isImm) - TN(isImm))) <= GlobalConstants.FineTol
        break
    end
    TN(isImm) = AN(isImm);
end
for r = 1:R
    if sn.refstat(r) > 0
        XN(1, r) = TN(sn.refstat(r), r);
    end
    for ist = 1:M
        if isImm(ist, r)
            if TN(ist, r) > 0
                RN(ist, r) = QN(ist, r) / TN(ist, r);
            else
                RN(ist, r) = 0;
            end
        end
    end
    if XN(1, r) > 0
        CN(1, r) = sn.njobs(r) / XN(1, r);
    end
end
end
