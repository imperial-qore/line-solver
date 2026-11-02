function [AN, WN] = sn_arvr_state_dependent_balance(sn, AN, TN, WN)
% [AN, WN] = SN_ARVR_STATE_DEPENDENT_BALANCE(SN, AN, TN, WN)
%
% Arrival rates at stations fed by a JSQ or SQ(d) dispatcher, from flow balance.
%
% sn_get_arvr_from_tput reads the routing matrix, which for a state-dependent
% dispatcher holds only the static RAND split: under JSQ it reported ArvR
% 0.5/0.5 at two stations whose throughputs were 0.57/0.42. At a station a job
% leaves only by completing service (no finite buffer, no impatience, no
% retrial) arrivals and departures balance in steady state, so ArvR = Tput
% there whatever the routing. Residence times derived from the same static
% visit ratios are rescaled by Tput over the STATIC arrival rate, recomputed
% here from TN: the AN passed in may be measured (JMT, LDES, SSA), and scaling
% by Tput/measured ArvR (~1) left WN at the static visit ratio. Other stations
% are left as computed: their losses are not visible here.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 4
    WN = [];
end
if isempty(AN) || isempty(TN) || ~isfield(sn,'routing') || isempty(sn.routing) || ~isfield(sn,'rtnodes')
    return
end
I = sn.nnodes;
K = sn.nclasses;
fed = false(sn.nstations, K);
for ind = 1:min(I, size(sn.routing,1))
    for r = 1:min(K, size(sn.routing,2))
        if sn.routing(ind,r) ~= RoutingStrategy.JSQ && sn.routing(ind,r) ~= RoutingStrategy.SQ
            continue
        end
        for jnd = 1:I
            if ~sn.isstation(jnd)
                continue
            end
            for s = 1:K
                if sn.rtnodes((ind-1)*K+r, (jnd-1)*K+s) > 0
                    fed(sn.nodeToStation(jnd), s) = true;
                end
            end
        end
    end
end
if ~any(fed(:))
    return
end
if ~isempty(WN)
    ANstatic = sn_get_arvr_from_tput(sn, TN, TN);
end
for ist = 1:sn.nstations
    for s = 1:K
        if ~fed(ist,s) || ist > size(AN,1) || s > size(AN,2)
            continue
        end
        if isfinite(sn.cap(ist)) || (isfield(sn,'classcap') && isfinite(sn.classcap(ist,s)))
            continue
        end
        if isfield(sn,'impatienceClass') && ~isempty(sn.impatienceClass) && sn.impatienceClass(ist,s) ~= 0
            continue
        end
        if isfield(sn,'retrialProc') && ~isempty(sn.retrialProc) && ~isempty(sn.retrialProc{ist,s})
            continue
        end
        AN(ist,s) = TN(ist,s);
        if ~isempty(WN) && ANstatic(ist,s) > 0
            WN(ist,s) = WN(ist,s) * TN(ist,s) / ANstatic(ist,s);
        end
    end
end
end
