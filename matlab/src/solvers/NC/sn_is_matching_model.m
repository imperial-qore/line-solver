function [ismatch, qist] = sn_is_matching_model(sn)
% [ISMATCH, QIST] = SN_IS_MATCHING_MODEL(SN)
%
% True when the model contains a Matching node (SchedStrategy.FCFM). QIST is
% the index of the first such station, [] if none. The structural premises
% of the analytical route (an open model fed by Poisson arrivals at a single
% Matching node, every class leaving to the Sink, no patience) are checked
% by SN_MATCHING_REFUSAL.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
qist = find(sn.sched(:)' == SchedStrategy.FCFM, 1);
ismatch = ~isempty(qist);
end
