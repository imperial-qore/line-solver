function phs = mam_bgchain_phased(sched, phb, supp, Nb)
% PHS = MAM_BGCHAIN_PHASED(SCHED, PHB, SUPP, NB)
%
% Support stations at which the background chain must carry the service phase
% of the closed jobs in service (MAM_BGCHAIN_CTMC_PHASED).
%
% A station qualifies when it is FCFS, or HOL or FCFSPRPRIO, which bgchain
% admits only with a single priority level (MAM_BGCHAIN_APPLICABLE), where they
% ARE FCFS, and some background class with jobs on it is served there under a
% law with a component of order above one (PHB{b}{i}.nonexp, set by
% MAM_BGCHAIN_CLASSPH). Every other station keeps the mean-only rate: INF and PS
% are insensitive to the law beyond its mean. A station where every class is
% exponential is left alone too, so an exponential model builds exactly the
% chain it always did.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

phs = zeros(1, 0);
if isempty(phb)
    return;
end
for i = 1:numel(sched)
    if ~(sched(i) == SchedStrategy.FCFS || sched(i) == SchedStrategy.HOL ...
            || sched(i) == SchedStrategy.FCFSPRPRIO)
        continue;
    end
    for b = 1:numel(Nb)
        if Nb(b) > 0 && supp(i, b) && ~isempty(phb{b}{i}) && phb{b}{i}.nonexp
            phs(end+1) = i; %#ok<AGROW>
            break;
        end
    end
end
end
