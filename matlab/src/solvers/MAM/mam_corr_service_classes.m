function corr = mam_corr_service_classes(sn, ist, PH, K)
% MAM_CORR_SERVICE_CLASSES  Classes whose MAP service at IST is correlated.
%
% CORR(k) is true when class k is served at station IST by a Markovian arrival
% process that is NOT renewal (a MAP or MMPP2 with D1 ~= (-D0 e) alpha), i.e.
% when successive class-k service times are autocorrelated. Those are the
% classes a marginal (renewal) analysis such as MMAPPH1FCFS, MMAP[K]/G[K]/1 or
% the PH/c chain would read wrongly, since the marginal is all they see.
%
% ME and RAP services are excluded: they are not Markovian and have their own
% RAP/RAP/1 route and warning. PH{ist}{k} is the (possibly 1/c-scaled) service
% MAP held by solver_mam_basic; scaling does not change whether it is renewal.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

corr = false(1, K);
for k = 1:K
    pid = sn.procid(ist, k);
    if pid ~= ProcessType.MAP && pid ~= ProcessType.MMPP2
        continue;
    end
    if numel(PH{ist}) < k || isempty(PH{ist}{k}) || any(isnan(PH{ist}{k}{1}(:)))
        continue;
    end
    corr(k) = ~mam_is_renewal_map(PH{ist}{k}{1}, PH{ist}{k}{2});
end
end
