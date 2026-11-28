function [lambda,b,b2,r1,delta2] = polling_moments(arvMAPs,svcMAPs,switchMAPs)
% [LAMBDA,B,B2,R1,DELTA2] = POLLING_MOMENTS(ARVMAPS,SVCMAPS,SWITCHMAPS)
%
% Reduce the per-queue arrival, service and switchover descriptors of a
% polling system to the moments the polling_qsys_* formulas consume:
% arrival rate, first and second service moment, switchover mean and
% switchover variance. The formulas of Takagi (1988) depend on nothing else.
%
% Each cell entry is either a MAP {D0,D1} or a numeric moment vector:
%   arvMAPs{i}    MAP, or the arrival rate lambda_i
%   svcMAPs{i}    MAP, or [E[S_i], E[S_i^2]]
%   switchMAPs{i} MAP, or [E[R_i], Var[R_i]]
% The numeric form is what lets a solver pass a switchover or a service time
% that has no MAP, e.g. a deterministic one (variance zero), exactly rather
% than through an exponential or phase-type surrogate.

n = length(arvMAPs);
lambda = zeros(1,n); b = zeros(1,n); b2 = zeros(1,n);
r1 = zeros(1,n); delta2 = zeros(1,n);
for i=1:n
    if isnumeric(arvMAPs{i})
        lambda(i) = arvMAPs{i}(1);
    else
        lambda(i) = map_lambda(arvMAPs{i});
    end
    if isnumeric(svcMAPs{i})
        b(i) = svcMAPs{i}(1);
        b2(i) = svcMAPs{i}(2);
    else
        b(i) = map_mean(svcMAPs{i});
        b2(i) = map_moment(svcMAPs{i},2);
    end
    if isnumeric(switchMAPs{i})
        r1(i) = switchMAPs{i}(1);
        delta2(i) = switchMAPs{i}(2);
    else
        r1(i) = map_mean(switchMAPs{i});
        delta2(i) = map_var(switchMAPs{i});
    end
end
end
