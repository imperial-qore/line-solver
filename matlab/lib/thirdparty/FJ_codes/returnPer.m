function [ percentileRTs ] = returnPer( vector, Matrix, pers )

% mean
meanRT = sum(-vector/Matrix,2);

c = max(-diag(Matrix));
m = size(Matrix,2);
P_res = Matrix/c+eye(m);

M = sum(vector/(eye(m)-P_res),2);
a0 = sum(vector);
sum_a = a0;
k = 0;
vP = sum(P_res,2);
ak = [];
% LINE: the series is capped (2e6 terms, as the C++ and JAR ports) and a
% stall is reported by name instead of looping for ever.
while abs(sum_a-M) >= 10^-10
    if k >= 2e6
        line_error('LINE:numerical:NonConvergence', mfilename, ...
            'the uniformized Poisson series did not reach the total absorption mass in 2e6 terms, so the percentiles cannot be located');
    end
    k = k+1;
    ak = [ak,vector*vP];
    sum_a = sum_a+vector*vP;
    vP = P_res*vP;
end
K1 = k;

%% percentiles
percentileRTs = zeros(length(pers),2);
percentileRTs(:,1) = pers;
% LINE: each percentile is the root of CDF(t) = p, found by bisection on a
% bracket [0, hi], hi doubled from 3*mean until CDF(hi) >= p. The original
% scanned t downwards from MaxTime on a fixed 0.001 grid, which quantized every
% percentile to 0.001 time units whatever the model's time scale, and when the
% scan reached t = 0 without the CDF dropping below p it returned the PREVIOUS
% percentile's value (undefined on the first). CDF(0) = 1 - sum(vector) <= p
% on this branch and the CDF is continuous and nondecreasing, so the bracket
% always holds the root; 60 halvings take it to the resolution of double.
cdfAt = @(t) returnPerCdf(t, c, a0, ak, K1);
for p = 1 : length(pers)
    if pers(p) < 1-sum(vector)
        percentileRTs(p,2) = 0;
    else
        hi = max(3*meanRT, 1e-9);
        guard = 0;
        while cdfAt(hi) < pers(p)
            guard = guard + 1;
            if guard > 200
                line_error('LINE:numerical:NonConvergence', mfilename, ...
                    'the response-time CDF does not reach the percentile %g, so it has no bracket', pers(p));
            end
            hi = 2*hi;
        end
        lo = 0;
        for it = 1:60
            mid = 0.5*(lo+hi);
            if cdfAt(mid) < pers(p)
                lo = mid;
            else
                hi = mid;
            end
        end
        percentileRTs(p,2) = 0.5*(lo+hi);
    end
end
end

function cdf = returnPerCdf(t, c, a0, ak, K1)
% absorption CDF of the uniformized phase-type law at t
pM = exp(-c*t);
F = pM*a0;
for k = 1 : K1
    pM = c*t*pM/k;
    F = F+pM*ak(k);
end
cdf = 1-F;
end
