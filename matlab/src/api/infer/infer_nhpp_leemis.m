function result = infer_nhpp_leemis(times, T, varargin)
% INFER_NHPP_LEEMIS Nonparametric integrated-rate estimate of an NHPP from one path.
%
% RESULT = INFER_NHPP_LEEMIS(TIMES, T) estimates the integrated rate function
% Lambda(t) = E[N(t)] of a nonstationary Poisson process from ONE observed
% sequence of arrival times 0 < TIMES(1) < ... < TIMES(N) <= T on [0,T].
%
% TWO ESTIMATORS. The step-function estimator Lambdabar(t) counts the arrivals
% in (0,t]. It is unbiased for Lambda(t), and because a Poisson count has its
% mean as variance, it carries the approximate 100(1-alpha)% pointwise interval
%   Lambdabar(t) -/+ z_{alpha/2} sqrt(Lambdabar(t)),
% whose width grows with t: from one path the count by time t is the only
% information about Lambda(t), so the estimate is NOT consistent as T grows.
% A step function can only replay the observed epochs, so for simulation the
% piecewise-linear estimator of Leemis (1991) interpolates it:
%   Lambdahat(t) = i N/(N+1) + N (t - T_i)/((N+1)(T_{i+1} - T_i)),
%   T_i < t <= T_{i+1}, i = 0..N, with T_0 = 0 and T_{N+1} = T.
% It passes through (0,0) and (T,N), and its derivative is a piecewise-constant
% rate N/((N+1)(T_{i+1}-T_i)) on each gap -- which is exactly an NHPP schedule,
% so NHPP.fit(TIMES, T) returns it as a simulable arrival process.
%
% Options:
%   'tq'    : query points in [0,T] (default: the knots [0, TIMES, T])
%   'alpha' : significance level of the pointwise interval (default 0.05)
%
% Returns a struct with fields
%   n          number of arrivals N
%   T          observation horizon
%   knots      1-by-(N+2) breakpoints [0, TIMES, T]
%   knotValues 1-by-(N+2) Lambdahat at the knots
%   rates      1-by-(N+1) piecewise-constant rate dLambdahat/dt on each gap
%   tq         query points
%   cumRate    Lambdahat(tq), the piecewise-linear estimate
%   step       Lambdabar(tq), the step-function estimate
%   lower      max(0, Lambdabar - z sqrt(Lambdabar)) at tq
%   upper      Lambdabar + z sqrt(Lambdabar) at tq
%
% The arrival times must be distinct and lie in (0,T]; a tie, or an arrival at
% T, would give the piecewise-linear estimator a jump no finite rate carries.
%
% Reference: B. L. Nelson, L. M. Leemis (2020). The ease of fitting but futility
% of testing a nonstationary Poisson process from one sample path. Proc. Winter
% Simulation Conference, 266-276; L. M. Leemis (1991). Nonparametric estimation
% of the cumulative intensity function for a nonhomogeneous Poisson process.
% Management Science 37(7), 886-900.
%
% See also INFER_NHPP_POWERLAW, INFER_NHPP_KS, NHPP.FIT.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

options = struct('tq', [], 'alpha', 0.05);
for i = 1:2:numel(varargin)
    if i+1 > numel(varargin)
        line_error(mfilename, sprintf('option %s has no value', char(varargin{i})));
    end
    name = lower(char(varargin{i}));
    if ~isfield(options, name)
        line_error(mfilename, sprintf('unknown option %s', char(varargin{i})));
    end
    options.(name) = varargin{i+1};
end

knots = infer_nhpp_knots(times, T, mfilename);
n = numel(knots) - 2;
if ~(options.alpha > 0 && options.alpha < 1)
    line_error(mfilename, 'alpha must lie in (0,1).');
end

knotValues = [(0:n) * n / (n + 1), n];
rates = n ./ ((n + 1) * diff(knots));

if isempty(options.tq)
    tq = knots;
else
    tq = options.tq(:).';
    if any(tq < 0) || any(tq > T)
        line_error(mfilename, 'The query points must lie in [0,T].');
    end
end

% Lambdahat is linear between consecutive knots; discretize puts tq == T in
% the last bin, whose right edge is closed.
idx = discretize(tq, knots);
cumRate = knotValues(idx) + rates(idx) .* (tq - knots(idx));

arrivals = knots(2:end-1);
step = zeros(size(tq));
for j = 1:numel(tq)
    step(j) = sum(arrivals <= tq(j));
end
z = sim_norminv(1 - options.alpha/2);
half = z * sqrt(step);

result.n = n;
result.T = T;
result.knots = knots;
result.knotValues = knotValues;
result.rates = rates;
result.tq = tq;
result.cumRate = cumRate;
result.step = step;
result.lower = max(step - half, 0);
result.upper = step + half;
end

function knots = infer_nhpp_knots(times, T, caller)
% The knots [0, sorted times, T], checked to be strictly increasing.
if ~(isscalar(T) && isfinite(T) && T > 0)
    line_error(caller, 'The horizon T must be a positive finite scalar.');
end
t = sort(times(:).');
if isempty(t)
    line_error(caller, 'At least one arrival is needed to estimate the rate.');
end
if t(1) <= 0 || t(end) > T
    line_error(caller, 'The arrival times must lie in (0,T].');
end
knots = [0, t, T];
if any(diff(knots) <= 0)
    line_error(caller, ['The arrival times must be distinct and strictly below T: ', ...
        'a tie gives the piecewise-linear estimator a jump that no finite rate carries.']);
end
end
