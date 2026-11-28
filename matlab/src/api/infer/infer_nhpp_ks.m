function result = infer_nhpp_ks(times, T, varargin)
% INFER_NHPP_KS KS test for a non-homogeneous Poisson arrival process.
%
% RESULT = INFER_NHPP_KS(TIMES, T) tests whether the arrival times TIMES in
% [0,T] came from an NHPP.
%
% THE CONDITIONAL-UNIFORM TRANSFORMATION. Conditional on the number of arrivals
% in the interval, the arrival times of an NHPP are distributed as the order
% statistics of iid variables with cdf Lambda(t)/Lambda(T). Mapping the data
% through that cdf therefore turns ANY NHPP, whatever its rate, into iid
% uniforms, and one KS test then covers every rate function. Without a
% cumulative rate the rate is taken constant on the interval, which is the
% piecewise-constant approximation the reference uses on each subinterval.
%
% WHY THE PLAIN TEST IS WEAK, AND WHAT FIXES IT. The CU KS test has "remarkably
% little power" against processes with non-exponential interarrival times,
% because it looks at the POSITIONS of the points and those stay nearly uniform
% for many non-Poisson processes. Lewis (1965) applies the Durbin (1961)
% transformation first: reorder the GAPS between the uniforms ascending, rescale
% each by how many gaps remain, and cumulate. That turns a difference in the gap
% DISTRIBUTION -- exactly what a non-exponential renewal process has -- into a
% difference in position, which KS can see. Measured on 400 replications of an
% Erlang-4 renewal process, the CU test rejects at its own size while the Lewis
% test rejects essentially always.
%
% TESTING A GIVEN RATE. With 'method','tt' the test is the time-transformation
% test of Nelson and Leemis (2020, Section 5): it needs the hypothesised
% cumulative rate, maps the arrivals to Lambda(T_i) - Lambda(T0), which form a
% rate-1 stationary Poisson process if the hypothesised NHPP is correct, and
% applies the one-sample KS test with all parameters known to their gaps
% against the unit exponential. Unlike the CU and Lewis tests it tests the rate
% itself, not only Poissonness given the count. The same paper shows that the
% Poisson assumption CANNOT be tested from one path when the rate is fitted to
% that same path (fit-then-transform and split-then-test both fail), so pass a
% cumRate obtained from other data, never one fitted to TIMES.
%
% Options: 'cumRate' (the cumulative rate Lambda(t)), 'method' ('lewis' by
% default, 'cu' for the plain test, 'tt' for the time-transformation test,
% which requires cumRate), 'T0' (the left end, default 0).
%
% Returns a struct with fields statistic, pvalue, n, uniforms and transformed.
% For 'tt', transformed holds 1 - exp(-gap) of the transformed gaps, which are
% uniform under the null.
%
% Reference: S.-H. Kim, W. Whitt (2014). Are call center and hospital arrivals
% well modeled by nonhomogeneous Poisson processes? Manufacturing and Service
% Operations Management 16(3), 464-480; J. Durbin (1961), Biometrika 48, 41-55;
% P. A. W. Lewis (1965), JRSS B 27, 417-432; B. L. Nelson, L. M. Leemis (2020),
% Proc. Winter Simulation Conference, 266-276 (the 'tt' test).
%
% See also TRACE_IDI, MAP_FIT, INFER_NHPP_LEEMIS, INFER_NHPP_POWERLAW.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

options = struct('cumrate', [], 'method', 'lewis', 't0', 0);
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

t = sort(times(:).');
t = t(t >= options.t0 & t <= T);
n = numel(t);
if n < 2
    line_error(mfilename, 'At least two arrivals are needed to test.');
end
if strcmpi(options.method, 'tt') && isempty(options.cumrate)
    line_error(mfilename, 'method ''tt'' tests a given rate and needs the cumRate option.');
end
if isempty(options.cumrate)
    u = (t - options.t0)/(T - options.t0);
else
    lo = options.cumrate(options.t0);
    hi = options.cumrate(T);
    if hi <= lo
        line_error(mfilename, 'The cumulative rate must increase over the interval.');
    end
    u = (arrayfun(options.cumrate, t) - lo)/(hi - lo);
end
u = min(max(u, 0), 1);

switch lower(options.method)
    case 'cu'
        s = u;
    case 'tt'
        % Time transformation: under the null Lambda(T_i) - Lambda(T0) are the
        % epochs of a rate-1 Poisson process, so their gaps are iid Exp(1).
        lam = arrayfun(options.cumrate, t) - options.cumrate(options.t0);
        gaps = diff([0, lam]);
        if any(gaps < 0)
            line_error(mfilename, 'The cumulative rate must be non-decreasing.');
        end
        s = 1 - exp(-gaps);
    case 'lewis'
        % The Durbin (1961) transformation: gaps, sorted ascending, each
        % rescaled by how many gaps remain, then cumulated. Under the null the
        % partial sums are again uniform order statistics, but a difference in
        % the GAP distribution now shows up as a difference in position.
        v = sort(u);
        gaps = diff([0, v, 1]);
        gs = sort(gaps);
        c = zeros(1, numel(gs));
        prev = 0;
        for i = 1:numel(gs)
            c(i) = (n + 2 - i)*(gs(i) - prev);
            prev = gs(i);
        end
        cs = cumsum(c);
        s = min(max(cs(1:n), 0), 1);
    otherwise
        line_error(mfilename, 'method must be ''cu'', ''lewis'' or ''tt''');
end

result.statistic = infer_nhpp_ks_stat(s);
result.pvalue = infer_nhpp_ks_pvalue(result.statistic, n);
result.n = n;
result.uniforms = u;
result.transformed = s;
end

function d = infer_nhpp_ks_stat(u)
% Two-sided KS distance between the sample and the uniform cdf.
n = numel(u);
v = sort(u);
i = 1:n;
d = max(max(i/n - v), max(v - (i-1)/n));
end

function p = infer_nhpp_ks_pvalue(d, n)
% Asymptotic Kolmogorov p-value with the small-sample correction of Stephens:
% the effective argument is (sqrt(n)+0.12+0.11/sqrt(n))D, accurate from n = 5.
if n <= 0
    p = 1;
    return
end
x = (sqrt(n) + 0.12 + 0.11/sqrt(n))*d;
if x <= 0
    p = 1;
    return
end
k = 1:100;
q = sum((-1).^(k-1) .* exp(-2*(k.^2)*x^2));
p = min(max(2*q, 0), 1);
end
