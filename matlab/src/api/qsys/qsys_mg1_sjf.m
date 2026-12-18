function [W, rho_total, res] = qsys_mg1_sjf(lambda, mu, cs)
% QSYS_MG1_SJF Mean response times of the M/G/1 queue with non-preemptive shortest job first.
%
% [W, RHO] = QSYS_MG1_SJF(LAMBDA, MU, CS) computes the per-class mean
% response time of an M/G/1 queue with non-preemptive shortest processing
% time first (SPT/SJF): when the server frees up it starts the waiting job
% with the smallest service requirement, which is known on arrival. For a
% job of size x (Phipps 1956; Adan-Resing Sec. 9.3),
%
%   E[W(x)] = (LAMBDA E[S^2]/2) / (1 - rho(x))^2,   rho(x) = LAMBDA int_0^x t f(t) dt,
%
% with f the overall (mixture) job-size density. The per-class mean is
% E[T_r] = int_0^inf E[W(x)] f_r(x) dx + 1/MU_r, which is exact because the
% waiting time depends only on the job size. The integrals use cumulative
% trapezoidal quadrature on a common grid.
%
% Each class has a job-size distribution matched to (mean 1/MU_r, scv CS_r^2):
% exponential when CS_r = 1, a balanced two-phase hyperexponential when
% CS_r > 1 and a Tijms mixture of Erlang-(k-1)/Erlang-k when CS_r < 1, as in
% QSYS_MG1_SRPT. E[S^2] uses the exact class moments.
%
% Outputs:
%   W   - per-class mean response times (column, original class order)
%   RHO - Q/(1+Q) with Q = sum(LAMBDA.*W) (qsys convention)
%   RES - struct with meanSojournTime, meanWaitingTime, meanQueueLength
%         (per class), utilization, conservationResidual (the size-weighted
%         work LAMBDA int x f(x) E[W(x)] dx minus the Kleinrock invariant
%         rho LAMBDA E[S^2]/(2(1-rho)); zero up to quadrature error), analyzer
%
% References:
%   T. E. Phipps, Machine repair as a priority waiting-line problem,
%   Operations Research 4(1):76-85, 1956.
%   I. Adan and J. Resing, Queueing Systems, TU Eindhoven, 2015, Sec. 9.3.
%
% See also QSYS_MG1_SRPT, QSYS_MG1_PRIO, QSYS_MG1_CONSERVATION
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lambda = reshape(lambda, [], 1);
mu = reshape(mu, [], 1);
cs = reshape(cs, [], 1);
if ~isequal(length(lambda), length(mu), length(cs))
    line_error('LINE:input:Argument', mfilename, 'lambda, mu and cs must have the same length');
end
if any(lambda <= 0) || any(mu <= 0) || any(cs < 0)
    line_error('LINE:input:Argument', mfilename, 'lambda and mu must be positive, cs non-negative');
end
K = length(lambda);
lambda_total = sum(lambda);
p = lambda / lambda_total;
rho_util = sum(lambda ./ mu);
if rho_util >= 1
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: rho = %g >= 1', rho_util));
end
if any(cs == 0) || all(cs == 1)
    % Use analytic exponential truncated moments for mixtures of exponential branches.
    % A deterministic class puts an atom in the size law, which the grid below
    % cannot carry (the Tijms fit needs cs > 0, and the trapezoid rule smears
    % the jump of rho(x)). Use the exact quadrature over the same two-moment
    % laws plus the point mass, with rho-(x) and rho+(x) at an atom (equal sizes
    % served FCFS, Cobham); see private/qsys_mg1_sizequad.
    lES2 = sum(lambda .* (1 + cs.^2) ./ mu.^2);
    Wq = qsys_mg1_sizequad(lambda, mu, cs, 'sjf');
    W = Wq + 1 ./ mu;
    Q = sum(lambda .* W);
    rho_total = Q / (1 + Q);
    if nargout > 2
        res = struct();
        res.meanSojournTime = W;
        res.meanWaitingTime = Wq;
        res.meanQueueLength = lambda .* W;
        res.utilization = rho_util;
        res.conservationResidual = sum(lambda .* qsys_mg1_sizequad(lambda, mu, cs, 'sjfx')) ...
            - rho_util * lES2 / (2 * (1 - rho_util));
        res.analyzer = 'two-moment:M/G/1-SJF';
        if all(cs == 0), res.analyzer = 'exact:M/G/1-SJF'; end
    end
    return
end
fits = cell(K, 1);
rate_min = Inf;
rate_max = 0;
for r = 1:K
    fits{r} = sjf_fit(mu(r), cs(r));
    rate_min = min(rate_min, fits{r}.rate_min);
    rate_max = max(rate_max, fits{r}.rate_max);
end
xmax = 40.0 / rate_min;
for r = 1:K
    if strcmp(fits{r}.type, 'erlmix')
        % An Erlang-k phase rate does not bound the law, whose mass sits near
        % k/rate: also cover k + 15 sqrt(k) phases, or the grid ends before
        % the mean once k > 40 (cs < 0.16 gave W ~ 0).
        xmax = max(xmax, (fits{r}.k + 15 * sqrt(fits{r}.k)) / fits{r}.rate);
    end
end
N = min(2000000, max(20000, ceil(200.0 * rate_max / rate_min)));
x = linspace(0.0, xmax, N + 1)';
fmix = zeros(N + 1, 1);
for r = 1:K
    fmix = fmix + p(r) * sjf_pdf(fits{r}, x);
end
rho_x = lambda_total * cumtrapz(x, x .* fmix);
denom = max(1.0 - rho_x, 1e-12);
lES2 = sum(lambda .* (1 + cs.^2) ./ mu.^2);
Wx = (lES2 / 2) ./ denom.^2;
Wq = zeros(K, 1);
for r = 1:K
    Wq(r) = trapz(x, Wx .* sjf_pdf(fits{r}, x));
end
W = Wq + 1 ./ mu;
Q = sum(lambda .* W);
rho_total = Q / (1 + Q);
if nargout > 2
    res = struct();
    res.meanSojournTime = W;
    res.meanWaitingTime = Wq;
    res.meanQueueLength = lambda .* W;
    res.utilization = rho_util;
    res.conservationResidual = lambda_total * trapz(x, x .* fmix .* Wx) - rho_util * lES2 / (2 * (1 - rho_util));
    res.analyzer = 'two-moment:M/G/1-SJF';
end
end


function fit = sjf_fit(mu, cs)
% Match a job-size distribution to mean 1/mu and scv cs^2.
% Returns a struct with a type tag, parameters, and phase-rate bounds.
mean_x = 1.0 / mu;
c2 = cs^2;
if abs(c2 - 1.0) < 1e-9
    % Exponential
    fit.type = 'exp';
    fit.rate = mu;
    fit.rate_min = mu;
    fit.rate_max = mu;
elseif c2 > 1.0
    % Two-phase balanced-means hyperexponential (matches mean and scv)
    pr = 0.5 * (1.0 + sqrt((c2 - 1.0) / (c2 + 1.0)));
    r1 = 2.0 * pr * mu;
    r2 = 2.0 * (1.0 - pr) * mu;
    fit.type = 'h2';
    fit.p = pr;
    fit.r1 = r1;
    fit.r2 = r2;
    fit.rate_min = min(r1, r2);
    fit.rate_max = max(r1, r2);
else
    % Tijms mixture of Erlang-(k-1) and Erlang-k with common rate
    k = ceil(1.0 / c2);
    pr = (1.0 / (1.0 + c2)) * (k * c2 - sqrt(k * (1.0 + c2) - k * k * c2));
    rate = (k - pr) / mean_x;
    fit.type = 'erlmix';
    fit.k = k;
    fit.p = pr;
    fit.rate = rate;
    fit.rate_min = rate;
    fit.rate_max = rate;
end
end


function y = sjf_pdf(fit, x)
% Job-size probability density evaluated on the grid x.
switch fit.type
    case 'exp'
        y = fit.rate * exp(-fit.rate * x);
    case 'h2'
        y = fit.p * fit.r1 * exp(-fit.r1 * x) ...
            + (1.0 - fit.p) * fit.r2 * exp(-fit.r2 * x);
    otherwise % 'erlmix'
        y = fit.p * erlang_pdf(fit.k - 1, fit.rate, x) ...
            + (1.0 - fit.p) * erlang_pdf(fit.k, fit.rate, x);
end
end


function y = sjf_tail(fit, x)
% Complementary CDF P(X > x) evaluated on the grid x.
switch fit.type
    case 'exp'
        y = exp(-fit.rate * x);
    case 'h2'
        y = fit.p * exp(-fit.r1 * x) + (1.0 - fit.p) * exp(-fit.r2 * x);
    otherwise % 'erlmix'
        y = fit.p * erlang_tail(fit.k - 1, fit.rate, x) ...
            + (1.0 - fit.p) * erlang_tail(fit.k, fit.rate, x);
end
end


function y = erlang_pdf(n, rate, x)
% Erlang-n (shape n, given rate) density, computed in log space to avoid
% overflow when rate*x is large. n=0 is a point mass at 0 (density 0 for x>0).
% f(x) = rate * pois(n-1; rate*x), pois(m;t) = exp(-t) t^m / m!.
if n <= 0
    y = zeros(size(x));
else
    t = rate * x;
    m = n - 1;
    logp = m * log(t) - t - gammaln(m + 1);   % log Poisson(m; t)
    logp(t <= 0) = -Inf;                        % t=0 => pois(m>0)=0
    if m == 0
        logp(t <= 0) = 0;                       % pois(0;0)=1
    end
    y = rate * exp(logp);
end
end


function y = erlang_tail(n, rate, x)
% Erlang-n complementary CDF P(X>x) = sum_{j=0}^{n-1} exp(-rate x)(rate x)^j/j!
% (upper Poisson tail), computed in log space. n=0 tail is 0 for x>0.
if n <= 0
    y = zeros(size(x));
else
    t = rate * x;
    y = zeros(size(x));
    for j = 0:(n - 1)
        logp = j * log(t) - t - gammaln(j + 1);
        logp(t <= 0) = -Inf;
        if j == 0
            logp(t <= 0) = 0;
        end
        y = y + exp(logp);
    end
end
end
