function [grad, info] = sim_fd_emcfd(fhat, x0, n, varargin)
% SIM_FD_EMCFD Gradient of a noisy function by central differences with a tuned step.
%
% [GRAD, INFO] = SIM_FD_EMCFD(FHAT, X0, N) estimates f'(X0) from N
% differencing pairs (2N calls) of the noisy evaluator FHAT, with the
% perturbation size chosen by the Estimation-Minimization Central
% Finite-Difference (EM-CFD) scheme of Li and Lam (2020).
%
% FHAT(X, K) returns a noisy, unbiased estimate of f(X): a scalar, or a vector
% of M components that are differentiated together. K in 1..N is the
% replication index, which a simulation caller maps to a seed. Both
% evaluations of pair K receive the same K, so a caller may pair them with
% common random numbers; distinct pairs must be independent.
%
% THE STEP IS NOT GUESSED, IT IS ESTIMATED. The MSE of the central difference
% averaged over n2 pairs at step d is
%   B^2 d^4 + sigma^2 / (2 n2 d^2),   B = f'''(x0)/6,  sigma^2 = Var fhat(x0),
% minimized at d* = (sigma^2 / (4 n2 B^2))^(1/6). Both constants are unknown,
% so the scheme runs in two stages:
%   E-stage  n1 = max(3, floor(lambda*N)) pairs at varied pilot steps d_i
%            (see SIM_FD_EMCFD_PILOT_DELTAS). The differences are regressed on
%            2d and 2d^3 (Li and Lam, eq. (2)) to estimate B, and sigma^2 is
%            estimated from the regression residuals. (Eq. (3) takes the raw
%            sample variance of the differences, which at a finite pilot step
%            also counts the 2 d f' signal spread; the residual form removes it
%            and agrees with eq. (3) asymptotically.)
%   M-stage  the remaining n2 = N - n1 pairs at d*, whose average quotient is
%            returned. Li and Lam show the result attains the optimal
%            first-order MSE 3 (B^2 sigma^4 / (16 n^2))^(1/3) as lambda -> 0.
% For a vector output one step serves all components:
%   d*^6 = sum_j w_j sigma_j^2 / (4 n2 sum_j w_j B_j^2),
% the minimizer of the weighted sum of the component MSEs. The default weights
% are 1/fbar_j^2 (relative error, fbar_j the pilot mean of component j), with
% zero weight where fbar_j vanishes.
%
% [...] = SIM_FD_EMCFD(..., 'lambda', L, 'pilotScale', S, 'minStep', A,
%   'maxStep', B, 'weights', W) sets
%   L  E-stage allocation ratio in (0,1), default 0.2
%   S  standard deviation of the pilot step law in units of x, default 0.1
%   A, B  bounds on every step used, default 0 and Inf
%   W  per-component weights of the step criterion, default as above
%
% INFO carries delta (M-stage step), B, sigma2 (E-stage estimates, 1 x M),
% pilotGrad (E-stage regression slope), pilotDeltas, weights, stderr (standard
% error of GRAD), n1, n2 and nevals.
%
% Example:
%   f = @(x, k) sin(x) + 0.01*randn;              % noisy oracle
%   [g, info] = sim_fd_emcfd(f, 0, 200);          % g ~ 1, info.delta tuned
%
% Reference: H. Li, H. Lam, "Optimally Tuning Finite-Difference Estimators",
% Proceedings of the 2020 Winter Simulation Conference, 457-468, 2020.
%
% See also SIM_FD_EMCFD_PILOT_DELTAS, NetworkSolver/getSensitivityTable
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

opts = struct('lambda', 0.2, 'pilotscale', 0.1, 'minstep', 0, 'maxstep', Inf, 'weights', []);
if mod(numel(varargin), 2) ~= 0
    line_error(mfilename, 'Options must be given as name-value pairs.');
end
for a = 1:2:numel(varargin)
    key = lower(varargin{a});
    if ~isfield(opts, key)
        line_error(mfilename, sprintf('Unknown option ''%s''.', varargin{a}));
    end
    opts.(key) = varargin{a+1};
end
if ~isscalar(n) || n ~= floor(n) || n < 4
    line_error(mfilename, sprintf('sim_fd_emcfd needs at least 4 differencing pairs, got %g.', n));
end
lambda = opts.lambda;
if ~isscalar(lambda) || ~(lambda > 0 && lambda < 1)
    line_error(mfilename, 'The allocation ratio lambda must lie in (0,1).');
end
ps = opts.pilotscale;
if ~isscalar(ps) || ~(ps > 0) || ~isfinite(ps)
    line_error(mfilename, 'The pilot scale must be a positive finite number.');
end
minStep = opts.minstep; maxStep = opts.maxstep;
if ~(minStep >= 0) || ~(maxStep > 0) || minStep > maxStep
    line_error(mfilename, 'The step bounds must satisfy 0 <= minStep <= maxStep, maxStep > 0.');
end
n1 = max(3, floor(lambda * n));
if n1 >= n
    line_error(mfilename, sprintf('The E-stage (%d pairs) leaves no pair for the M-stage; increase n.', n1));
end
n2 = n - n1;

% ---- E-stage ------------------------------------------------------------
d = sim_fd_emcfd_pilot_deltas(n1, ps, maxStep);
Y = [];
fsum = [];
for i = 1:n1
    fp = ev(fhat, x0 + d(i), i);
    fm = ev(fhat, x0 - d(i), i);
    if i == 1
        Y = zeros(n1, numel(fp));
        fsum = zeros(1, numel(fp));
    end
    Y(i, :) = fp - fm;
    fsum = fsum + fp + fm;
end
m = size(Y, 2);
fbar = fsum / (2 * n1);
s2 = sum(d.^2); s4 = sum(d.^4); s6 = sum(d.^6);
s1y = d.' * Y;
s3y = (d.^3).' * Y;
det = s2 * s6 - s4^2;
if det <= 0
    line_error(mfilename, 'The pilot steps are degenerate; increase pilotScale.');
end
B = (s2 * s3y - s4 * s1y) / (2 * det);
beta1 = (s6 * s1y - s4 * s3y) / (2 * det);
resid = Y - (2 * d) * beta1 - (2 * d.^3) * B;
% Var(y) -> 2 sigma^2 as d -> 0, and the fit spends two degrees of freedom.
sigma2 = sum(resid.^2, 1) / (n1 - 2) / 2;

if isempty(opts.weights)
    w = zeros(1, m);
    nz = abs(fbar) > 0;
    w(nz) = 1 ./ fbar(nz).^2;
    if ~any(nz)
        w(:) = 1;
    end
else
    w = reshape(opts.weights, 1, []);
    if numel(w) ~= m || any(w < 0) || any(~isfinite(w))
        line_error(mfilename, sprintf('The weights must be %d finite non-negative values.', m));
    end
end

num = sum(w .* sigma2);
den = sum(w .* B.^2);
if den > 0 && num > 0
    delta = (num / (4 * n2 * den))^(1/6);
elseif den > 0
    delta = minStep;              % no noise: the bias alone sets the step
elseif isfinite(maxStep)
    delta = maxStep;
else
    delta = max(d);
end
delta = min(max(delta, minStep), maxStep);
if ~(delta > 0)
    delta = max(d);
end

% ---- M-stage ------------------------------------------------------------
Q = zeros(n2, m);
for k = 1:n2
    idx = n1 + k;
    Q(k, :) = (ev(fhat, x0 + delta, idx) - ev(fhat, x0 - delta, idx)) / (2 * delta);
end
grad = mean(Q, 1);
if n2 > 1
    stderr = std(Q, 0, 1) / sqrt(n2);
else
    stderr = nan(1, m);
end

info = struct('delta', delta, 'B', B, 'sigma2', sigma2, 'pilotGrad', beta1, ...
    'pilotDeltas', d, 'weights', w, 'stderr', stderr, 'n1', n1, 'n2', n2, ...
    'nevals', 2 * n);
end

function v = ev(fhat, x, k)
v = reshape(double(fhat(x, k)), 1, []);
end
