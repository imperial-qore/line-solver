function [P, EN, P0, res] = qsys_mm1_transient(lambda, mu, n0, t, nmax, varargin)
% [P, EN, P0, RES] = QSYS_MM1_TRANSIENT(LAMBDA, MU, N0, T, NMAX, 'tol', TOL, 'method', M)
%
% Transient queue-length distribution of the M/M/1 queue started with N0
% jobs: P(r, j+1) = P(N(T(r)) = j | N(0) = N0), j = 0..NMAX, the mean number
% in system EN(r) = E[N(T(r))] over ALL states, and the empty probability
% P0(r) = P(N(T(r)) = 0), for any load rho = LAMBDA/MU (< 1, = 1 or > 1).
%
% NMAX may be omitted or [], in which case it is the smallest index beyond
% which the mass is <= TOL at every requested time. T is a vector of times
% >= 0 (T = 0 returns the initial condition exactly).
%
% Methods ('method', default 'auto'):
%  'uniformization'  Jensen's uniformization at rate LAMBDA+MU with the
%       closed form of the n-step probabilities of the uniformized chain
%       (Rubino 2020, eqs. (4.1)-(4.6)),
%         (U^n)(i,j) = p^u q^v [C(n,v) - C(n,v-i-1)] + rho^j C_{n,i+j+1},
%         C_{n,m} = sum_{k=0}^{floor((n-m)/2)} (n+1-2k)/(n+1) C(n+1,k) p^k q^(n-k),
%       p = LAMBDA/(LAMBDA+MU), q = 1-p, u = (n+j-i)/2, v = (n-j+i)/2: the
%       walk killed below 0 (reflection principle, eq. (4.4)) plus the walk
%       from 0 (eqs. (4.1)-(4.2)) through the generating-function identity of
%       Leguesdron et al. (1993) and reversibility (4.3). All terms are
%       positive; with the Poisson weight each one is a product of two
%       Poisson pmfs, summed in the log domain with Loader's saddle-point
%       pmf, so there is no cancellation, overflow or log-gamma rounding.
%       The Poisson series is cut to a window [nL, nR] whose left-out mass is
%       bounded rigorously (trimmed mass plus a Chernoff bound), so every
%       probability has absolute truncation error <= RES.errBound (<= TOL)
%       and the mean <= RES.errBoundMean (Rubino 2020 Secs. 2.2 and 4.1).
%       Cost O(x^1.5), x = (LAMBDA+MU) T.
%  'bessel'  the classical modified-Bessel form (Rubino 2020 eq. (3.3), with
%       the exponent of I_{j+1} corrected to (j-1)/2, here for any N0):
%         p_j(t) = e^{-(lambda+mu)t} [ rho^{(j-i)/2} I_{j-i}(z)
%                  + rho^{(j-i-1)/2} I_{j+i+1}(z)
%                  + (1-rho) rho^j sum_{k>=j+i+2} rho^{-k/2} I_k(z) ],
%       z = 2t sqrt(lambda mu), with exponentially scaled Bessel functions
%       continued by a stable ratio recurrence where they underflow. Cost
%       O(x). RES.errBound is the Chernoff bound on P(N(t) > J) for the state
%       truncation J plus the computed mass defect (a-posteriori).
%  'auto'  'uniformization' when (LAMBDA+MU) T <= 1000, else 'bessel',
%       decided per time point.
%
% Accuracy: against a 40-digit mpmath uniformization the absolute deviation
% is <= 1e-15 up to (LAMBDA+MU) T = 2200 and the relative one <= 1e-13 on
% every probability above 1e-12; the two methods agree to <= 4e-15 up to
% (LAMBDA+MU) T = 20000.
%
% RES fields: rho, nmax, tol, method (cell, one per time), errBound,
% errBoundMean, tailMass (computed mass beyond NMAX), window ([nL nR] per
% time, NaN for 'bessel').
%
% References: G. Rubino, "Transient analysis of Markovian queueing systems: a
% survey with focus on closed-forms and uniformization", Advanced Trends in
% Queueing Theory 2, ISTE/Wiley, 2020; G. Rubino, A. Krinik, "The
% exponential-dual matrix method: applications to Markov chain analysis",
% Contemp. Math. 774, AMS, 2021.
%
% Python twin: line_solver.api.qsys.qsys_mm1_transient.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 5
    nmax = [];
end
tol = 1e-14;
method = 'auto';
if mod(numel(varargin), 2) ~= 0
    line_error('LINE:input:Argument', mfilename, 'options must be name-value pairs');
end
for a = 1:2:numel(varargin)
    switch lower(varargin{a})
        case 'tol'
            tol = varargin{a+1};
        case 'method'
            method = lower(varargin{a+1});
        otherwise
            line_error('LINE:input:Argument', mfilename, sprintf('unknown option ''%s''; use ''tol'' or ''method''', varargin{a}));
    end
end
[lam, mu] = mm1t_check_rates(lambda, mu);
i = mm1t_check_int(n0, 'n0', 0);
t = mm1t_check_times(t);
tol = mm1t_check_tol(tol);
if ~any(strcmp(method, {'auto', 'uniformization', 'bessel'}))
    line_error('LINE:input:Argument', mfilename, 'method must be ''auto'', ''uniformization'' or ''bessel''');
end
nt = numel(t);
fulls = cell(1, nt);
eb = zeros(nt, 1);
ebm = zeros(nt, 1);
meths = cell(nt, 1);
wins = NaN(nt, 2);
for r = 1:nt
    if t(r) == 0
        f = zeros(1, i + 1);
        f(i + 1) = 1;
        fulls{r} = f;
        meths{r} = 'exact';
        wins(r, :) = [0 0];
        continue
    end
    x = (lam + mu)*t(r);
    m = method;
    if strcmp(m, 'auto')
        if x <= 1000
            m = 'uniformization';
        else
            m = 'bessel';
        end
    end
    if strcmp(m, 'uniformization')
        [fulls{r}, eb(r), ebm(r), wins(r, :)] = mm1t_uniformization(lam, mu, i, t(r), tol);
    else
        [fulls{r}, eb(r), ebm(r)] = mm1t_bessel(lam, mu, i, t(r));
    end
    meths{r} = m;
end
% assemble, compute the mean over all states, then cut at nmax
Jall = max(cellfun(@numel, fulls)) - 1;
F = zeros(nt, Jall + 1);
for r = 1:nt
    F(r, 1:numel(fulls{r})) = fulls{r};
end
EN = F*(0:Jall)';
tails = fliplr(cumsum(fliplr(F), 2));      % tails(:, m+1) = sum_{j >= m}
if isempty(nmax)
    idx = find(max(tails, [], 1) > tol, 1, 'last');
    if isempty(idx)
        nmax = 0;
    else
        nmax = idx - 1;
    end
else
    nmax = mm1t_check_int(nmax, 'nmax', 0);
end
if nmax > Jall
    P = zeros(nt, nmax + 1);
    P(:, 1:Jall+1) = F;
    tail = zeros(nt, 1);
else
    P = F(:, 1:nmax+1);
    if nmax + 1 <= Jall
        tail = tails(:, nmax + 2);
    else
        tail = zeros(nt, 1);
    end
end
P0 = P(:, 1);
res = struct();
res.rho = lam/mu;
res.nmax = nmax;
res.tol = tol;
res.method = meths;
res.errBound = eb;
res.errBoundMean = ebm;
res.tailMass = tail;
res.window = wins;
end

function [full, bound, errmean, win] = mm1t_uniformization(lam, mu, i, t, tol)
x = (lam + mu)*t;
[nL, nR, w, bound, left, right] = qsys_transient_poiswin(x, tol);
full = zeros(1, i + nR + 1);
a = lam*t;
b = mu*t;
logrho = log(lam/mu);
for n = nL:nR
    row = mm1t_row(n, i, a, b, logrho);
    full(1:numel(row)) = full(1:numel(row)) + row;
end
errmean = (i + nL)*left + i*right + x*(w(end) + right);
win = [nL nR];
end

function row = mm1t_row(n, i, a, b, logrho)
% Poisson-weighted n-step row w_n (U^n)(i, 0..i+n) of the uniformized chain:
% w_n C(n,v) p^u q^v = Pois(u; a) Pois(v; b) and
% w_n rho^j phi_{n,k} = (n+1-2k) Pois(k; a) Pois(n+1-k; b) rho^j / b.
row = zeros(1, i + n + 1);
vmax = min(n, floor((n + i)/2));
v = vmax:-1:0;                        % decreasing number of down steps
u = n - v;
j = i + n - 2*v;                      % 0-based states
keep = ones(size(v));
if vmax >= i + 1
    % r(v) = C(n, v-i-1)/C(n, v), direct at v = vmax, then by the
    % telescoping ratio r(v-1)/r(v) = (v-i-1)(n-v+1)/(v (n-v+i+2))
    l = 0:i;
    logr0 = sum(log1p((2*vmax - n - 1 - 2*l)./(n - vmax + 1 + l)));
    nv = vmax - i;                    % entries v = vmax..i+1
    vv = v(1:nv-1);
    steps = log1p(-(i + 1)./vv) + log1p(-(i + 1)./(n - vv + i + 2));
    logr = zeros(1, nv);
    logr(1) = logr0;
    if nv > 1
        logr(2:end) = logr0 + cumsum(steps);
    end
    keep(1:nv) = -expm1(min(logr, 0));
end
kval = exp(qsys_transient_lpois(u, a) + qsys_transient_lpois(v, b)).*keep;
row(j + 1) = row(j + 1) + kval;
if n >= i + 1
    kmax = floor((n - i - 1)/2);
    k = 0:kmax;
    logphi = log(n + 1 - 2*k) + qsys_transient_lpois(k, a) + qsys_transient_lpois(n + 1 - k, b) - log(b);
    logS = mm1t_logcumsumexp(logphi);
    jj = 0:(n - i - 1);
    kk = floor((n - i - 1 - jj)/2);
    row(1:n-i) = row(1:n-i) + exp(jj*logrho + logS(kk + 1));
end
end

function [full, bound, errmean] = mm1t_bessel(lam, mu, i, t)
rho = lam/mu;
logrho = log(rho);
z = 2*t*sqrt(lam*mu);
delta = (sqrt(mu) - sqrt(lam))^2;
% N(t) <= N(0) + A(t), A(t) ~ Poisson(lam t): truncate the states at J
J = i + ceil(lam*t + 12*sqrt(lam*t) + 40);
bound = mm1t_chernoff_upper(lam*t, J - i + 1);
kmax = J + i + 2 + ceil(12*sqrt(z) + 40);
while true
    logI = mm1t_log_ive(kmax, z);
    logterm = -0.5*(0:kmax)*logrho + logI - delta*t;
    tailok = logterm(end) < max(logterm) + log(eps) - 60 && logterm(end) <= logterm(end-1);
    if tailok || ~isfinite(logterm(end))
        break
    end
    kmax = 2*kmax;
end
logT = fliplr(mm1t_logcumsumexp(fliplr(logterm)));   % log sum_{k >= m}
jv = 0:J;
d = abs(jv - i);
t1 = exp(0.5*(jv - i)*logrho + logI(d + 1) - delta*t);
t2 = exp(0.5*(jv - i - 1)*logrho + logI(jv + i + 2) - delta*t);
t3 = (1 - rho)*exp(jv*logrho + logT(jv + i + 3));
full = max(t1 + t2 + t3, 0);
defect = abs(1 - sum(full));
errmean = J*defect + lam*t*bound;
bound = max(bound, defect);
end

function out = mm1t_log_ive(kmax, z)
% log(exp(-z) I_k(z)), k = 0..kmax, continued past the underflow of the
% scaled Bessel function by the ratios r_k = I_{k+1}(z)/I_k(z) from the
% stable backward recurrence r_{k-1} = 1/(2k/z + r_k).
vals = besseli(0:kmax, z, 1);
good = vals > 1e-290;
out = -Inf(1, kmax + 1);
out(good) = log(vals(good));
if all(good)
    return
end
k0 = find(good, 1, 'last') - 1;
if isempty(k0)
    k0 = 0;
    out(1) = log(besseli(0, z, 1));
end
ks = max(kmax, ceil(z)) + 60;
rr = zeros(1, ks + 1);                % rr(k+1) = r_k
rr(ks + 1) = z/((ks + 1) + sqrt((ks + 1)^2 + z^2));
for kk = ks:-1:(k0 + 1)
    rr(kk) = 1/(2*kk/z + rr(kk + 1));
end
out(k0+2:kmax+1) = out(k0 + 1) + cumsum(log(rr(k0+1:kmax)));
end

function s = mm1t_logcumsumexp(a)
s = a;
for k = 2:numel(a)
    hi = max(s(k-1), a(k));
    if hi == -Inf
        s(k) = -Inf;
    else
        s(k) = hi + log1p(exp(-abs(s(k-1) - a(k))));
    end
end
end

function b = mm1t_chernoff_upper(x, m)
u = (m - x)/x;
b = exp(-x*((1 + u)*log1p(u) - u));
end

function [lam, mu] = mm1t_check_rates(lam, mu)
if ~isscalar(lam) || ~isnumeric(lam) || ~isfinite(lam) || lam <= 0
    line_error('LINE:input:Argument', 'qsys_mm1_transient', 'lambda must be finite and positive');
end
if ~isscalar(mu) || ~isnumeric(mu) || ~isfinite(mu) || mu <= 0
    line_error('LINE:input:Argument', 'qsys_mm1_transient', 'mu must be finite and positive');
end
lam = double(lam);
mu = double(mu);
end

function v = mm1t_check_int(v, name, lo)
if ~isscalar(v) || ~isnumeric(v) || ~isfinite(v) || v ~= round(v) || v < lo
    line_error('LINE:input:Argument', 'qsys_mm1_transient', sprintf('%s must be an integer >= %d', name, lo));
end
v = double(v);
end

function t = mm1t_check_times(t)
if isempty(t) || ~isnumeric(t) || any(~isfinite(t(:))) || any(t(:) < 0)
    line_error('LINE:input:Argument', 'qsys_mm1_transient', 't must be a nonempty vector of finite nonnegative times');
end
t = double(t(:))';
end

function tol = mm1t_check_tol(tol)
if ~isscalar(tol) || ~isnumeric(tol) || ~isfinite(tol) || tol <= 0 || tol >= 1
    line_error('LINE:input:Argument', 'qsys_mm1_transient', 'tol must lie in (0, 1)');
end
tol = double(tol);
end
