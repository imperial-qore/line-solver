function [P, EN, P0, res] = qsys_mm1k_transient(lambda, mu, K, n0, t, varargin)
% [P, EN, P0, RES] = QSYS_MM1K_TRANSIENT(LAMBDA, MU, K, N0, T, 'tol', TOL, 'method', M)
%
% Transient queue-length distribution of the M/M/1/K queue (K counts the job
% in service) started with N0 jobs: P(r, j+1) = P(N(T(r)) = j | N(0) = N0),
% j = 0..K, the mean EN(r) = E[N(T(r))] and the empty probability
% P0(r) = P(N(T(r)) = 0), for any load rho = LAMBDA/MU. P(:, K+1) is the
% time-t blocking probability seen by a Poisson arrival; as T grows it tends
% to the stationary loss probability of qsys_mm1k_loss (RES.pi is the
% stationary law).
%
% Methods ('method', default 'auto'):
%  'spectral'  the eigen-expansion of Takacs, as given in Rubino 2020 eqs.
%       (3.5)-(3.6), here for any N0 = i:
%         P_ij(t) = pi_j + 2/(K+1) rho^{(j-i)/2} sum_{h=1}^{K}
%                   e^{g_h t} w_h(i) w_h(j)/(1 + rho - 2 sqrt(rho) cos th_h),
%         th_h = h pi/(K+1), g_h = -(lambda+mu) + 2 sqrt(lambda mu) cos th_h,
%         w_h(j) = sqrt(rho) sin((j+1) th_h) - sin(j th_h),
%       valid for rho = 1 as well. The rho^{(j-i)/2} prefactors make it
%       ill-conditioned when rho^{K/2} is far from 1: RES.kappa bounds the
%       amplification and the absolute error is about kappa*eps.
%  'uniformization'  Jensen's method on the K+1 states at rate LAMBDA+MU
%       (Rubino 2020 Sec. 2.2; Rubino-Krinik 2021 Sec. 2) with a rigorously
%       bounded Poisson window: absolute error <= RES.errBound (<= TOL) on
%       every probability, cost O(K (LAMBDA+MU) T).
%  'auto'  'spectral' when kappa*eps <= TOL, else 'uniformization'.
%
% RES fields: rho, method, kappa, errBound (per time), pi, tol.
%
% References: G. Rubino, "Transient analysis of Markovian queueing systems: a
% survey with focus on closed-forms and uniformization", Advanced Trends in
% Queueing Theory 2, ISTE/Wiley, 2020; L. Takacs, Introduction to the Theory
% of Queues, Oxford University Press, 1962.
%
% Python twin: line_solver.api.qsys.qsys_mm1k_transient.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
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
if ~isscalar(lambda) || ~isnumeric(lambda) || ~isfinite(lambda) || lambda <= 0
    line_error('LINE:input:Argument', mfilename, 'lambda must be finite and positive');
end
if ~isscalar(mu) || ~isnumeric(mu) || ~isfinite(mu) || mu <= 0
    line_error('LINE:input:Argument', mfilename, 'mu must be finite and positive');
end
if ~isscalar(K) || ~isnumeric(K) || ~isfinite(K) || K ~= round(K) || K < 1
    line_error('LINE:input:Argument', mfilename, 'K must be an integer >= 1');
end
if ~isscalar(n0) || ~isnumeric(n0) || ~isfinite(n0) || n0 ~= round(n0) || n0 < 0
    line_error('LINE:input:Argument', mfilename, 'n0 must be an integer >= 0');
end
if n0 > K
    line_error('LINE:input:Argument', mfilename, 'n0 must not exceed K');
end
if isempty(t) || ~isnumeric(t) || any(~isfinite(t(:))) || any(t(:) < 0)
    line_error('LINE:input:Argument', mfilename, 't must be a nonempty vector of finite nonnegative times');
end
if ~isscalar(tol) || ~isnumeric(tol) || ~isfinite(tol) || tol <= 0 || tol >= 1
    line_error('LINE:input:Argument', mfilename, 'tol must lie in (0, 1)');
end
if ~any(strcmp(method, {'auto', 'spectral', 'uniformization'}))
    line_error('LINE:input:Argument', mfilename, 'method must be ''auto'', ''spectral'' or ''uniformization''');
end
lam = double(lambda);
mu = double(mu);
K = double(K);
i = double(n0);
t = double(t(:))';
nt = numel(t);
rho = lam/mu;
sr = sqrt(rho);
jv = 0:K;
% stationary law (the t -> inf limit), in the log domain
if rho == 1
    piv = ones(1, K + 1)/(K + 1);
else
    e = jv*log(rho);
    e = exp(e - max(e));
    piv = e/sum(e);
end
h = 1:K;
th = h*pi/(K + 1);
den = 1 + rho - 2*sr*cos(th);
A = max(exp(0.5*(jv - i)*log(rho)));
kappa = A*sum(2*(1 + sr)^2./((K + 1)*den)) + 1;
if strcmp(method, 'auto')
    if kappa*eps <= tol
        method = 'spectral';
    else
        method = 'uniformization';
    end
end
P = zeros(nt, K + 1);
eb = zeros(nt, 1);
if strcmp(method, 'spectral')
    g = -(lam + mu) + 2*sqrt(lam*mu)*cos(th);
    W = sr*sin((jv' + 1)*th) - sin(jv'*th);          % (K+1) x K
    pref = exp(0.5*(jv - i)*log(rho));
    coef = W(i + 1, :)./den;
    for r = 1:nt
        s = W*(exp(g*t(r)).*coef)';
        P(r, :) = piv + 2/(K + 1)*pref.*s';
        eb(r) = kappa*eps;
    end
else
    Lam = lam + mu;
    p = lam/Lam;
    q = mu/Lam;
    nLs = zeros(nt, 1);
    nRs = zeros(nt, 1);
    ws = cell(nt, 1);
    for r = 1:nt
        [nLs(r), nRs(r), ws{r}, eb(r)] = qsys_transient_poiswin(Lam*t(r), tol);
    end
    nRmax = max(nRs);
    v = zeros(1, K + 1);
    v(i + 1) = 1;
    for n = 0:nRmax
        for r = 1:nt
            if n >= nLs(r) && n <= nRs(r)
                P(r, :) = P(r, :) + ws{r}(n - nLs(r) + 1)*v;
            end
        end
        if n < nRmax
            vn = zeros(1, K + 1);
            vn(1) = q*v(1) + q*v(2);
            vn(2:K) = p*v(1:K-1) + q*v(3:K+1);
            vn(K + 1) = p*v(K) + p*v(K + 1);
            v = vn;
        end
    end
end
EN = P*jv';
P0 = P(:, 1);
res = struct();
res.rho = rho;
res.method = method;
res.kappa = kappa;
res.errBound = eb;
res.pi = piv;
res.tol = tol;
end
