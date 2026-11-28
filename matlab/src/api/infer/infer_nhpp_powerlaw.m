function result = infer_nhpp_powerlaw(times, T, varargin)
% INFER_NHPP_POWERLAW Maximum likelihood power-law NHPP fit from one sample path.
%
% RESULT = INFER_NHPP_POWERLAW(TIMES, T) fits the power-law integrated rate
% function Lambda(t) = (alpha t)^beta, i.e. rate lambda(t) = alpha beta
% (alpha t)^(beta-1), to ONE observed sequence of arrival times in (0,T].
%
% THE LIKELIHOOD. For an NHPP observed on [0,T] the log-likelihood is
%   ln L = sum_i ln lambda(T_i) - Lambda(T),
% which for the power law is N beta ln alpha + N ln beta + (beta-1) sum ln T_i
% - (alpha T)^beta. The score equations solve in closed form:
%   betahat = N / (N ln T - sum_i ln T_i),   alphahat = N^(1/betahat) / T,
% so the fitted Lambda passes through (T,N) like the nonparametric estimators.
% The inverse of the observed information matrix (the negated Hessian at the
% MLE) estimates the covariance of (alphahat, betahat); its diagonal gives the
% asymptotically exact Wald intervals est -/+ z_{alpha/2} se. A beta interval
% that excludes 1 is evidence that the rate changes over time.
%
% Options:
%   'alpha' : significance level of the Wald intervals (default 0.05)
%
% Returns a struct with fields
%   n        number of arrivals N
%   T        observation horizon
%   scale    alphahat (the power-law scale alpha)
%   shape    betahat (the power-law shape beta)
%   loglik   maximised log-likelihood
%   info     2-by-2 observed information matrix, order (alpha, beta)
%   cov      inv(info)
%   se       1-by-2 standard errors sqrt(diag(cov))
%   scaleCI  1-by-2 Wald interval for alpha
%   shapeCI  1-by-2 Wald interval for beta
%
% Reference: B. L. Nelson, L. M. Leemis (2020). The ease of fitting but futility
% of testing a nonstationary Poisson process from one sample path. Proc. Winter
% Simulation Conference, 266-276, Section 3.2.
%
% See also INFER_NHPP_LEEMIS, INFER_NHPP_KS, NHPP.FIT.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

options = struct('alpha', 0.05);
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
if ~(options.alpha > 0 && options.alpha < 1)
    line_error(mfilename, 'alpha must lie in (0,1).');
end
if ~(isscalar(T) && isfinite(T) && T > 0)
    line_error(mfilename, 'The horizon T must be a positive finite scalar.');
end
t = times(:).';
n = numel(t);
if n < 1
    line_error(mfilename, 'At least one arrival is needed to fit the power law.');
end
if any(t <= 0) || any(t > T)
    line_error(mfilename, 'The arrival times must lie in (0,T].');
end

sumLog = sum(log(t));
denom = n * log(T) - sumLog;
if denom <= 0
    line_error(mfilename, 'Every arrival is at T, so the power-law shape is unbounded.');
end
b = n / denom;
a = n^(1/b) / T;
aT = a * T;
L = aT^b; % equals n at the MLE
lnaT = log(aT);

result.n = n;
result.T = T;
result.scale = a;
result.shape = b;
result.loglik = n*b*log(a) + n*log(b) + (b-1)*sumLog - L;
% Negated second derivatives of ln L, Nelson and Leemis (2020) Section 3.2.
Iaa = n*b/a^2 + b*(b-1)*a^(b-2)*T^b;
Iab = -n/a + a^(b-1)*T^b*(1 + b*lnaT);
Ibb = n/b^2 + L*lnaT^2;
info = [Iaa, Iab; Iab, Ibb];
C = inv(info);
se = sqrt(diag(C)).';
z = sim_norminv(1 - options.alpha/2);
result.info = info;
result.cov = C;
result.se = se;
result.scaleCI = [a - z*se(1), a + z*se(1)];
result.shapeCI = [b - z*se(2), b + z*se(2)];
end
