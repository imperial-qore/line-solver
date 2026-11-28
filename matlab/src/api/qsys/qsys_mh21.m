function result = qsys_mh21(lambda, p1, mu1, mu2, varargin)
% QSYS_MH21 Exact analysis of the M/H2/1 queue.
%
% RESULT = QSYS_MH21(LAMBDA, P1, MU1, MU2) analyzes Poisson arrivals of rate
% LAMBDA and hyperexponential service: rate MU1 with probability P1, rate MU2
% with probability P2 = 1-P1, rho = LAMBDA (P1/MU1 + P2/MU2) < 1. With
% a_i = LAMBDA/MU_i and z_1, z_2 the roots of
%
%   a_1 a_2 z^2 - (a_1 + a_2 + a_1 a_2) z + 1 + a_1 + a_2 - rho = 0,
%   C_1 = (z_1-1)(1-rho z_2)/(z_1-z_2),  C_2 = (z_2-1)(1-rho z_1)/(z_2-z_1),
%
% P_n = C_1 z_1^-n + C_2 z_2^-n and P(T > t) = pi_a exp(-mu_a t) + pi_b exp(-mu_b t)
% with pi_a = C_1 z_1/(z_1-1), mu_a = LAMBDA (z_1-1) (and likewise for b). The
% waiting time has P(W > t) = w_a exp(-mu_a t) + w_b exp(-mu_b t), with weights
% from the residues of the Pollaczek-Khinchine transform. Moments follow
% from the M/G/1 formulas with E[S^n] = n! (P1/MU1^n + P2/MU2^n).
%
% Options:
%   'tPoints', T     - waiting and sojourn time CDFs at T
%   'percentiles', P - percentiles of W and T (P in percent)
%   'nmax', NMAX     - length of queueLengthDist (default: tail below 1e-14)
%
% Returns a struct with the fields of QSYS_MD1 plus roots ([z_1 z_2]),
% sojournRates ([mu_a mu_b]), sojournWeights ([pi_a pi_b]), waitingWeights,
% and the CDF and percentile fields of QSYS_MER1.
%
% Reference: J. Sztrik, Basic Queueing Theory, Univ. of Debrecen, 2021, Table 15.
%
% See also QSYS_MG1, QSYS_MER1, QSYS_MD1
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tPoints = []; pct = []; nmax = [];
for i = 1:2:numel(varargin)
    switch lower(varargin{i})
        case 'tpoints', tPoints = varargin{i+1}(:)';
        case 'percentiles'
            pct = varargin{i+1}(:)';
            if any(pct <= 0 | pct >= 100)
                line_error(mfilename, 'percentiles must lie in (0, 100)');
            end
        case 'nmax', nmax = varargin{i+1};
        otherwise
            line_error(mfilename, sprintf('unknown option ''%s''', varargin{i}));
    end
end
if ~isscalar(lambda) || lambda <= 0 || ~isscalar(mu1) || mu1 <= 0 || ~isscalar(mu2) || mu2 <= 0
    line_error(mfilename, 'lambda, mu1 and mu2 must be positive scalars');
end
if ~isscalar(p1) || p1 < 0 || p1 > 1
    line_error(mfilename, 'p1 must lie in [0, 1]');
end
p2 = 1 - p1;
rho = lambda * (p1/mu1 + p2/mu2);
if rho >= 1
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: rho = %g >= 1', rho));
end
a1 = lambda/mu1; a2 = lambda/mu2;
z = roots([a1*a2, -(a1 + a2 + a1*a2), 1 + a1 + a2 - rho]);
z = sort(real(z));
z1 = z(1); z2 = z(2);
if abs(z1 - z2) < 1e-10 * max(1, abs(z2))
    line_error('LINE:numerical:Root', mfilename, 'the two roots coincide; use qsys_mg1 or qsys_mm1 for this service law');
end
C1 = (z1 - 1)*(1 - rho*z2)/(z1 - z2);
C2 = (z2 - 1)*(1 - rho*z1)/(z2 - z1);
mua = lambda*(z1 - 1); mub = lambda*(z2 - 1);
pia = C1*z1/(z1 - 1); pib = C2*z2/(z2 - 1);
% waiting time residues: P(W>t) = sum w_k e^{-mu_k t}, w_k = -(1-rho)/h'(-mu_k),
% h(s) = s - lambda + lambda B*(s)
hp = @(s) 1 - lambda*(p1*mu1/(mu1 + s)^2 + p2*mu2/(mu2 + s)^2);
wa = -(1 - rho)/hp(-mua); wb = -(1 - rho)/hp(-mub);

ES = p1/mu1 + p2/mu2;
ES2 = 2*(p1/mu1^2 + p2/mu2^2);
ES3 = 6*(p1/mu1^3 + p2/mu2^3);
[~, ~, m] = qsys_mg1(lambda, 1/ES, sqrt(max(ES2/ES^2 - 1, 0)), 'ES3', ES3);

if isempty(nmax)
    nmax = max(1, ceil(log(1e-14) / log(1/z1)));
end
n = 0:nmax;
P = C1*z1.^(-n) + C2*z2.^(-n);

result = m;
result.queueLengthDist = P;
result.roots = [z1, z2];
result.sojournRates = [mua, mub];
result.sojournWeights = [pia, pib];
result.waitingWeights = [wa, wb];
Wccdf = @(t) (t < 0) + (t >= 0) .* (wa*exp(-mua*t) + wb*exp(-mub*t));
Tccdf = @(t) (t < 0) + (t >= 0) .* (pia*exp(-mua*t) + pib*exp(-mub*t));
if ~isempty(tPoints)
    result.tPoints = tPoints;
    result.waitingTimeCdf = 1 - arrayfun(Wccdf, tPoints);
    result.sojournTimeCdf = 1 - arrayfun(Tccdf, tPoints);
end
if ~isempty(pct)
    result.percentiles = pct;
    hi = 50 / min(mua, mub);
    result.waitingTimePercentile = arrayfun(@(rr) ccdf_inverse(Wccdf, 1 - rr/100, hi), pct);
    result.sojournTimePercentile = arrayfun(@(rr) ccdf_inverse(Tccdf, 1 - rr/100, hi), pct);
end
result.analyzer = 'exact:M/H2/1';
end

function x = ccdf_inverse(ccdf, target, hi)
if ccdf(0) <= target
    x = 0;
    return
end
lo = 0;
while ccdf(hi) > target
    hi = 2*hi;
end
for it = 1:200
    mid = (lo + hi) / 2;
    if ccdf(mid) > target
        lo = mid;
    else
        hi = mid;
    end
    if hi - lo <= 1e-12 * max(1, hi)
        break
    end
end
x = (lo + hi) / 2;
end
