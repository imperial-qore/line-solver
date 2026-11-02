function est = fluid_refine_observable(hFcn, h0, x, V, sigma2, Sigma, covblk, epsrel)
% EST = FLUID_REFINE_OBSERVABLE(HFCN, H0, X, V, SIGMA2, SIGMA, COVBLK, EPSREL)
%
% Refined estimate of E[h(X)] to the same O(1/N) order as the refined mean.
%
% h(x* + V) is NOT the refined expectation of a nonlinear h: with h the event
% rates it breaks flow balance (a delay plus two PS queues at N=6 read 1.80 at
% one queue against 1.41 at the delay). The expansion is
%
%   E[h(X)] ~ h0 + Dh*V + (1/2) * sum_{j,k} Sigma_{jk} * d2h/dx_j dx_k
%
% with h0 = h at the mean-field point under the first-order closure and the
% derivatives taken on the Gaussian-closed h, the same mixture with which
% FLUID_REFINE_MEANFIELD solves for V. For h the event rates, D*h0 = 0 at the
% fixed point and D times the other two terms is A*V + b = 0, so the rates
% balance by construction. The derivatives are central differences, the
% Hessian contraction along the eigenvectors of Sigma as in the correction.
%
% Parameters:
%   hFcn   - h(z, sigma2, covblk) returning a column vector
%   h0     - h at the mean-field fixed point under the first-order closure
%   x      - mean-field fixed point
%   V      - correction from FLUID_REFINE_MEANFIELD
%   sigma2, Sigma, covblk, epsrel - as in FLUID_REFINE_MEANFIELD
%
% Returns:
%   est    - refined estimate of E[h(X)], clipped at zero
%
% See also FLUID_REFINE_MEANFIELD, SOLVER_FLUID_MOMENTS.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 7
    covblk = {};
end
if nargin < 8 || isempty(epsrel)
    epsrel = 1e-4;
end
x = x(:);
V = V(:);
H = @(z) reshape(hFcn(z, sigma2, covblk), [], 1);

Sigma = (Sigma + Sigma')/2;
[Vec, Lam] = eig(Sigma);
lam = diag(Lam);
keep = lam > max(lam)*sqrt(eps) & lam > 0;
Vec = Vec(:,keep);
lam = lam(keep);

step = epsrel*max(1, norm(x));
H0 = H(x);
est = h0(:);
if any(V ~= 0)
    est = est + (H(x + step*V) - H(x - step*V)) / (2*step);
end
second = zeros(size(H0));
for m = 1:numel(lam)
    d = Vec(:,m);
    second = second + lam(m) * (H(x + step*d) - 2*H0 + H(x - step*d)) / step^2;
end
est = est + 0.5*second;
est(est < 0) = 0;
end
