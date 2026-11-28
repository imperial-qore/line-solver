function [L,piT,kmax]=ctmc_accumulated(pi0,Q,t,tol,maxiter)
% [L,PIT,KMAX]=CTMC_ACCUMULATED(PI0,Q,T,TOL,MAXITER)
%
% Accumulated state occupancy of a CTMC with generator Q over [0,T], starting
% from the initial distribution PI0, by uniformisation (Reibman and Trivedi
% 1989; Haverkort 1998, sec. 15.2.4):
%
%   L(T) = \int_0^T PI0*exp(Q*s) ds,
%
% so that L(T)*r is the expected reward E[\int_0^T r(X(s)) ds] accumulated by
% a rate-reward vector r, and L(T)*r/T its time average (with r the indicator
% of the up states, the interval availability). L(T)_i is the expected time
% spent in state i during [0,T], and sum(L(T)) = T.
%
% T may be a scalar or a vector of nondecreasing nonnegative time points; row
% k of L is L(T(k)) and row k of PIT is the transient distribution
% PI0*exp(Q*T(k)). The rows are marched one interval at a time through
%
%   L(t1+t2) = L(t1) + \int_0^t2 PI(t1)*exp(Q*s) ds,   PI(t1) = PI0*exp(Q*t1),
%
% each interval starting from the endpoint of the previous one.
%
% Series: with q = 1.1*max|diag(Q)| and P = I + Q/q (as CTMC_UNIFORMIZATION),
%   \int_0^h v*exp(Q*s) ds = (1/q) * sum_j (1 - W_j(q*h)) * (v*P^j),
% where W_j is the Poisson(q*h) CDF. The series is truncated at the first K for
% which both the Poisson right tail 1-W_K and the relative mass left out of the
% integral, (q*h - sum_{j<=K} (1-W_j))/(q*h), are at most TOL; the second
% condition is the one that binds for small q*h, where the integral weights
% 1-W_j are themselves of the order of the tail. An interval with q*h > 500 is
% split into equal segments below that bound, the same split as
% CTMC_UNIFORMIZATION and CTMC_TIMEAVERAGE, so exp(-q*h) never underflows.
%
% Defaults: TOL=1e-12, MAXITER=max(100,ceil(q*h+10*sqrt(q*h)+20)) per segment
% (the CTMC_UNIFORMIZATION rule); MAXITER caps K. KMAX is the largest K used.
% A generator with no transitions gives L(T) = T*PI0. Each segment endpoint is
% rescaled to the mass of its starting vector, the generator conserving mass,
% so the at most TOL lost to truncation does not compound across segments.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin<4 || isempty(tol)
    tol = 1e-12;
end
if nargin<5 || isempty(maxiter)
    maxiter = -1;
end
t = t(:);
if isempty(t) || any(~isfinite(t)) || any(t < 0) || any(diff(t) < 0)
    line_error(mfilename,'T must be a nonempty vector of finite, nonnegative, nondecreasing time points.');
end
n = size(Q,1);
v = reshape(full(double(pi0)),1,[]);
if numel(v) ~= n
    line_error(mfilename,'PI0 has %d entries but Q has %d states.', numel(v), n);
end
q = 1.1*max(abs(diag(Q)));
if q > 0
    Ps = speye(n) + sparse(Q)/q;
else
    Ps = [];
end
L = zeros(numel(t),n);
piT = zeros(numel(t),n);
acc = zeros(1,n);
tprev = 0;
kmax = 0;
for k = 1:numel(t)
    h = t(k) - tprev;
    [dL,v,K] = accumulate_interval(v,Ps,q,h,tol,maxiter);
    acc = acc + dL;
    kmax = max(kmax,K);
    L(k,:) = acc;
    piT(k,:) = v;
    tprev = t(k);
end
end

function [Lh,vEnd,kmax] = accumulate_interval(v,Ps,q,h,tol,maxiter)
% Integral of v*exp(Q*s) over [0,h] and the endpoint v*exp(Q*h)
MAXQT = 500;
kmax = 0;
if h == 0
    Lh = zeros(size(v)); vEnd = v;
    return
end
if q == 0
    Lh = h*v; vEnd = v;
    return
end
qt = q*h;
if qt > MAXQT
    nSeg = ceil(qt/MAXQT);
    hs = h/nSeg;
    Lh = zeros(size(v));
    vEnd = v;
    for seg = 1:nSeg
        [dL,vEnd,K] = accumulate_interval(vEnd,Ps,q,hs,tol,maxiter);
        Lh = Lh + dL;
        kmax = max(kmax,K);
    end
    return
end
if maxiter <= 0
    maxiter = max(100, ceil(qt+10*sqrt(qt)+20));
end
% Truncation depth: Poisson tail and integral mass both within TOL
w = exp(-qt);
tail = -expm1(-qt);          % 1 - W_0
S = tail;                    % sum_{j<=K} (1 - W_j)
K = 0;
while K < maxiter && ~(tail <= tol && (qt - S) <= tol*qt)
    K = K + 1;
    w = w*qt/K;
    tail = max(tail - w, 0);
    S = S + tail;
end
kmax = K;
% Shared v*P^j sequence for the endpoint and the integral
w = exp(-qt);
tail = -expm1(-qt);
P = v;
vEnd = w*P;
Lsum = tail*P;
for j = 1:K
    P = P*Ps;
    w = w*qt/j;
    tail = max(tail - w, 0);
    vEnd = vEnd + w*P;
    Lsum = Lsum + tail*P;
end
% The truncated series loses at most TOL of the mass of V; restoring it keeps
% that loss from compounding over the segments of a long horizon
sv = sum(v); se = sum(vEnd);
if se ~= 0 && sv ~= 0
    vEnd = vEnd*(sv/se);
end
Lh = Lsum/q;
end
