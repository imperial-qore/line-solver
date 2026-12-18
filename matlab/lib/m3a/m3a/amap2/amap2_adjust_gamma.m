function [M2a, M3a, GAMMAa] = amap2_adjust_gamma(M1, M2, M3, GAMMA, weights, method, constraints)
% Computes a feasible set of characteristics for the MAP(2) that is as
% close as possible to the desired set of characterstics.
% Input:
% - M1,M2,M3: moments of the marginal distribution
% - GAMMA: auto-correlation decay rate
% - weights: an optional three-element vector with the weights associated
%            to M2, M3, GAMMA. Default is [10 1 10];
% - method: the method used to compute the feasible set of characteristics
%           1) search on M2, M3, GAMMA minimizing
%              norm(([M2a M3a GAMMAa]-[M2 M3 GAMMA])./[M2 M3 GAMMA].*weights)
%           2) fit M2 as closely as possible, then search on M3, GAMMA
%              (weight of M2 is ignored)
%           3) (default) prioritize M2, then M3, then GAMMA
%           4) fit M2 as closely as possible, then search on M3 within
%              [M3_lb(M2), M3_ub(M2)] minimizing the objective function:
%              f(x) = weight(2)*(M3a/M3-1)^2 + weight(3)*(GAMMAa/GAMMA-1)^2
%              where GAMMAa = max(GAMMA_LB(M3a), min(GAMMA, GAMMA_UB(M3a))
% - constraints: methods 1 and 2 only. 2 (default) uses the theoretical
%           AMAP(2) feasibility region; 1 additionally requires that
%           amap2_fitall_gamma returns at least one AMAP(2) for the point
% Output:
% - M2a,M3a: feasible moments of the marginal distribution (M1 is always
%            feasible)
% - GAMMAa:  feasible auto-correlation decay rate
%
% SEARCH ALGORITHM (methods 1, 2 and 4). The same hand-written,
% deterministic search is used in the MATLAB, JAR, Python and C++ codebases,
% so all four return the same answer up to floating-point rounding (it used
% to be patternsearch and PSwarm here, and a different optimizer in each
% port). For fixed (M2, M3) the feasible GAMMA values form an interval and
% the objective is separable, so the optimal GAMMA is the target clamped
% into that interval; this removes GAMMA exactly. What remains is a 1-D
% search over M3 (methods 2 and 4) or a nested search over M2 and, for each
% M2, over M3 (method 1). Every 1-D search is 101 equispaced
% points followed by 60 golden-section steps in the bracket around
% the best grid point. Unbounded intervals are cut using the objective value
% of a closed-form feasible incumbent: no point whose single term exceeds it
% can be optimal.

if nargin == 4 || isempty(weights)
    % ignored with method 3, and the first entry with methods 2 and 4
    weights = [10 1 10];
end

if nargin <= 5
    method = 3;
end
if nargin <= 6
    constraints = 2;
end
if constraints ~= 1 && constraints ~= 2
    error('Invalid option');
end

% tolerance for strict inequalities
tol = 1e-2;

if method ~= 3 && (M2 == 0 || M3 == 0 || GAMMA == 0)
    error('amap2_adjust_gamma: methods 1, 2 and 4 minimize a relative deviation, which is undefined when a target is zero; use method 3');
end

% search context shared by the local functions below
P = struct('M1', M1, 'M2', M2, 'M3', M3, 'GAMMA', GAMMA, ...
    'w', weights, 'tol', tol, 'constraints', constraints, 'F', inf, 'c2', 0);

if method == 1
    if weights(1) <= 0 || weights(2) <= 0
        error('amap2_adjust_gamma: method 1 requires positive weights on M2 and M3');
    end
    % incumbent: the closed-form method 3 point
    [M2i, M3i] = aph2_adjust(M1, M2, M3);
    P.F = amap2_eval12(P, M2i, M3i, true);
    P.c2 = weights(2) * weights(2);
    [M2lo, M2hi] = amap2_trim(1.5*(M1*M1), inf, M2, P.F, weights(1) * weights(1));
    [M2a, f] = amap2_golden1d(@(x) amap2_inner1(P, x), M2lo, M2hi);
    if f == inf
        error('amap2_adjust_gamma: no feasible point found');
    end
    [~, M3a] = amap2_inner1(P, M2a);
    GAMMAa = amap2_gamma12(P, M2a, M3a);
elseif method == 2
    if weights(2) <= 0
        error('amap2_adjust_gamma: method 2 requires a positive weight on M3');
    end
    % force feasibility of the second moment
    M2a = max(1.5*(M1*M1), M2);
    % feasible interval of the third moment, derived from the ADJUSTED second
    % moment: with the unadjusted M2 the interval can invert
    n2 = M2a/(M1*M1);
    if 3/2 <= n2 && n2 < 2
        [l2, u2] = amap2_m3_bounds(n2);
        FM3 = (l2 + (u2-l2)/2) * M1 * M2a;
        M3_LB = l2 * M1 * M2a;
        M3_UB = u2 * M1 * M2a;
    else
        FM3 = 1.5*M2a*M2a/M1 + tol;
        M3_LB = FM3;
        M3_UB = inf;
    end
    F = amap2_eval12(P, M2a, FM3, false);
    [lo, hi] = amap2_trim(M3_LB, M3_UB, M3, F, weights(2) * weights(2));
    [M3a, f] = amap2_golden1d(@(x) amap2_eval12(P, M2a, x, false), lo, hi);
    if f == inf
        error('amap2_adjust_gamma: no feasible point found');
    end
    GAMMAa = amap2_gamma12(P, M2a, M3a);
elseif method == 3
    % priorities are M2 > M3 > GAMMA
    [M2a,M3a] = aph2_adjust(M1, M2, M3);
    [~, lb, ub] = amap2_gamma_bounds(M1, M2a, M3a, tol);
    GAMMAa = max(lb, min(GAMMA, ub));
elseif method == 4
    % priorities are M2 > GAMMA > M3
    % adjust second moment
    M1sq = M1*M1;
    scv = ((M2-M1sq)/M1sq);
    if scv < 1/2
        M2a = 3/2 * M1sq;
        scva = ((M2a-M1sq)/M1sq);
    else
        M2a = M2;
        scva = scv;
    end
    % get bounds on third moment
    M1cu = M1*M1*M1;
    if scva <= 1
        d = 1-scva;
        M3_lb = 3*M1cu*(3*scva-1+sqrt(2)*d*sqrt(d));
        M3_ub = 6*M1cu*scva;
    else
        M3_lb = 3/2*M1cu*(1+scva)*(1+scva);
        M3_ub = inf;
    end
    % compute M3a and GAMMAa
    if abs(M3_lb - M3_ub) < tol
        % exponential
        M3a = (M3_lb + M3_ub)/2;
        GAMMAa = 0;
    else
        lo = M3_lb + tol;
        F = amap2_eval4(P, M2a, lo);
        [lo, hi] = amap2_trim(lo, M3_ub, M3, F, weights(2));
        [M3a, f] = amap2_golden1d(@(x) amap2_eval4(P, M2a, x), lo, hi);
        if f == inf
            error('amap2_adjust_gamma: no feasible point found');
        end
        [~, lb, ub] = amap2_gamma_bounds(M1, M2a, M3a, tol);
        GAMMAa = max(lb, min(GAMMA, ub));
    end
else
    error('Invalid method for adjusting AMAP(2) characteristics');
end

end

function [xbest, fbest] = amap2_golden1d(h, a, b)
% Deterministic bounded 1-D minimization: grid scan, then golden section
% around the best grid point. Ties keep the earlier point. The constants and
% the order of every comparison are the same in all four codebases.
NGRID = 100;
NGOLD = 60;
fa = h(a);
if ~(b > a)
    xbest = a;
    fbest = fa;
    return
end
kbest = 0;
fgrid = fa;
for k = 1:NGRID
    fk = h(amap2_gridpt(a, b, k, NGRID));
    if fk < fgrid
        fgrid = fk;
        kbest = k;
    end
end
xgrid = amap2_gridpt(a, b, kbest, NGRID);
if fgrid == inf
    xbest = xgrid;
    fbest = fgrid;
    return
end
lo = amap2_gridpt(a, b, max(kbest-1, 0), NGRID);
hi = amap2_gridpt(a, b, min(kbest+1, NGRID), NGRID);
r = (3 - sqrt(5)) / 2;
c = lo + r*(hi-lo);
d = hi - r*(hi-lo);
fc = h(c);
fd = h(d);
for it = 1:NGOLD
    if fc <= fd
        hi = d;
        d = c;
        fd = fc;
        c = lo + r*(hi-lo);
        fc = h(c);
    else
        lo = c;
        c = d;
        fc = fd;
        d = hi - r*(hi-lo);
        fd = h(d);
    end
end
if fc <= fd
    xg = c;
    fg = fc;
else
    xg = d;
    fg = fd;
end
if fg < fgrid
    xbest = xg;
    fbest = fg;
else
    xbest = xgrid;
    fbest = fgrid;
end
end

function x = amap2_gridpt(a, b, k, NGRID)
if k == NGRID
    x = b;
else
    x = a + ((b-a)*k)/NGRID;
end
end

function [lo, hi] = amap2_trim(lo, hi, target, F, c)
% Cut [lo, hi] to the points whose own term c*(x/target-1)^2 does not exceed
% the incumbent objective F (with a 1% margin); without a finite incumbent an
% unbounded interval is cut at ten times its scale.
if F < inf
    s = 1.01 * sqrt(F / c);
    lo = max(lo, target*(1-s));
    hi = min(hi, target*(1+s));
elseif hi == inf
    hi = 10 * max(lo, target);
end
end

function [f, x] = amap2_inner1(P, M2x)
% method 1: value and argmin of the best M3 at fixed M2
M1 = P.M1;
n2 = M2x/(M1*M1);
if n2 < 3/2
    f = inf; x = M2x; return
end
if n2 <= 2
    [l2, u2] = amap2_m3_bounds(min(n2, 2 - 1e-12));
    lo = l2 * M1 * M2x;
    hi = u2 * M1 * M2x;
else
    lo = (3/2 * n2 + 1e-8) * M1 * M2x;
    hi = inf;
end
[lo, hi] = amap2_trim(lo, hi, P.M3, P.F, P.c2);
if hi < lo
    f = inf; x = lo; return
end
[x, f] = amap2_golden1d(@(y) amap2_eval12(P, M2x, y, true), lo, hi);
end

function [l2, u2] = amap2_m3_bounds(n2)
% normalized third-moment interval of an AMAP(2), 3/2 <= n2 < 2
p2 = 3*(n2-2)/(3*n2) * (-2*sqrt(3)/sqrt(12-6*n2) - 1);
a2 = (n2-2)/(p2*(1-n2) + sqrt(p2*p2 + (2*p2*(n2-2))));
l2 = 3*(a2+1)/(a2*p2+1) - (6*a2)/(2+a2*p2*(2*a2+2));
u2 = 6*(n2-1)/n2;
end

function [ok, lo, hi] = amap2_gamma_interval(n2, n3, tol)
% theoretical GAMMA interval of an AMAP(2) (rows 4-5 of the feasibility
% region) intersected with [-1, 1-tol]; ok is false when it is empty
if n2 < 2
    lb = -(n2*(n3-6)+6)/(3*n2-6);
    disc = n2*n2 - ((2*n2)*n3)/3;
    if disc < 0
        ok = false; lo = 0; hi = 0; return
    end
    t = 0.5*(n2-2) + 0.5*sqrt(disc);
    ub = -(2*t*t)/(n2-2);
elseif n2 > 2
    if n3 < 9 - 12/n2
        lb = -(n2*(n3-6)+6)/(3*n2-6);
    else
        arg = n2*(n2*(18*n2+n3*(n3-18)-27)+24*n3);
        if arg < 0
            ok = false; lo = 0; hi = 0; return
        end
        x1 = sqrt(arg);
        x2 = n2*(n3-9);
        lb = (x2-x1+12)/(x2+x1+12);
    end
    ub = 1;
else
    lb = -1;
    ub = 1;
end
lo = max(lb, -1);
hi = min(ub, 1-tol);
ok = lo <= hi;
end

function G = amap2_gamma12(P, M2x, M3x)
[~, lo, hi] = amap2_gamma_interval(M2x/(P.M1*P.M1), M3x/(P.M1*M2x), P.tol);
G = amap2_clamp(P.GAMMA, lo, hi);
end

function f = amap2_eval12(P, M2x, M3x, withM2)
% squared objective of methods 1 and 2 with GAMMA eliminated
[ok, lo, hi] = amap2_gamma_interval(M2x/(P.M1*P.M1), M3x/(P.M1*M2x), P.tol);
if ~ok
    f = inf; return
end
G = amap2_clamp(P.GAMMA, lo, hi);
if P.constraints == 1 && isempty(amap2_fitall_gamma(P.M1, M2x, M3x, G))
    f = inf; return
end
d3 = (M3x-P.M3)/P.M3*P.w(2);
dg = (G-P.GAMMA)/P.GAMMA*P.w(3);
if withM2
    d2 = (M2x-P.M2)/P.M2*P.w(1);
    f = (d2*d2 + d3*d3) + dg*dg;
else
    f = d3*d3 + dg*dg;
end
end

function obj = amap2_eval4(P, M2a, M3x)
% objective of method 4
[ok, lb, ub] = amap2_gamma_bounds(P.M1, M2a, M3x, P.tol);
if ~ok
    obj = inf; return
end
G = max(lb, min(P.GAMMA, ub));
d = M3x/P.M3-1;
e = G/P.GAMMA-1;
obj = P.w(2)*(d*d) + P.w(3)*(e*e);
end

function y = amap2_clamp(x, lo, hi)
if x < lo
    y = lo;
elseif x > hi
    y = hi;
else
    y = x;
end
end

function [ok, lb, ub] = amap2_gamma_bounds(M1, M2a, M3a, tol)
% GAMMA interval used by methods 3 and 4 (upper end shrunk by tol); ok is
% false when a square root argument is negative
N2a = M2a/(M1*M1);
N3a = M3a/(M2a*M1);
ok = true;
if N2a < 2
    lb = -(N2a*(N3a-6)+6)/(3*N2a-6);
    disc = N2a*N2a - ((2*N2a)*N3a)/3;
    ok = disc >= 0;
    t = 0.5*(N2a-2)+0.5*sqrt(disc);
    ub = -(2*t*t)/(N2a-2);
    ub = ub * (1 - tol);
elseif N3a < 9 - 12/N2a
    lb = -(N2a*(N3a-6)+6)/(3*N2a-6);
    ub = 1-tol;
else
    arg = N2a*(N2a*(18*N2a+N3a*(N3a-18)-27)+24*N3a);
    ok = arg >= 0;
    x1 = sqrt(arg);
    x2 = N2a*(N3a-9);
    lb = (x2-x1+12)/(x2+x1+12);
    ub = 1-tol;
end
end
