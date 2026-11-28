function W = qsys_mg1_sizequad(lambda, mu, cs, mode)
% W = QSYS_MG1_SIZEQUAD(LAMBDA, MU, CS, MODE) per-class mean response time of
% an M/G/1 queue under FB ('fb'), PSJF ('psjf') or SRPT ('srpt') for general
% job sizes, or the non-preemptive SJF mean waiting time ('sjf', 'sjfx').
%
% Each class size law is the two-moment fit used by qsys_mg1_srpt: exponential
% for scv 1, a balanced-means H2 for scv > 1, the Tijms mixture of Erlang-(k-1)
% and Erlang-k with a common rate for 0 < scv < 1 (a pure Erlang-k when 1/scv
% is the integer k), and a point mass for cs = 0. With that law fixed the
% result is exact: the inner truncated moments are closed forms in the
% regularized incomplete gamma function, and the outer integral of E[T(x)]
% against each class density is a composite 20-point Gauss-Legendre rule on
% panels no wider than the smallest standard deviation of the components
% active there, which reaches double precision.
%
%   FB:   E[T(x)] = lambda*E[min(S,x)^2]/(2(1-rho_x)^2) + x/(1-rho_x),
%         rho_x = lambda*E[min(S,x)]
%   PSJF: E[T(x)] = x/(1-rho-(x)) + lambda*E[S^2; S<=x]/(2(1-rho-(x))(1-rho+(x))),
%         rho-(x) = lambda*E[S; S<x], rho+(x) = lambda*E[S; S<=x]
%   SRPT: E[T(x)] = lambda*E[min(S,x)^2]/(2(1-rho-(x))(1-rho+(x)))
%                   + int_0^x dt/(1-rho-(t))
%   SJF:  Wq(x)   = lambda*E[S^2]/(2(1-rho-(x))(1-rho+(x)))   ('sjf', waiting
%         time only; 'sjfx' returns x*Wq(x) for the conservation residual)
% At an atom the jobs of that size form a non-preemptive priority class served
% FCFS (Cobham); elsewhere SJF is Phipps' (1-rho(x))^2 form.
% The PSJF form with left and right limits is the preemptive priority formula
% at an atom of the size law (equal sizes served FCFS) and the usual
% Schrage-Miller PSJF form everywhere else; the SRPT form (Schrage-Miller 1966)
% takes the same limits, and reduces to the M/D/1 FCFS mean for a single
% deterministic class, where SRPT never preempts. Its residence integral is a
% 20-point Gauss-Legendre rule on panels with breakpoints at every atom and
% Erlang window edge (resgrid), no wider than the smallest active standard
% deviation, so it is exact to double precision as well.
%
% The same algorithm, nodes and panel rule are in the JAR (QsysSizeQuad), the
% C++ engine (qsys_sizequad.h) and native Python (scheduling._sizequad).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

K = length(lambda);
fits = cell(K, 1);
comps = zeros(0, 3);   % rows [lambda_i*w, n, a]; n = 0 is a point mass at a
for i = 1:K
    fits{i} = sizefit(mu(i), cs(i));
    comps = [comps; [lambda(i) * fits{i}(:,1), fits{i}(:,2:3)]]; %#ok<AGROW>
end
if strcmp(mode, 'srpt')
    grid = resgrid(comps);
else
    grid = [];
end
W = zeros(K, 1);
for i = 1:K
    Fi = fits{i};
    for c = 1:size(Fi, 1)
        if Fi(c,2) == 0
            Wc = response(mode, comps, Fi(c,3), grid);
        else
            Wc = outer(mode, comps, Fi(c,2), Fi(c,3), grid);
        end
        W(i) = W(i) + Fi(c,1) * Wc;
    end
end
end

function F = sizefit(mu, cs)
% rows [w, n, a]: Erlang(n, rate a) with weight w, or n = 0 for a point mass at a
c2 = cs^2;
m = 1 / mu;
if cs == 0
    F = [1, 0, m];
elseif abs(c2 - 1) < 1e-9
    F = [1, 1, mu];
elseif c2 > 1
    p = 0.5 * (1 + sqrt((c2 - 1) / (c2 + 1)));
    F = [p, 1, 2 * p * mu; 1 - p, 1, 2 * (1 - p) * mu];
else
    k = ceil(1 / c2);
    p = (1 / (1 + c2)) * (k * c2 - sqrt(k * (1 + c2) - k * k * c2));
    a = (k - p) / m;
    if p > 0
        F = [p, k - 1, a; 1 - p, k, a];
    else
        F = [1, k, a];
    end
end
end

function T = response(mode, comps, x, grid)
% E[T(x)] for a vector of sizes x (grid: SRPT residence panels, see resgrid)
I0 = zeros(size(x)); I1 = I0; M1m = I0; M1p = I0; M2p = I0; Tl = I0;
W0 = 0;   % lambda*E[S^2]/2, the mean residual work (SJF)
for c = 1:size(comps, 1)
    lw = comps(c,1); n = comps(c,2); a = comps(c,3);
    if n == 0
        t = min(x, a);
        I0 = I0 + lw * t;
        I1 = I1 + lw * t.^2 / 2;
        M1m = M1m + lw * a * (a < x);
        M1p = M1p + lw * a * (a <= x);
        M2p = M2p + lw * a^2 * (a <= x);
        Tl = Tl + lw * (a > x);
        W0 = W0 + lw * a^2 / 2;
    else
        z = a * x;
        Q = gammainc(z, n, 'upper');
        p1 = gammainc(z, n + 1);
        p2 = gammainc(z, n + 2);
        I0 = I0 + lw * (x .* Q + n / a * p1);
        I1 = I1 + lw * (x.^2 / 2 .* Q + n * (n + 1) / (2 * a^2) * p2);
        M1m = M1m + lw * n / a * p1;
        M1p = M1p + lw * n / a * p1;
        M2p = M2p + lw * n * (n + 1) / a^2 * p2;
        Tl = Tl + lw * Q;
        W0 = W0 + lw * n * (n + 1) / (2 * a^2);
    end
end
if strcmp(mode, 'fb')
    T = I1 ./ (1 - I0).^2 + x ./ (1 - I0);
elseif strcmp(mode, 'sjf')
    T = W0 ./ ((1 - M1m) .* (1 - M1p));
elseif strcmp(mode, 'sjfx')
    T = x .* W0 ./ ((1 - M1m) .* (1 - M1p));
elseif strcmp(mode, 'srpt')
    T = (M2p + x.^2 .* Tl) ./ (2 * (1 - M1m) .* (1 - M1p)) + residence(comps, grid, x);
else
    T = x ./ (1 - M1m) + M2p ./ (2 * (1 - M1m) .* (1 - M1p));
end
end

function [lo, hi, sd] = window(n, a)
sd = sqrt(n) / a;
mn = n / a;
lo = max(0, mn - 15 * sd);
hi = mn + 15 * sd + 40 / a;
end

function W = outer(mode, comps, n, a, grid)
% integral of E[T(x)] against the Erlang(n, a) density
glx = [0.07652652113349734, 0.22778585114164507, 0.37370608871541955, ...
    0.5108670019508271, 0.636053680726515, 0.7463319064601508, ...
    0.8391169718222188, 0.912234428251326, 0.9639719272779138, 0.993128599185095];
glw = [0.15275338713072628, 0.14917298647260424, 0.1420961093183824, ...
    0.1316886384491769, 0.1181945319615186, 0.1019301198172407, ...
    0.08327674157670471, 0.06267204833410879, 0.040601429800386446, 0.017614007139150893];
[lo, hi] = window(n, a);
bp = [lo, hi];
erl = zeros(0, 3);
for c = 1:size(comps, 1)
    nc = comps(c,2); ac = comps(c,3);
    if nc == 0
        if ac > lo && ac < hi, bp(end+1) = ac; end %#ok<AGROW>
    else
        [l, h, s] = window(nc, ac);
        erl(end+1,:) = [l, h, s]; %#ok<AGROW>
        if l > lo && l < hi, bp(end+1) = l; end %#ok<AGROW>
        if h > lo && h < hi, bp(end+1) = h; end %#ok<AGROW>
    end
end
bp = unique(bp);   % sorted
lg = gammaln(n);
W = 0;
for s = 1:numel(bp) - 1
    u = bp(s); v = bp(s+1);
    act = erl(:,1) < v & erl(:,2) > u;
    sc = min(erl(act,3));
    npan = max(1, ceil((v - u) / sc));
    h = (v - u) / npan;
    hw = h / 2;
    ctr = u + ((0:npan-1)' + 0.5) * h;          % npan x 1
    xs = [ctr - hw * glx, ctr + hw * glx];      % npan x 20
    ws = repmat([glw, glw], npan, 1) * hw;
    xs = xs(:); ws = ws(:);
    f = a * exp((n - 1) * log(a * xs) - a * xs - lg);
    W = W + sum(ws .* response(mode, comps, xs, grid) .* f);
end
end

function [glx, glw] = gl20()
glx = [0.07652652113349734, 0.22778585114164507, 0.37370608871541955, ...
    0.5108670019508271, 0.636053680726515, 0.7463319064601508, ...
    0.8391169718222188, 0.912234428251326, 0.9639719272779138, 0.993128599185095];
glw = [0.15275338713072628, 0.14917298647260424, 0.1420961093183824, ...
    0.1316886384491769, 0.1181945319615186, 0.1019301198172407, ...
    0.08327674157670471, 0.06267204833410879, 0.040601429800386446, 0.017614007139150893];
end

function r = rhominus(comps, t)
% rho-(t) = lambda*E[S; S < t] for the lambda-weighted components
r = zeros(size(t));
for c = 1:size(comps, 1)
    lw = comps(c,1); n = comps(c,2); a = comps(c,3);
    if n == 0
        r = r + lw * a * (a < t);
    else
        r = r + lw * n / a * gammainc(a * t, n + 1);
    end
end
end

function I = glsum(comps, u, v)
% int_u^v dt/(1-rho-(t)) per row, 20-point Gauss-Legendre (u, v columns)
[glx, glw] = gl20();
hw = (v - u) / 2;
ctr = (u + v) / 2;
xs = [ctr - hw * glx, ctr + hw * glx];
ws = hw * [glw, glw];
I = sum(ws ./ (1 - rhominus(comps, xs)), 2);
end

function grid = resgrid(comps)
% panel edges P and R(P) = int_0^P dt/(1-rho-(t)) for the SRPT residence
% integral: breakpoints at every atom and Erlang window edge, panels no wider
% than the smallest standard deviation of the Erlang components active there
% (one panel where none is, rho- being constant between atoms)
bp = 0;
erl = zeros(0, 3);
for c = 1:size(comps, 1)
    nc = comps(c,2); ac = comps(c,3);
    if nc == 0
        bp(end+1) = ac; %#ok<AGROW>
    else
        [l, h, s] = window(nc, ac);
        erl(end+1,:) = [l, h, s]; %#ok<AGROW>
        bp = [bp, l, h]; %#ok<AGROW>
    end
end
bp = unique(bp);
P = bp(1);
for s = 1:numel(bp) - 1
    u = bp(s); v = bp(s+1);
    act = erl(:,1) < v & erl(:,2) > u;
    if any(act)
        npan = max(1, ceil((v - u) / min(erl(act,3))));
    else
        npan = 1;
    end
    P = [P, u + (v - u) * (1:npan) / npan]; %#ok<AGROW>
end
P = P(:);
grid.P = P;
grid.C = [0; cumsum(glsum(comps, P(1:end-1), P(2:end)))];
end

function R = residence(comps, grid, x)
% R(x) = int_0^x dt/(1-rho-(t)): cumulative value at the start of the panel
% holding x plus a Gauss-Legendre rule from there to x
sz = size(x);
x = x(:);
P = grid.P;
i = zeros(size(x));
for j = 1:numel(x)
    k = find(P < x(j), 1, 'last');
    if isempty(k), k = 1; end
    i(j) = min(k, numel(P) - 1);
end
R = grid.C(i) + glsum(comps, P(i), x);
R(x <= 0) = 0;
R = reshape(R, sz);
end
