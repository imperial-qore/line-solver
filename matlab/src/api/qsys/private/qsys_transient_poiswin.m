function [nL, nR, w, bound, left, right] = qsys_transient_poiswin(x, tol)
% [NL, NR, W, BOUND, LEFT, RIGHT] = QSYS_TRANSIENT_POISWIN(X, TOL)
%
% Poisson(X) weights W(1..NR-NL+1) = P(Poisson(X) = NL..NR) on a window whose
% left-out mass is bounded rigorously: LEFT bounds the mass below NL and
% RIGHT the mass above NR (BOUND = LEFT + RIGHT). The window starts as
% [X - 12 sqrt(X) - 40, X + 12 sqrt(X) + 40], whose outside is bounded by
% the Poisson Chernoff bound exp(-X h((m-X)/X)), h(u) = (1+u) log(1+u) - u,
% and at most TOL/4 of mass is then trimmed from each side. Shared by
% qsys_mm1_transient and qsys_mm1k_transient (uniformization, Rubino 2020
% Sec. 2.2). Python twin: transient._poisson_window.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if x == 0
    nL = 0; nR = 0; w = 1; bound = 0; left = 0; right = 0;
    return
end
a = 12*sqrt(x) + 40;
lo = max(0, floor(x - a));
hi = ceil(x + a);
n = (lo:hi)';
w = exp(-x + n*log(x) - gammaln(n + 1));
if lo > 0
    left = poiswin_chernoff(x, lo - 1);
else
    left = 0;
end
right = poiswin_chernoff(x, hi + 1);
cl = cumsum(w);
kL = sum(cl <= tol/4);
cr = cumsum(flipud(w));
kR = sum(cr <= tol/4);
kL = min(kL, numel(w) - 1);
kR = min(kR, numel(w) - 1 - kL);
if kL > 0
    left = left + cl(kL);
end
if kR > 0
    right = right + cr(kR);
end
w = w(kL+1:end-kR);
nL = lo + kL;
nR = hi - kR;
bound = left + right;
end

function b = poiswin_chernoff(x, m)
% Chernoff bound on P(X >= m) for m > x, or on P(X <= m) for m < x.
u = (m - x)/x;
if u <= -1
    b = exp(-x);
else
    b = exp(-x*((1 + u)*log1p(u) - u));
end
end
