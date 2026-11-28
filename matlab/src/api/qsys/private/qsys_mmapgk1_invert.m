function F = qsys_mmapgk1_invert(lstFun, t)
% Euler summation inversion of a Laplace-Stieltjes transform, giving the CDF
% P(W <= t) from E[exp(-s W)] / s.
%
% Shared by QSYS_MMAPGK1 and QSYS_MMAPGK1_LCFSPR.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if t <= 0
    F = real(lstFun(1e12));
    return;
end
A = 18.4;
nEuler = 15;
mEuler = 11;
u = exp(A / 2) / t;
x = A / (2 * t);
term = zeros(1, nEuler + mEuler + 1);
term(1) = real(lstFun(x)) / x / 2;
for kk = 1:(nEuler + mEuler)
    sk = x + 1i * pi * kk / t;
    term(kk + 1) = ((-1)^kk) * real(lstFun(sk) / sk);
end
partial = cumsum(term);
w = zeros(1, mEuler + 1);
for jj = 0:mEuler
    w(jj + 1) = nchoosek(mEuler, jj) / 2^mEuler;
end
F = u * sum(w .* partial(nEuler + 1:nEuler + mEuler + 1));
F = min(max(F, 0), 1);
end
