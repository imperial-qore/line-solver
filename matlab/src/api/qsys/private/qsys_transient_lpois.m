function out = qsys_transient_lpois(k, x)
% OUT = QSYS_TRANSIENT_LPOIS(K, X)
%
% Logarithm of the Poisson(X) pmf at the nonnegative integers K (any shape),
% accurate to a few ulps relative to the pmf for any size of K and X, by
% Loader's saddle-point form log p = -stirlerr(k) - bd0(k, x) - log(2 pi k)/2
% (C. Loader, "Fast and accurate computation of binomial probabilities",
% 2000). Used by qsys_mm1_transient, where it removes the log-gamma
% cancellation of large arguments. Python twin: transient._lpois.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
k = double(k);
out = -x*ones(size(k));
pos = k > 0;
if any(pos(:))
    kp = k(pos);
    out(pos) = -lpois_stirlerr(kp) - lpois_bd0(kp, x) - 0.5*log(2*pi*kp);
end
end

function s = lpois_stirlerr(n)
% log(n!) - log(sqrt(2 pi n) (n/e)^n) for integers n >= 1.
s = zeros(size(n));
small = n <= 15;
ns = n(small);
s(small) = gammaln(ns + 1) - (ns + 0.5).*log(ns) + ns - 0.5*log(2*pi);
nb = n(~small);
nn = nb.*nb;
S0 = 1/12; S1 = 1/360; S2 = 1/1260; S3 = 1/1680; S4 = 1/1188;
s(~small) = (S0 - (S1 - (S2 - (S3 - S4./nn)./nn)./nn)./nn)./nb;
end

function d = lpois_bd0(k, x)
% Deviance k log(k/x) + x - k without cancellation.
d = k.*log(k/x) + x - k;
near = abs(k - x) < 0.1*(k + x);
if any(near(:))
    kn = k(near);
    v = (kn - x)./(kn + x);
    s = (kn - x).*v;
    ej = 2*kn.*v;
    v2 = v.*v;
    for jj = 1:13
        ej = ej.*v2;
        s = s + ej/(2*jj + 1);
    end
    d(near) = s;
end
end
