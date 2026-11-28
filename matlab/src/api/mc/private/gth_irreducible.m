function [x,ok] = gth_irreducible(A)
% [X,OK] = GTH_IRREDUCIBLE(A)
%
% Grassmann-Taksar-Heyman elimination on the OFF-DIAGONAL rates A of an
% irreducible chain (A(i,j) >= 0 the rate or probability of i -> j, i ~= j; the
% diagonal of A is never read). Returns the stationary row vector X, sum 1.
%
% States are censored from the last to the first. Censoring state k redirects
% its mass over the states still present, a_ij <- a_ij + a_ik a_kj / s_k with
% s_k = sum_{j<k} a_kj, and that row sum s_k replaces the diagonal pivot -a_kk
% of Gaussian elimination. No subtraction ever occurs, which is what gives the
% result small RELATIVE error componentwise, also on nearly decomposable and
% stiff chains. Back-substitution solves the censored balance x_k s_k =
% sum_{i<k} x_i a_ik for k = 2..n from x_1 = 1.
%
% OK is false when some s_k is not a positive finite number, i.e. the chain
% restricted to A is not irreducible; X is then all NaN.
%
% Shared by CTMC_GTH, CTMC_CESARO and CTMC_SSD. The JAR (Ctmc_gth.gthIrreducible),
% Python (api/mc/gth.py) and C++ (api/mc/ctmc_gth.h) twins perform the same
% operations in the same order.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

A = full(double(A));
n = size(A,1);
ok = true;
if n == 1
    x = 1;
    return
end
A(1:n+1:end) = 0;
for k = n:-1:2
    s = sum(A(k,1:k-1));
    if ~(s > 0) || ~isfinite(s)
        ok = false;
        x = nan(1,n);
        return
    end
    A(1:k-1,k) = A(1:k-1,k) / s;
    A(1:k-1,1:k-1) = A(1:k-1,1:k-1) + A(1:k-1,k) * A(k,1:k-1);
end
x = zeros(1,n);
x(1) = 1;
for k = 2:n
    x(k) = x(1:k-1) * A(1:k-1,k);
end
x = x / sum(x);
end
