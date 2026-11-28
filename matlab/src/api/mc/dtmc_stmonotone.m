function Q = dtmc_stmonotone(P)
% Q=DTMC_STMONOTONE(P)
%
% St-monotone upper bound of a DTMC by the algorithm of Abu-Amsha and Vincent
% (1998), as restated in Busic and Fourneau (SAINT-W 2005, Algorithm 1). For a
% row-stochastic P on a totally ordered state space (states in increasing
% order) it returns the row-stochastic Q whose row tails are
%
%   sum_{k>=l} Q(1,k) = sum_{k>=l} P(1,k)
%   sum_{k>=l} Q(i,k) = max( sum_{k>=l} Q(i-1,k), sum_{k>=l} P(i,k) ),  i >= 2
%
% Every row tail of Q dominates the same tail of P (P <=st Q row-wise) and is
% nondecreasing in the row index (Q is st-monotone), so the stationary vector
% of Q st-dominates that of P (Busic and Fourneau 2005, Theorem 1). Each tail
% takes the smallest value the two constraints allow, so Q is the least such
% matrix. The first row of Q is the first row of P; every other entry is the
% difference of two consecutive tails, which are nonincreasing in the column
% index, so the entries are nonnegative in floating point as well.
%
% Twins: python line_solver.api.mc.dtmc_stmonotone, JAR
% jline.api.mc.Ctmc_stmonotone.dtmc_stmonotone, C++ line/api/mc/ctmc_stmonotone.h.
%
% Reference: O. Abu-Amsha, J.-M. Vincent, "An algorithm to bound functionals of
% Markov chains with large state space", 4th INFORMS Conference on
% Telecommunications, 1998.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if issym(P)
    line_error(mfilename,'The st-monotone bound is numeric; P must not be symbolic.');
end
P = full(double(P));
n = size(P,1);
if n == 0
    line_error(mfilename,'The matrix is empty.');
end
if size(P,2) ~= n || ~ismatrix(P)
    line_error(mfilename,'The matrix is not square.');
end
% tail sums TP(i,l) = sum_{k>=l} P(i,k), with a zero column at l = n+1
TP = [fliplr(cumsum(fliplr(P),2)), zeros(n,1)];
TQ = TP;
for i = 2:n
    TQ(i,:) = max(TQ(i-1,:), TP(i,:));
end
Q = TQ(:,1:n) - TQ(:,2:n+1);
Q(1,:) = P(1,:);
end
