function p = dtmc_ssd(C,R)
% PROB=DTMC_SSD(C,R)
%
% Stochastically stable distribution of a perturbed Markov matrix (Wicks 2009):
% the off-diagonal transition probabilities behave as
%
%     P_eps(i,j) ~ C(i,j) * eps^R(i,j)   as eps -> 0+,   i ~= j,
%
% (row-stochastic, rows are sources; a zero entry is R = Inf) and PROB is
% lim_{eps->0+} of the stationary vector of P_eps, which must be irreducible for
% eps > 0. The self-loops P_eps(i,i) do not enter the stationary vector, so the
% diagonals of C and R are ignored and P_eps(i,i) is whatever makes the rows
% sum to one. This is CTMC_SSD applied to P_eps - I; see CTMC_SSD for the
% algorithm.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

p = ctmc_ssd(C,R);
end
