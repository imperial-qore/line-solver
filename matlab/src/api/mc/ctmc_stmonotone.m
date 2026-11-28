function Qub = ctmc_stmonotone(Q)
% QUB=CTMC_STMONOTONE(Q)
%
% St-monotone upper bound of a CTMC. The generator Q (states in increasing
% order) is uniformized at q = max|Q| (q = 1 when Q is all zero), the chain
% P = I + Q/q is repaired with DTMC_MAKESTOCHASTIC, bounded with
% DTMC_STMONOTONE (Abu-Amsha and Vincent 1998) and mapped back to the
% generator QUB = q*(Pub - I). The stationary vector of QUB st-dominates that
% of Q, and QUB equals Q when I + Q/q is already st-monotone.
%
% Note: the JAR and C++ twins return Pub - I, that is QUB/q, which has the same
% stationary vector but runs on a time scale divided by q.
%
% Twins: python line_solver.api.mc.ctmc_stmonotone, JAR
% jline.api.mc.Ctmc_stmonotone.ctmc_stmonotone, C++ line/api/mc/ctmc_stmonotone.h.
%
% Reference: O. Abu-Amsha, J.-M. Vincent, "An algorithm to bound functionals of
% Markov chains with large state space", 4th INFORMS Conference on
% Telecommunications, 1998; A. Busic, J.-M. Fourneau, "A matrix pattern
% compliant strong stochastic bound", SAINT-W 2005.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if issym(Q)
    line_error(mfilename,'The st-monotone bound is numeric; Q must not be symbolic.');
end
Q = full(double(Q));
n = size(Q,1);
if n == 0
    line_error(mfilename,'The matrix is empty.');
end
if size(Q,2) ~= n || ~ismatrix(Q)
    line_error(mfilename,'The matrix is not square.');
end
q = max(abs(Q(:)));
if q == 0
    q = 1;
end
P = dtmc_makestochastic(eye(n) + Q/q);
Pub = dtmc_stmonotone(P);
Qub = ctmc_makeinfgen(q*Pub);
end
