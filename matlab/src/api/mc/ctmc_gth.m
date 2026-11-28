function [p,flag] = ctmc_gth(Q)
% [P,FLAG]=CTMC_GTH(Q)
%
% Stationary distribution of a CTMC by Grassmann-Taksar-Heyman (GTH)
% elimination (Grassmann, Taksar and Heyman 1985). GTH is Gaussian elimination
% on the balance equations with every pivot computed as the sum of the
% off-diagonal rates still present in its row, never as a difference, so the
% algorithm performs no subtraction at all. The stationary probabilities then
% carry small RELATIVE error componentwise, also on stiff and nearly completely
% decomposable chains whose small probabilities a Krylov or a plain LU solve
% returns with few or no correct digits. This is the numerical face of the
% Markov chain tree theorem, by which every pi_j is a sum of products of
% positive rates.
%
% Q is an infinitesimal generator, dense or sparse. Only its off-diagonal
% entries are read, so P is the same for any diagonal. The elimination is
% dense, O(n^3) time and O(n^2) memory, so it is meant for chains of up to a few
% thousand states, where accuracy matters more than the size limit.
%
% Unichain generators are accepted: the closed class is found from the
% transition graph, solved by GTH, and the transient states get zero mass.
%
% FLAG: 0 success; 1 the chain has several closed classes, so the stationary
% vector is not unique (use CTMC_CESARO, or CTMC_SOLVE_REDUCIBLE with an
% initial vector), and P is NaN. Without a second output argument a nonzero
% FLAG raises an error instead.
%
% Also reachable as CTMC_SOLVE(Q, options) with options.config.linsolver='gth'
% (or options.method='gth'), and DTMC_SOLVE(P, options) likewise.
%
% Reference: W. K. Grassmann, M. I. Taksar, D. P. Heyman, "Regenerative analysis
% and steady state distributions for Markov chains", Operations Research
% 33(5):1107-1116, 1985.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if issym(Q)
    line_error(mfilename,'GTH elimination is numeric; use CTMC_SOLVE for a symbolic generator.');
end
n = size(Q,1);
if size(Q,2) ~= n
    line_error(mfilename,'The generator must be a square matrix.');
end
A = full(double(Q));
A(1:n+1:end) = 0;
if any(A(:) < 0) || any(~isfinite(A(:)))
    line_error(mfilename,'The off-diagonal rates must be finite and nonnegative.');
end
flag = 0;
if n == 1
    p = 1;
    return
end
[scc, isrec] = stronglyconncomp(A);
closed = find(isrec);
if numel(closed) ~= 1
    flag = 1;
    p = nan(1,n);
    if nargout < 2
        line_error(mfilename,sprintf(['The chain has %d closed classes, so its stationary distribution is not unique. ' ...
            'Use ctmc_cesaro(Q) for the limit from every initial state, or ctmc_solve_reducible(Q, pi0).'], numel(closed)));
    end
    return
end
S = find(scc == closed);
p = zeros(1,n);
[x,ok] = gth_irreducible(A(S,S));
if ~ok
    % Unreachable for a closed class (it is strongly connected); kept as a guard
    % against rates that underflow to zero during the elimination.
    line_error(mfilename,'GTH elimination met a zero pivot on a closed class: the rates underflowed.');
end
p(S) = x;
end
