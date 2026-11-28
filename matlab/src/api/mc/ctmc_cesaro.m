function J = ctmc_cesaro(Q)
% J=CTMC_CESARO(Q)
%
% Limit matrix J = lim_{t->inf} expm(Q*t) of a CTMC with generator Q, for ANY
% finite chain: irreducible or not, with any number of closed classes. Row i of
% J is the limiting distribution of the chain started in state i, so the whole
% dependence of a reducible chain on its initial state comes out of one
% computation: the limit from an initial vector pi0 is pi0*J.
%
% J is the matrix of maximum out-forests of the transition digraph (Agaev and
% Chebotarev 2000): stochastic, idempotent (J*J = J), with Q*J = J*Q = 0, and
% equal to lim_{tau->inf} (I - tau*Q)^{-1}. It is assembled class by class:
%   - for each closed class C_k, the stationary vector pi_k of Q restricted to
%     C_k, by GTH elimination (CTMC_GTH), so J(C_k,C_k) has every row pi_k;
%   - for the transient states T, the absorption probabilities
%     H = (-Q_TT)^{-1} Q_{T,C} 1_k into each closed class, so J(i,C_k) = H(i,k) pi_k.
% Transient columns of J are zero. Only the off-diagonal entries of Q are read.
%
% DTMC_CESARO(P) is the discrete-time form, where the plain limit of P^n need
% not exist (periodic classes) and J is the Cesaro limit lim (1/N) sum P^k.
%
% Reference: R. P. Agaev, P. Yu. Chebotarev, "The matrix of maximum out forests
% of a digraph and its applications", Automation and Remote Control
% 61(9):1424-1450, 2000.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if issym(Q)
    line_error(mfilename,'The limit matrix is computed numerically; Q must not be symbolic.');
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
J = zeros(n);
if n == 1
    J = 1;
    return
end
[scc, isrec] = stronglyconncomp(A);
closed = find(isrec);
K = numel(closed);
inClosed = isrec(scc);
T = find(~inClosed);
H = zeros(numel(T), K);
if ~isempty(T)
    % -Q_TT is a nonsingular M-matrix: every transient state reaches a closed
    % class, so the exit rates make it diagonally dominant along each path.
    QTT = A(T,T) - diag(sum(A(T,:),2));
    R = zeros(numel(T), K);
    for k = 1:K
        R(:,k) = sum(A(T, scc == closed(k)), 2);
    end
    H = (-QTT) \ R;
    H = max(H, 0);
    H = H ./ sum(H, 2); % exact rows sum to one; remove rounding
end
for k = 1:K
    Ck = find(scc == closed(k));
    [pik, ok] = gth_irreducible(A(Ck,Ck));
    if ~ok
        line_error(mfilename,'GTH elimination met a zero pivot on a closed class: the rates underflowed.');
    end
    J(Ck,Ck) = repmat(pik, numel(Ck), 1);
    if ~isempty(T)
        J(T,Ck) = H(:,k) * pik;
    end
end
end
