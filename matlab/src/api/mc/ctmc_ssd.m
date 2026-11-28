function p = ctmc_ssd(C,R)
% P=CTMC_SSD(C,R)
%
% Stochastically stable distribution of a perturbed CTMC (Wicks 2009). The
% off-diagonal rates of the generator Q_eps behave as
%
%     Q_eps(i,j) ~ C(i,j) * eps^R(i,j)   as eps -> 0+,   i ~= j,
%
% with cost C(i,j) > 0 and resistance R(i,j) real; a zero rate is R(i,j) = Inf
% (or C(i,j) = 0). P = lim_{eps->0+} pi_eps, the limit of the stationary vector
% of Q_eps, which must be irreducible for eps > 0, i.e. the graph of the finite
% resistances must have a single closed class. Diagonals of C and R are
% ignored. Typical uses: the eps -> 0 limit of a nearly completely decomposable
% chain, the long-run states of a stochastic evolutionary game (Young's
% stochastically stable states), and the ground states of simulated annealing.
%
% P is EXACT: no eps is ever substituted. The algorithm is Wicks' Algorithm 2,
% written for generators, on the resistance/cost pairs:
%   1. shift R so that its minimum finite entry is 0 (scaling Q by eps^-r does
%      not change pi); let G0 be the graph of the zero-resistance edges;
%   2. if G0 has one closed class, P is the stationary vector of the constant
%      generator on G0 (GTH elimination);
%   3. else if G0 has a communicating class of two or more states, drop its
%      positive-resistance internal edges (Wicks, Lemma 7.22) and censor all its
%      states but one: the reduced rates are Q_ij + Q_is N0 Q_sj in (C,R)
%      arithmetic, where N0 = (-Q0_ss)^{-1} is CONSTANT (Theorem 7.31); the
%      censored states get P_s = P_k Q0_ks N0 afterwards;
%   4. else all classes of G0 are single states and several are closed: divide
%      the rates out of the closed states by eps^s, s their least resistance
%      (Lemma 7.16); the stationary vector of the scaled chain, restricted to
%      the closed states, is P up to normalisation.
% Each pass either stops, reduces the dimension, or merges closed classes of
% G0, so the recursion terminates. (C,R) arithmetic: a sum keeps the least
% resistance and adds the costs that attain it; a product adds resistances and
% multiplies costs. Resistances are compared with a relative tolerance of
% 1e-10, so non-integer resistances are fine.
%
% DTMC_SSD is the form for a perturbed transition matrix P_eps.
%
% Reference: J. R. Wicks, "An algorithm to compute the stochastically stable
% distribution of a perturbed Markov matrix", PhD thesis, Brown University,
% 2009 (Ch. 7). Wicks uses column-stochastic matrices; here rows are sources.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

n = size(C,1);
if ~isequal(size(C),[n n]) || ~isequal(size(R),[n n])
    line_error(mfilename,'C and R must be square matrices of the same size.');
end
C = full(double(C));
R = full(double(R));
C(1:n+1:end) = 0;
R(1:n+1:end) = Inf;
if any(isnan(C(:))) || any(isnan(R(:))) || any(C(:) < 0) || any(isinf(C(:)))
    line_error(mfilename,'Costs must be finite and nonnegative, and neither C nor R may contain NaN.');
end
if any(R(:) == -Inf)
    line_error(mfilename,'A resistance of -Inf is not a valid perturbation order.');
end
absent = C == 0 | isinf(R);
C(absent) = 0;
R(absent) = Inf;
if n == 1
    p = 1;
    return
end
[~, isrec] = stronglyconncomp(~absent);
if sum(isrec) ~= 1
    line_error(mfilename,sprintf(['The perturbed chain has %d closed classes for eps > 0, so it has no unique ' ...
        'stationary distribution and no stochastically stable distribution.'], sum(isrec)));
end
tol = 1e-10 * max(1, max(abs(R(~absent))));
p = ssd_recurse(C, R, tol, 4*n + 8);
end

function p = ssd_recurse(C, R, tol, depth)
n = size(C,1);
if n == 1
    p = 1;
    return
end
if depth <= 0
    line_error('ctmc_ssd','The SSD recursion did not terminate; please report the input matrices.');
end
fin = isfinite(R);
R(fin) = R(fin) - min(R(fin));
Z = fin & R <= tol;
R(Z) = 0;
[scc, isrec] = stronglyconncomp(Z);
closed = find(isrec);
if numel(closed) == 1
    S = find(scc == closed);
    p = zeros(1,n);
    p(S) = gth_irreducible(C(S,S) .* Z(S,S));
    return
end
classSize = accumarray(scc(:), 1);
big = find(classSize > 1, 1);
if ~isempty(big)
    S = find(scc == big);
    % Lemma 7.22: positive-resistance edges inside a class of G0 lie on no
    % minimum-resistance spanning tree, so dropping them leaves the SSD intact
    % and makes the class constant off the diagonal.
    drop = false(n);
    drop(S,S) = ~Z(S,S);
    drop(1:n+1:end) = false;
    C(drop) = 0;
    R(drop) = Inf;
    s = S(2:end);
    keep = setdiff(1:n, s);
    C0 = C .* Z;
    Qss = C0(s,s) - diag(sum(C0(s,:), 2));
    N0 = inv(-Qss);
    N0(N0 < 0) = 0;
    RN = Inf(size(N0));
    RN(N0 > 0) = 0;
    [Cks, Rks] = pmm_mult(C(keep,s), R(keep,s), N0, RN, tol);
    [Cv, Rv] = pmm_mult(Cks, Rks, C(s,keep), R(s,keep), tol);
    [Cr, Rr] = pmm_add(C(keep,keep), R(keep,keep), Cv, Rv, tol);
    m = numel(keep);
    Cr(1:m+1:end) = 0;
    Rr(1:m+1:end) = Inf;
    x = ssd_recurse(Cr, Rr, tol, depth - 1);
    p = zeros(1,n);
    p(keep) = x;
    p(s) = x * C0(keep,s) * N0;
    p = p / sum(p);
    return
end
% Every class of G0 is a single state and several are absorbing in G0.
closedMask = isrec(scc);
Rc = R(closedMask,:);
smin = min(Rc(isfinite(Rc)));
R(closedMask,:) = R(closedMask,:) - smin;
x = ssd_recurse(C, R, tol, depth - 1);
p = x .* closedMask(:).';
if ~(sum(p) > 0)
    line_error('ctmc_ssd','Internal error: the scaled chain put no mass on the closed states.');
end
p = p / sum(p);
end

function [Cc, Rc] = pmm_mult(C1, R1, C2, R2, tol)
% (C,R) matrix product: Rc(i,j) = min_t R1(i,t) + R2(t,j), Cc(i,j) the sum of
% C1(i,t) C2(t,j) over the minimising t.
[a, b] = size(C1);
c = size(C2, 2);
Rc = Inf(a, c);
Cc = zeros(a, c);
for t = 1:b
    rcand = R1(:,t) + R2(t,:);
    ccand = C1(:,t) * C2(t,:);
    valid = isfinite(rcand) & ccand > 0;
    better = valid & (rcand < Rc - tol);
    tie = valid & ~better & abs(rcand - Rc) <= tol;
    Cc(better) = ccand(better);
    Rc(better) = rcand(better);
    Cc(tie) = Cc(tie) + ccand(tie);
end
end

function [Cc, Rc] = pmm_add(C1, R1, C2, R2, tol)
Rc = R1;
Cc = C1;
better = isfinite(R2) & (R2 < R1 - tol);
tie = isfinite(R2) & ~better & abs(R2 - R1) <= tol;
Rc(better) = R2(better);
Cc(better) = C2(better);
Cc(tie) = Cc(tie) + C2(tie);
end
