function tot = lqn_nlp_fj_max_exp(m, k)
% TOT = LQN_NLP_FJ_MAX_EXP(M)
% TOT = LQN_NLP_FJ_MAX_EXP(M, K)
%
% E[max] of N = numel(M) independent EXPONENTIAL branch completion times of means M, the
% AND-fork closure of LQN_EXPORT_NLP under nlp_fork='exp'. The max of
% exponentials is not exponential, but its mean is a rational function of
% theirs:
%
%   E[max] = sum over nonempty S of (-1)^(|S|+1) / sum_{i in S} 1/m(i)
%
% written here with the reciprocals cleared, so a branch of zero mean
% contributes zero instead of dividing by it. Two equal branches of mean D give
% 1.5*D, against the 2*D a sequential sum charges and the D a max of the means
% would. Homogeneous of degree one. Accepts a complex M, which is how the
% program differentiates it (LQN_NLP_MGRAD).
%
% With K given it is the K-th order statistic, the instant a K-of-N quorum
% join fires: FJ_ORDSTAT_EXP's general-k inclusion-exclusion,
%
%   E[X_(K)] = sum_{j=s+1..N} (-1)^(j-s-1) C(j-1,s) e_j,   s = N-K,
%   e_j      = sum over |S| = j of 1 / sum_{i in S} 1/m(i),
%
% with the same cleared reciprocals, so the program can still differentiate
% it by complex step; K = N (the default) is the expression above term by
% term. A subset holding a zero-mean branch contributes zero, the limit of
% 1/sum 1/m, which counts that branch toward the quorum as FJ_ORDSTAT_EXP
% does by dropping it (two zero branches in one subset used to give 0/0).
%
% THIS IS AN ASSUMPTION ABOUT BRANCH SHAPE: deterministic branches of the same
% means would give D. It is the closure fj_quorum_moments applies in SolverLN.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

n = numel(m);
if nargin < 2 || isempty(k)
    k = n;
end
nstrag = n - k;
tot = 0.0;
for mask = 1:(2^n - 1)
    S = find(bitget(mask, 1:n));
    if numel(S) <= nstrag
        continue
    end
    num = 1.0;
    den = 0.0;
    for i = S
        num = num * m(i);
        q = 1.0;
        for j = S
            if j ~= i
                q = q * m(j);
            end
        end
        den = den + q;
    end
    if num == 0
        continue    % a zero-mean branch: 1/sum 1/m -> 0
    end
    c = 1.0;        % nchoosek(numel(S)-1, nstrag), as a product
    for r = 1:nstrag
        c = c * (numel(S) - r) / r;
    end
    if mod(numel(S) - nstrag, 2) == 1
        sgn = 1.0;
    else
        sgn = -1.0;
    end
    tot = tot + sgn * c * num / den;
end
end
