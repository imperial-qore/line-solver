function tot = lqn_nlp_fj_max_exp(m)
% TOT = LQN_NLP_FJ_MAX_EXP(M)
%
% E[max] of K independent EXPONENTIAL branch completion times of means M, the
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
% THIS IS AN ASSUMPTION ABOUT BRANCH SHAPE: deterministic branches of the same
% means would give D. It is the closure fj_quorum_moments applies in SolverLN.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

k = numel(m);
tot = 0.0;
for mask = 1:(2^k - 1)
    S = find(bitget(mask, 1:k));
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
    if mod(numel(S), 2) == 1
        sgn = 1.0;
    else
        sgn = -1.0;
    end
    tot = tot + sgn * num / den;
end
end
