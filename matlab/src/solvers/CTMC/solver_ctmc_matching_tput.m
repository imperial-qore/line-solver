function [X, acc, reneg] = solver_ctmc_matching_tput(sn, ist, space, prob)
% [X, ACC, RENEG] = SOLVER_CTMC_MATCHING_TPUT(SN, IST, SPACE, PROB)
%
% Per-class rates at Matching (FCFM) station IST from the stationary
% probabilities PROB of the local states SPACE (one row per state, the
% [c_1 k_1 ... c_W k_W] word of State.matchingSpace):
%   X     rate at which class-r jobs leave matched, both as the arrival and
%         as the waiting partner;
%   ACC   rate of accepted class-r arrivals (matched at once or queued);
%   RENEG rate at which waiting class-r jobs renege.
% The class-r arrival rate is the Source rate, the only feeder of the node.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
R = sn.nclasses;
ind = sn.stationToNode(ist);
G = sn.nodeparam{ind}.compatibility;
src = find(sn.nodetype(sn.stationToNode) == NodeType.Source, 1);
lam = sn.rates(src, :);
lam(~isfinite(lam)) = 0;
cap = sn.cap(ist);
X = zeros(1, R); acc = zeros(1, R); reneg = zeros(1, R);
hasPat = isfield(sn, 'impatienceClass') & false(1, R);
if isfield(sn, 'impatienceClass')
    hasPat = sn.impatienceClass(ist, :) == ImpatienceType.RENEGING;
end
for s = 1:size(space, 1)
    p = prob(s);
    if p <= 0
        continue
    end
    w = reshape(space(s, :), 2, [])';
    w = w(w(:, 1) > 0, :);
    m = size(w, 1);
    for r = 1:R
        if lam(r) <= 0
            continue
        end
        nb = find(G(r, w(:, 1)), 1, 'first');
        if ~isempty(nb)
            X(r) = X(r) + p * lam(r);
            X(w(nb, 1)) = X(w(nb, 1)) + p * lam(r);
            acc(r) = acc(r) + p * lam(r);
        elseif m < cap
            acc(r) = acc(r) + p * lam(r);
        end
    end
    for q = 1:m
        r = w(q, 1);
        if hasPat(r)
            D1 = sn.impatienceProc{ist, r}{2};
            reneg(r) = reneg(r) + p * sum(D1(w(q, 2), :));
        end
    end
end
end
