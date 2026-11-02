function [mall, m, pB] = ctmc_passage_taboo_moments(Q, pi0, target, taboo, nmax)
% [MALL, M, PB] = CTMC_PASSAGE_TABOO_MOMENTS(Q, PI0, TARGET, TABOO, NMAX)
%
% Moments of order 1..NMAX of the first passage time into the TARGET set B,
% CONDITIONAL on entering B before the TABOO set C:
%
%     E[T^k | B before C] = k! alpha (-S)^{-(k+1)} s_B / Pr{B before C}
%
% evaluated as (-S) y_k = k y_(k-1) from y_0 = pB, one sparse solve per order,
% with S, pB and the partition of CTMC_PASSAGE_TABOO.
%
% MALL is (nstates x NMAX), one row per starting state: zero on B and NaN where
% B cannot be entered before C, since the conditional moment is then undefined.
% M is the moment vector for the initial law PI0 (NaN if B is never entered
% first). PB is the (nstates x 1) probability of entering B before C.
%
% With an empty TABOO and B entered surely, the moments equal those of
% CTMC_PASSAGE_MOMENTS.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 5 || isempty(nmax)
    nmax = 1;
end
[~, ~, out] = ctmc_passage_taboo(Q, pi0, target, taboo, []);
n = size(Q,1);
pB = out.pB;
keep = out.keep;

mall = NaN(n, nmax);
mall(out.target, :) = 0;
reach = keep(pB(keep) > 0);
if ~isempty(keep)
    y = pB(keep);
    Y = zeros(numel(keep), nmax);
    A = -out.S;
    for k = 1:nmax
        y = A \ (k * y);
        Y(:,k) = y;
    end
    [~, pos] = ismember(reach, keep);
    mall(reach, :) = Y(pos, :) ./ pB(reach);
else
    Y = zeros(0, nmax);
end

PB = out.atom + out.alpha * pB(keep);
if PB <= 0
    m = NaN(1, nmax);
else
    m = (out.alpha * Y) / PB;
end
end
