function [m, mall, p] = getFirstPassTMoments(self, A, B, nmax, C)
% [M, MALL] = GETFIRSTPASSTMOMENTS(A, B, NMAX)
% [M, MALL, P] = GETFIRSTPASSTMOMENTS(A, B, NMAX, C)
%
% Moments of order 1..NMAX of the first passage time from the state set A into
% the state set B. M is the (1 x NMAX) moment vector for a passage started
% uniformly in A; MALL is (nstates x NMAX), one row per starting state, zero on
% B and Inf where B cannot be reached.
%
% NO TRANSFORM INVERSION AND NO TIME GRID ARE INVOLVED. The moments come from
% Eq. 3 of P. G. Harrison and W. J. Knottenbelt, "Passage Time Distributions in
% Large Markov Chains", 2002 -- one linear solve per order -- so they are exact
% and are not limited by the horizon a CDF would have to be truncated at. This
% is the cheapest way to get the variance or the skewness of a passage time in
% LINE.
%
% A and B name states as in GETCDFFIRSTPASST.
%
% C is an optional TABOO set, named the same way. With it the moments are
% CONDITIONAL on entering B before C, E[T^k | B before C]; MALL is then NaN for
% a starting state from which B cannot be entered first, where the conditional
% moment is undefined. P is the (nstates x 1) probability of entering B before
% C from each state, which is one with an empty C wherever B is reached surely.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 4 || isempty(nmax)
    nmax = 3;
end
if nargin < 5
    C = [];
end
% A backend that serves this getter takes the state sets as rows resolved here.
[served, m, mall, p] = LineBackend.serve(self, 'ctmcGetFirstPassTMoments', @(n) local_resolve_pair(self, A, B, C, n), nmax);
if served
    return
end

Q = self.getGenerator();
n = size(Q,1);
if isempty(B)
    line_error('LINE:input:Argument', mfilename, 'The target state set B is empty: a first passage time into no state is undefined.');
end

Bidx = local_idx(self, B, n, 'B');
Aidx = local_idx(self, A, n, 'A');
Cidx = local_idx(self, C, n, 'C');
if isempty(Aidx)
    pi0 = [];
else
    pi0 = zeros(1,n);
    pi0(Aidx) = 1/numel(Aidx);
end

if isempty(Cidx)
    % The plain passage keeps its own route, unchanged for every caller that
    % names no taboo set.
    [mall, m] = ctmc_passage_moments(Q, pi0, Bidx, nmax);
    if nargout > 2
        [~, ~, outp] = ctmc_passage_taboo(Q, pi0, Bidx, [], []);
        p = outp.pB;
    end
else
    [mall, m, p] = ctmc_passage_taboo_moments(Q, pi0, Bidx, Cidx, nmax);
end
end

function idx = local_idx(self, S, n, name)
if isa(S, 'function_handle')
    idx = ctmc_predicate_states(self, S, n, name);
    return
end
if isempty(S)
    idx = [];
    return
end
if isvector(S) && all(S == round(S)) && all(S >= 1) && all(S <= n)
    idx = unique(reshape(S,1,[]));
    return
end
space = self.getStateSpace();
idx = zeros(1, size(S,1));
for i = 1:size(S,1)
    r = matchrow(space, reshape(S(i,:),1,[]));
    if r <= 0
        line_error('LINE:input:Argument', mfilename, 'A state given to getFirstPassTMoments is not in the state space.');
    end
    idx(i) = r;
end
idx = unique(idx);
end

function [Aidx, Bidx, Cidx] = local_resolve_pair(self, A, B, C, n)
% Row indices of the state sets A, B and C in an n-state space, B first as in
% the native path above.
Bidx = local_idx(self, B, n, 'B');
Aidx = local_idx(self, A, n, 'A');
Cidx = local_idx(self, C, n, 'C');
end
