function space = matchingSpace(sn, ind, n, initialOnly)
% SPACE = MATCHINGSPACE(SN, IND, N, INITIALONLY)
%
% Local states of a Matching (FCFM) station with per-class waiting counts N.
% The state is the ordered word of waiting jobs, oldest first, stored as
% (class, patience phase) pairs and zero-padded to the capacity:
%   [c_1 k_1 c_2 k_2 ... c_W k_W],  W = sn.cap(ist),
% with k_p = 1 for a class that has no patience. The waiting classes always
% form an independent set of the compatibility graph, so a count vector whose
% support is not independent, or that exceeds the capacity, has no state.
% INITIALONLY (default false) keeps only the patience phases that a newly
% arrived job can start in; otherwise every phase combination is listed.
%
% An uncapped node has no fixed-width word: only the empty state exists,
% which is all SolverNC needs from the default initial state.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 4
    initialOnly = false;
end
ist = sn.nodeToStation(ind);
R = sn.nclasses;
n = n(:)';
W = sn.cap(ist);
if isinf(W)
    if sum(n) > 0
        line_error(mfilename, 'A Matching node requires a finite capacity (setCap) for state-space generation.');
    end
    W = 1;
end
if sum(n) == 0
    space = zeros(1, 2*W);
    return
end
if sum(n) > W
    space = zeros(0, 2*W);
    return
end
G = sn.nodeparam{ind}.compatibility;
supp = find(n > 0);
if any(any(G(supp, supp)))
    space = zeros(0, 2*W);   % compatible jobs never wait together
    return
end
vi = [];
for r = supp
    vi = [vi, r*ones(1, n(r))]; %#ok<AGROW>
end
words = multiset_perms(vi);
m = size(words, 2);
space = zeros(0, 2*W);
for w = 1:size(words, 1)
    rows = zeros(1, 0);
    for p = 1:m
        ph = State.matchingPhases(sn, ist, words(w, p), initialOnly);
        rows = State.cartesian(rows, [repmat(words(w, p), numel(ph), 1), ph(:)]);
    end
    space = [space; rows, zeros(size(rows, 1), 2*(W - m))]; %#ok<AGROW>
end
end
