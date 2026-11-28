function S = spn_minsiphons(Pre, Post)
% S = SPN_MINSIPHONS(PRE, POST)
% All minimal (non-empty) siphons of the net (PRE, POST), one logical row per
% siphon over the n levels, sorted by size and then lexicographically by the
% indices of their levels. With PRE and POST swapped it returns the minimal
% traps.
%
% BRANCH AND BOUND over (I, O), the levels forced in and out:
%   S = maxsiphon(levels \ O); stop if S is empty or misses part of I;
%   if S is minimal (maxsiphon(S \ {p}) empty for every p in S) record it;
%   else pick the lowest q in S \ I and search (I, O + q), then (I + q, O).
% A minimal siphon M with I <= M <= levels\O lies inside S, so it is either S
% itself or found in exactly one of the two branches, which split on q: the
% enumeration is complete and never yields a set twice. A branch whose I
% already contains a recorded siphon is cut, since the only minimal siphon
% containing I is then that one.
%
% COMPLEXITY. Each node of the search costs O(n^3 E) for n levels and E events
% (the minimality test runs up to n largest-siphon reductions of O(n^2 E)
% each). The number of nodes is not polynomially bounded: the number of
% minimal siphons can itself be exponential in n, and deciding whether a
% minimal siphon contains a given place is NP-complete (Yamauchi and Watanabe,
% IEICE Trans. Fundamentals E82-A(11), 1999), so no enumeration is polynomial
% in the worst case.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

n = size(Pre, 1);
found = false(0, n);
stackI = false(1, n); stackO = false(1, n);
while ~isempty(stackI)
    I = stackI(end, :); O = stackO(end, :);
    stackI(end, :) = []; stackO(end, :) = [];
    S = spn_maxsiphon(Pre, Post, ~O);
    if ~any(S) || any(I & ~S), continue; end
    if any(all(~found | repmat(I, size(found, 1), 1), 2) & any(found, 2))
        continue                     % a recorded minimal siphon lies inside I
    end
    if i_isminimal(Pre, Post, S)
        found(end+1, :) = S; %#ok<AGROW>
        continue
    end
    q = find(S & ~I, 1);
    if isempty(q), continue; end
    Oq = O; Oq(q) = true;
    Iq = I; Iq(q) = true;
    % LIFO: push the "q in" branch first so the "q out" branch runs first
    stackI(end+1, :) = Iq; stackO(end+1, :) = O; %#ok<AGROW>
    stackI(end+1, :) = I;  stackO(end+1, :) = Oq; %#ok<AGROW>
end
S = i_sortsets(found);
end

% -------------------------------------------------------------------------
function tf = i_isminimal(Pre, Post, S)
tf = true;
for p = find(S)
    X = S; X(p) = false;
    if any(spn_maxsiphon(Pre, Post, X))
        tf = false;
        return
    end
end
end

% -------------------------------------------------------------------------
function S = i_sortsets(S)
% size first, then lexicographic on the sorted index lists
m = size(S, 1);
if m <= 1, return; end
n = size(S, 2);
keys = zeros(m, n + 1);
for i = 1:m
    idx = find(S(i, :));
    keys(i, 1) = numel(idx);
    keys(i, 2:numel(idx) + 1) = idx;
end
[~, ord] = sortrows(keys);
S = S(ord, :);
end
