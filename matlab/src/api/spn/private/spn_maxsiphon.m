function X = spn_maxsiphon(Pre, Post, X)
% X = SPN_MAXSIPHON(PRE, POST, X)
% The largest siphon contained in the level set X (a logical row): repeatedly
% drop a level p of X that some event e feeds (Post(p,e) > 0) while e takes
% nothing from X (Pre(X,e) all zero), since such an e is in the preset of the
% set but not in its postset. The result is the union of all siphons inside X,
% hence itself a siphon, and is empty when X holds none. Called with PRE and
% POST swapped it returns the largest TRAP inside X instead. Cost
% O(n^2 E) for n levels and E events.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

X = logical(X(:)');
feeds = Post > 0;
takes = Pre > 0;
changed = true;
while changed
    changed = false;
    if ~any(X), return; end
    free = ~any(takes(X, :), 1);           % events that take nothing from X
    drop = X & any(feeds(:, free), 2)';    % levels of X fed by such an event
    if any(drop)
        X(drop) = false;
        changed = true;
    end
end
end
