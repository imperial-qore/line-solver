function X = spn_farkas(A)
% X = SPN_FARKAS(A)
% Minimal-support semi-positive integer vectors x with x' A = 0, by Farkas'
% algorithm on [A | I] exactly as SPN_SINVARIANTS runs it: for each column of
% A in turn keep the rows that annihilate it and add, for each pair of rows of
% opposite sign, the positive combination that cancels it, divided by its gcd;
% then drop every row whose support strictly contains another's, keeping the
% first of equal supports. A row of X is one vector, one column per row of A.
% A must be integral.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

[nr, nc] = size(A);
rows = [A, eye(nr)];
for c = 1:nc
    nxt = rows(rows(:, c) == 0, :);
    pos = find(rows(:, c) > 0);
    neg = find(rows(:, c) < 0);
    for a = pos(:)'
        for b = neg(:)'
            pa = rows(a, c); nb = -rows(b, c);
            d = gcd(pa, nb);
            combo = (nb / d) * rows(a, :) + (pa / d) * rows(b, :);
            gall = 0;
            for x = combo, gall = gcd(gall, abs(x)); end
            if gall > 1, combo = combo / gall; end
            if any(combo(nc + 1:end) ~= 0)
                nxt = [nxt; combo]; %#ok<AGROW>
            end
        end
    end
    keep = true(size(nxt, 1), 1);
    supp = nxt(:, nc + 1:end) ~= 0;
    for r = 1:size(nxt, 1)
        for s = 1:size(nxt, 1)
            if s == r || ~keep(r), continue; end
            if any(supp(s, :) & ~supp(r, :)), continue; end
            same = all(supp(s, :) == supp(r, :));
            if ~same || s < r, keep(r) = false; end
        end
    end
    rows = nxt(keep, :);
end
X = rows(:, nc + 1:end);
X = X(all(X >= 0, 2), :);
X = reshape(X, [], nr);
end
