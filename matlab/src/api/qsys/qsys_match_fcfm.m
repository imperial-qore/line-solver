function result = qsys_match_fcfm(lambda, G, K)
% QSYS_MATCH_FCFM Exact analysis of the FCFM stochastic matching model.
%
% RESULT = QSYS_MATCH_FCFM(LAMBDA, G, K) analyzes the first-come-first-matched
% (FCFM) non-bipartite matching model of Comte (2022). Items of class
% i = 1..R arrive as independent Poisson processes of rate LAMBDA(i). G is the
% symmetric 0/1 compatibility graph between classes, with a zero diagonal. An
% arriving class-i item is matched at once with the OLDEST waiting item whose
% class is a neighbour of i in G, and both leave. When no compatible item is
% waiting, the arrival joins the queue, or it is lost when the queue already
% holds K items (K = Inf, the default, means no capacity limit).
%
% The waiting items always form an independent set of G. The ordered queue
% (c_1, ..., c_m), oldest first, has the order-independent product form
%
%   pi(c_1..c_m) = (1/Z) prod_{p=1}^{m} lambda_{c_p} / mu(V_p),
%   mu(A) = lambda(N(A)),
%
% with V_p = {c_1..c_p} and N(A) the classes adjacent to some class of A.
% With K = Inf it is an order-independent queue with rate mu(A), and with a
% finite K it is that queue's loss version (Berezner-Krzesinski 1996)
% renormalized over the words of length at most K.
%
% Sums are taken over the independent sets A of G (2^R bitmasks).
%   K = Inf: G(A) = sum of the weights of all words with class set A is
%     G(A) (mu(A) - lambda(A)) = sum_{i in A} lambda_i G(A \ i),  G({}) = 1,
%     which requires the stability condition (NCond)
%     lambda(A) < lambda(N(A)) for every non-empty independent set A.
%   K < Inf: the same recursion is resolved by length, as G(A, m).
% A word is also split at the oldest neighbour of an arriving class i, which
% gives the probability that the arrival is matched with a class-j item. It
% is the product of a prefix of non-neighbours, the class-j item and a free
% suffix whose weight F(B) obeys the top-down recursion
%   F(B) (1 - lambda(B)/mu(B)) = 1 + sum_{c not in B} lambda_c / mu(B+c) F(B+c).
%
% Parameters:
%   lambda - (1 x R) arrival rates (>= 0).
%   G      - (R x R) symmetric 0/1 compatibility graph, zero diagonal.
%   K      - optional capacity on the total number of waiting items
%            (default Inf).
%
% Returns a struct with fields:
%   Q        - (1 x R) mean number of waiting class-i items, L_i.
%   W        - (1 x R) mean waiting time of an accepted class-i arrival,
%              L_i / (lambda_i (1 - pblock_i)); immediate matches count as 0.
%   X        - (1 x R) rate at which class-i items leave matched.
%   omega    - (1 x R) probability that a class-i arrival finds no
%              compatible item (it waits, or it is lost at capacity).
%   pblock   - (1 x R) probability that a class-i arrival is lost (0 if K=Inf).
%   pmatch   - (R x R) pmatch(i,j) = probability that a class-i arrival is
%              matched at once with a class-j item.
%   rmatch   - (R x R) symmetric, rmatch(i,j) = rate of matched {i,j} pairs.
%   P0       - probability that no item is waiting.
%   Z        - normalizing constant (sum of all word weights).
%   piSet    - (2^R x 1) probability that the class set of the queue is A,
%              indexed by bitmask A+1 (bit i-1 for class i); 0 off the
%              independent sets.
%   stable   - false when K = Inf and NCond fails (all measures Inf/NaN).
%   analyzer - 'qsys_match_fcfm'.
%
% Example (complete graph on three classes, unit rates, L_i = 1/2):
%   r = qsys_match_fcfm([1 1 1], ones(3) - eye(3));
%
% References:
%   Comte (2022). Stochastic non-bipartite matching models and
%   order-independent loss queues. Stochastic Models 38(1):1-36.
%   Moyal, Busic, Mairesse (2021). A product form for the general stochastic
%   matching model. J. Appl. Probab. 58(2):449-468.
%   Berezner, Krzesinski (1996). Order independent loss queues. Queueing
%   Systems 23:331-335.
%
% See also PFQN_OI_OPEN, MATCHING.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 3 || isempty(K)
    K = Inf;
end
lambda = lambda(:)';
R = numel(lambda);
if any(lambda < 0) || any(~isfinite(lambda))
    line_error(mfilename, 'Arrival rates must be finite and non-negative.');
end
if ~isequal(size(G), [R R])
    line_error(mfilename, sprintf('The compatibility graph must be a %dx%d matrix.', R, R));
end
G = G ~= 0;
if any(diag(G)) || ~isequal(G, G')
    line_error(mfilename, 'The compatibility graph must be symmetric with a zero diagonal.');
end
if R > 24
    line_error(mfilename, 'QSYS_MATCH_FCFM enumerates the 2^R class sets; R > 24 classes is not supported.');
end
if ~(isinf(K) || (K >= 0 && K == floor(K)))
    line_error(mfilename, 'The capacity K must be a non-negative integer or Inf.');
end

nS = 2^R;
bit = 2.^(0:R-1);
nbmask = zeros(1, R);                 % neighbour bitmask of each class
for i = 1:R
    nbmask(i) = sum(bit(G(i,:)));
end
% independent sets, mu(A) = lambda(N(A)), lambda(A)
indep = false(1, nS); muA = zeros(1, nS); lamA = zeros(1, nS);
indep(1) = true;
for A = 1:nS-1
    low = find(bitand(A, bit), 1);    % lowest class in A
    Ar = A - bit(low);
    indep(A+1) = indep(Ar+1) && bitand(Ar, nbmask(low)) == 0;
    if indep(A+1)
        nbA = 0;
        for i = find(bitand(A, bit))
            nbA = bitor(nbA, nbmask(i));
        end
        muA(A+1) = sum(lambda(bitand(nbA, bit) > 0));
        lamA(A+1) = sum(lambda(bitand(A, bit) > 0));
    end
end
sets = find(indep) - 1;               % increasing bitmasks: subsets precede supersets

result = struct('Q', [], 'W', [], 'X', [], 'omega', [], 'pblock', [], ...
    'pmatch', [], 'rmatch', [], 'P0', [], 'Z', [], 'piSet', [], ...
    'stable', true, 'analyzer', 'qsys_match_fcfm');

if isinf(K)
    den = muA - lamA;
    bad = indep & den <= 0;
    bad(1) = false;
    if any(bad)
        result.stable = false;
        result.Q = Inf(1, R); result.W = Inf(1, R); result.X = NaN(1, R);
        result.omega = NaN(1, R); result.pblock = zeros(1, R);
        result.pmatch = NaN(R); result.rmatch = NaN(R);
        result.P0 = 0; result.Z = Inf; result.piSet = NaN(nS, 1);
        return
    end
    Gs = zeros(1, nS); H = zeros(R, nS);
    Gs(1) = 1;
    for A = sets(2:end)
        cls = find(bitand(A, bit));
        g = 0; h = zeros(R, 1);
        for c = cls
            Ac = A - bit(c);
            g = g + lambda(c) * Gs(Ac+1);
            h = h + lambda(c) * H(:, Ac+1);
        end
        Gs(A+1) = g / den(A+1);
        for i = cls
            h(i) = h(i) + lambda(i) * (Gs(A+1) + Gs(A - bit(i) + 1));
        end
        H(:, A+1) = h / den(A+1);
    end
    % suffix weights F(B), top-down
    F = zeros(1, nS);
    for B = fliplr(sets)
        f = 1;
        for c = find(bitand(B, bit) == 0)
            Bc = B + bit(c);
            if indep(Bc+1)
                f = f + lambda(c) / muA(Bc+1) * F(Bc+1);
            end
        end
        if B > 0
            f = f / (1 - lamA(B+1) / muA(B+1));
        end
        F(B+1) = f;
    end
    Z = sum(Gs);
    L = sum(H, 2)' / Z;
    piSet = Gs(:) / Z;
    % prefix weight of words with class set A, any length: Gs(A)
    Gpre = Gs;
    pblock = zeros(1, R);
else
    % G(A,m), H_i(A,m): words with class set A and length m = 0..K
    Gm = zeros(nS, K+1); Hm = zeros(nS, K+1, R);
    Gm(1, 1) = 1;
    for m = 1:K
        for A = sets(2:end)
            if muA(A+1) <= 0
                continue      % unreachable: a class with no neighbour waits only at mu=0
            end
            cls = find(bitand(A, bit));
            g = lamA(A+1) * Gm(A+1, m);
            h = lamA(A+1) * squeeze(Hm(A+1, m, :));
            for c = cls
                Ac = A - bit(c);
                g = g + lambda(c) * Gm(Ac+1, m);
                h = h + lambda(c) * squeeze(Hm(Ac+1, m, :));
                h(c) = h(c) + lambda(c) * (Gm(A+1, m) + Gm(Ac+1, m));
            end
            Gm(A+1, m+1) = g / muA(A+1);
            Hm(A+1, m+1, :) = h / muA(A+1);
        end
    end
    % A class with no neighbour has mu = 0: such items never leave, so the
    % loss queue fills them up to K. That case has no finite word weight and
    % is refused rather than silently dropped.
    for A = sets(2:end)
        if muA(A+1) <= 0 && K >= numel(find(bitand(A, bit)))
            line_error(mfilename, 'A class with no compatible neighbour is never matched; remove it or give it a neighbour.');
        end
    end
    Z = sum(Gm(:));
    L = squeeze(sum(sum(Hm, 1), 2))' / Z;
    piSet = sum(Gm, 2) / Z;
    % suffix weights F(B, k): at most k more items, k = 0..K
    F = zeros(nS, K+1);
    F(:, 1) = 1;
    for k = 1:K
        for B = fliplr(sets)
            f = 1;
            if B > 0
                f = f + lamA(B+1) / muA(B+1) * F(B+1, k);
            end
            for c = find(bitand(B, bit) == 0)
                Bc = B + bit(c);
                if indep(Bc+1)
                    f = f + lambda(c) / muA(Bc+1) * F(Bc+1, k);
                end
            end
            F(B+1, k+1) = f;
        end
    end
    pblock = zeros(1, R);
    for i = 1:R
        for A = sets
            if bitand(A, nbmask(i)) == 0
                pblock(i) = pblock(i) + Gm(A+1, K+1);
            end
        end
    end
    pblock = pblock / Z;
end

% omega_i and the match split pmatch(i,j)
omega = zeros(1, R); pmatch = zeros(R);
for i = 1:R
    for A = sets
        if bitand(A, nbmask(i)) ~= 0
            continue          % prefix must avoid the neighbours of i
        end
        if isinf(K)
            omega(i) = omega(i) + Gs(A+1);
        else
            omega(i) = omega(i) + sum(Gm(A+1, :));
        end
        for j = find(G(i, :))
            Aj = A + bit(j);
            if ~indep(Aj+1)
                continue
            end
            if isinf(K)
                pmatch(i, j) = pmatch(i, j) + Gpre(A+1) * lambda(j) / muA(Aj+1) * F(Aj+1);
            else
                for m = 0:K-1     % prefix length m, the class-j item, suffix <= K-m-1
                    pmatch(i, j) = pmatch(i, j) + Gm(A+1, m+1) * lambda(j) / muA(Aj+1) * F(Aj+1, K-m);
                end
            end
        end
    end
end
omega = omega / Z;
pmatch = pmatch / Z;
flow = lambda(:) .* pmatch;           % flow(i,j): class-i arrivals matched with a class-j item
rmatch = flow + flow';
X = sum(flow, 2)' + sum(flow, 1);     % matched as the arrival, plus matched while waiting
acc = lambda .* (1 - pblock);
W = L ./ acc;
W(acc == 0) = 0;

result.Q = L;
result.W = W;
result.X = X;
result.omega = omega;
result.pblock = pblock;
result.pmatch = pmatch;
result.rmatch = rmatch;
result.P0 = 1 / Z;
result.Z = Z;
result.piSet = piSet;
end
