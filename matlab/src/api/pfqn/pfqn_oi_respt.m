function [PH, ok, why] = pfqn_oi_respt(lambda, mu, options)
% [PH, OK, WHY] = PFQN_OI_RESPT(LAMBDA, MU, OPTIONS)
%
% Exact per-class sojourn-time distribution at an OPEN order-independent (OI)
% station whose rate is that of a NESTED collaborative server pool, as a
% phase-type law.
%
% A collaborative pool (sn_compat_rate) has a rate that depends only on which
% classes are present, mu(n) = mu(S(supp n)) with S(A) the servers compatible
% with some class of A. It is NESTED when any two classes have server sets
% that are disjoint or contained one in the other. For such a station fed by
% Poisson traffic (in isolation, or anywhere in an open product-form network,
% since an OI queue is quasi-reversible), Gardner and Righter (2020, Thm 4.5)
% give, for every class i,
%
%   T_i ~ Exp(mu(S_i) - lambda(R(S_i)))
%         + sum_{g : S_i strictly in S_g} Bernoulli(lambda_g / muh_g) * Exp(muh_g - lambda_g),
%
% muh_g = mu(S_g) - lambda(R(S_g)) + lambda_g, all terms independent, where
% R(S) are the classes whose server set lies in S and classes with equal
% server sets are merged into one group g (they are served FCFS among
% themselves). The first term is the M/M/1 response time of class i in the
% subsystem where it is the most flexible class; each other term is the
% M/M/1 queueing time of a more flexible group that blocks it.
%
% Everything is read off the rate function on CLASS SETS, m(A) = mu(1_A):
%   S_j in S_i  iff  m({i,j}) = m({i}),
%   S_i, S_j disjoint  iff  m({i,j}) = m({i}) + m({j}),
% and the structure is then CHECKED on every class subset: m(A) must equal
% the sum of m over the most flexible classes of A. A rate that passes is the
% rate of a nested collaborative pool whatever servers realise it.
%
% Parameters:
%   lambda  - (1 x R) class traffic offered to the station (>= 0).
%   mu      - function handle mu(n) on the per-class count vector (1 x R).
%   options - optional, passed to PFQN_OI_OPEN (stability and saturation).
%
% Returns:
%   PH  - (1 x R) cell; PH{i} = {D0, D1}, the sojourn time of class i as a
%         renewal MAP (D1 = -D0*1*alpha), for every class with lambda_i > 0;
%         {} otherwise.
%   ok  - false when the theorem does not apply; PH is then empty.
%   why - the reason when ok is false: 'unstable', 'not support-only' (the
%         rate depends on how many jobs of a class are present, not only on
%         which classes are), 'not nested' (two classes share some but not
%         all servers), 'not a pool' (the subset check failed), or
%         'too many classes' (more than 16 classes with traffic).
%
% References:
%   Gardner, Righter (2020). Product forms for FCFS queueing models with
%   arbitrary server-job compatibilities: an overview. Queueing Systems
%   96:3-51, Sec. 4.1 (Thm 4.5).
%
% See also PFQN_OI_OPEN, SN_COMPAT_RATE, MAP_CDF.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 3 || isempty(options)
    options = struct();
end
lambda = lambda(:)';
R = numel(lambda);
PH = cell(1, R);
ok = false;
why = '';
act = find(lambda > 0);
if isempty(act)
    ok = true;
    return
end
if numel(act) > 16
    why = 'too many classes';
    return
end
[~, ~, ~, stable, tau] = pfqn_oi_open(lambda, mu, options);
if ~stable
    why = 'unstable';
    return
end
if any(tau(act) > 1)
    why = 'not support-only';
    return
end
Ra = numel(act);
% set function on the active classes
m = @(set) double(mu(full_vec(set)));
    function n = full_vec(set)
        n = zeros(1, R);
        n(act(set)) = 1;
    end
mi = zeros(1, Ra);
for i = 1:Ra
    mi(i) = m(i);
end
tol = 1e-10;
D = false(Ra, Ra);            % D(i,j): S_j is contained in S_i
for i = 1:Ra
    D(i, i) = true;
    for j = i+1:Ra
        mij = m([i j]);
        sc = tol * max(1, mij);
        if abs(mij - mi(i)) <= sc
            D(i, j) = true;
        end
        if abs(mij - mi(j)) <= sc
            D(j, i) = true;
        end
        if ~D(i, j) && ~D(j, i) && abs(mij - mi(i) - mi(j)) > sc
            why = 'not nested';
            return
        end
    end
end
% containment must be a partial order compatible with the rates
for i = 1:Ra
    for j = 1:Ra
        if D(i, j) && ~all(D(i, :) | ~D(j, :))
            why = 'not nested';
            return
        end
    end
end
% subset check: m(A) = sum of m over the maximal (most flexible) classes of A
for mask = 1:(2^Ra - 1)
    set = find(bitand(mask, 2.^(0:Ra-1)) > 0);
    top = [];
    for i = set
        dom = any(D(set, i)' & ~D(i, set));        % some class of A strictly contains i
        if ~dom && ~any(D(top, i))                 % first of an equal-set group only
            top(end+1) = i; %#ok<AGROW>
        end
    end
    v = m(set);
    if abs(v - sum(mi(top))) > tol * max(1, v)
        why = 'not a pool';
        return
    end
end
la = lambda(act);
lamR = (D * la')';             % lambda(R(S_i)) for each class
for i = 1:Ra
    rates = [];
    probs = [];
    done = false(1, Ra);
    for g = 1:Ra
        strict = D(g, i) && ~D(i, g);
        if ~strict || done(g)
            continue
        end
        grp = D(g, :) & D(:, g)';                 % classes with the same server set as g
        done(grp) = true;
        lg = sum(la(grp));
        muh = mi(g) - lamR(g) + lg;
        rates(end+1) = muh - lg; %#ok<AGROW>
        probs(end+1) = lg / muh; %#ok<AGROW>
    end
    rates(end+1) = mi(i) - lamR(i); %#ok<AGROW>
    probs(end+1) = 1; %#ok<AGROW>
    PH{act(i)} = series_ph(rates, probs);
end
ok = true;
end

function MAP = series_ph(rates, probs)
% Independent sum of Bernoulli(probs(k)) * Exp(rates(k)), with probs(end) = 1,
% as a phase-type law in renewal MAP form {D0, D1}.
k = numel(rates);
alpha = reach(1);
T = zeros(k);
for l = 1:k-1
    T(l, :) = rates(l) * reach(l+1);
    T(l, l) = -rates(l);
end
T(k, k) = -rates(k);
ex = -sum(T, 2);
MAP = {T, ex * alpha};
    function v = reach(from)
        % law of the next phase that is actually visited, starting at position from
        v = zeros(1, k);
        rem = 1;
        for q = from:k
            v(q) = rem * probs(q);
            rem = rem * (1 - probs(q));
        end
    end
end
