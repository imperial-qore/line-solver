function [proof, reason] = lal_certificate(snapshot, estimatedRates, tol)
% [PROOF, REASON] = LAL_CERTIFICATE(SNAPSHOT, ESTIMATEDRATES, TOL)
%
% Bounded exact-arithmetic RCAT certificate for finite LAL agents (port of
% line_solver.solvers.solver_ag.lal_certificate.certify). All computations
% use the exact rational values of the supplied binary doubles
% (lal_rational over java.math.BigInteger). Global uniqueness is checked by
% autonomous irreducibility or, for small models, full Cartesian
% reachability; local balance equations are checked exactly. Failure is not
% a counterexample: PROOF is [] and REASON names the obstacle.
%
% PROOF has fields rates (cell of lal_rational), marginals (cell of cells of
% lal_rational, one per agent) and irreducibility ('autonomous' or
% 'full_reachability').
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
proof = [];
agents = snapshot.agents;
nA = numel(agents);
nstates = arrayfun(@(a) numel(a.states), agents);
if ~isempty(snapshot.min_syncs) || numel(snapshot.syncs) > 12 || any(nstates > 12)
    reason = 'Certificate supports at most 12 actions and 12 states per finite agent.';
    return
end
names = {agents.name};
activeSynced = arrayfun(@(x) x.active, snapshot.syncs, 'UniformOutput', false);
local = cell(1, nA);
autonomous = true;
for k = 1:nA
    t = agents(k).transitions;
    keep = false(1, numel(t));
    for q = 1:numel(t)
        keep(q) = strcmp(t(q).role, 'active') && ~any(strcmp(activeSynced, [names{k} '.' t(q).action]));
    end
    local{k} = exactBlock(agents(k), keep);
    G = zeros(nstates(k));
    for i = 1:nstates(k)
        for j = 1:nstates(k)
            G(i, j) = i ~= j && local{k}{i, j}.sign() > 0;
        end
    end
    if lal_scc_count(G) ~= 1
        autonomous = false;
    end
end

nS = numel(snapshot.syncs);
actions = struct('ai', cell(1, nS), 'active', [], 'partners', []);
for s = 1:nS
    [aname, alabel] = lal_ag_endpoint(snapshot.syncs(s).active);
    ai = find(strcmp(names, aname), 1);
    t = agents(ai).transitions;
    actions(s).ai = ai;
    actions(s).active = exactBlock(agents(ai), strcmp({t.role}, 'active') & strcmp({t.action}, alabel));
    partners = snapshot.syncs(s).passives;
    pm = struct('pi', cell(1, numel(partners)), 'matrix', []);
    for p = 1:numel(partners)
        [pname, plabel] = lal_ag_endpoint(partners{p});
        pidx = find(strcmp(names, pname), 1);
        t = agents(pidx).transitions;
        B = exactBlock(agents(pidx), strcmp({t.role}, 'passive') & strcmp({t.action}, plabel));
        n = nstates(pidx);
        for i = 1:n
            total = lal_rational(0);
            for j = 1:n
                total = total + B{i, j};
            end
            if total.sign() <= 0
                reason = 'A passive action is disabled.';
                return
            end
            for j = 1:n
                B{i, j} = B{i, j} / total;
            end
        end
        pm(p).pi = pidx;
        pm(p).matrix = B;
    end
    actions(s).partners = pm;
end

candidates = cell(1, numel(estimatedRates));
for c = 1:numel(estimatedRates)
    value = double(estimatedRates(c));
    if ~isfinite(value) || value <= 0
        reason = 'A positive finite reversed rate is required.';
        return
    end
    values = {};
    exactValue = lal_rational.fromDouble(value);
    for denominator = [1, 10, 100, 1000, 10000, 100000, 1000000]
        x = exactValue.limitDenominator(denominator);
        if x.sign() > 0 && abs(double(x) - value) <= max(10 * tol, 1e-12) && ~containsRational(values, x)
            values{end+1} = x; %#ok<AGROW>
        end
    end
    if isempty(values)
        reason = 'No bounded rational rate candidate matches the fixed point.';
        return
    end
    candidates{c} = values;
end
counts = cellfun(@numel, candidates);
total = prod(counts);
for attempt = 0:total-1
    if attempt >= 128
        reason = 'Rational-rate candidate search exceeds its limit.';
        return
    end
    % itertools.product order: the last position varies fastest
    idx = zeros(1, nS);
    rem = attempt;
    for c = nS:-1:1
        idx(c) = mod(rem, counts(c)) + 1;
        rem = floor(rem / counts(c));
    end
    rates = cell(1, nS);
    for c = 1:nS
        rates{c} = candidates{c}{idx(c)};
    end
    marginals = cell(1, nA);
    failed = false;
    for k = 1:nA
        n = nstates(k);
        off = local{k};
        for s = 1:nS
            if actions(s).ai == k
                off = addBlock(off, actions(s).active, []);
            end
            for p = 1:numel(actions(s).partners)
                if actions(s).partners(p).pi == k
                    off = addBlock(off, actions(s).partners(p).matrix, rates{s});
                end
            end
        end
        for i = 1:n
            off{i, i} = lal_rational(0);
            rowSum = lal_rational(0);
            for j = 1:n
                rowSum = rowSum + off{i, j};
            end
            off{i, i} = -rowSum;
        end
        piK = exactStationary(off);
        if isempty(piK)
            failed = true;
            break
        end
        marginals{k} = piK;
    end
    if failed
        continue
    end
    balanced = true;
    for s = 1:nS
        piA = marginals{actions(s).ai};
        A = actions(s).active;
        n = numel(piA);
        for j = 1:n
            lhs = lal_rational(0);
            for i = 1:n
                lhs = lhs + piA{i} * A{i, j};
            end
            if lhs ~= rates{s} * piA{j}
                balanced = false;
                break
            end
        end
        if ~balanced, break; end
    end
    if ~balanced
        continue
    end
    % Multi-way product balance has cross terms for passive marginals.
    % Requiring all but at most one passive kernel to preserve its local
    % marginal makes every such cross term vanish exactly.
    valid = true;
    for s = 1:nS
        noninvariant = 0;
        for p = 1:numel(actions(s).partners)
            m = marginals{actions(s).partners(p).pi};
            P = actions(s).partners(p).matrix;
            n = numel(m);
            for j = 1:n
                lhs = lal_rational(0);
                for i = 1:n
                    lhs = lhs + m{i} * P{i, j};
                end
                if lhs ~= m{j}
                    noninvariant = noninvariant + 1;
                    break
                end
            end
        end
        if noninvariant > 1
            valid = false;
            break
        end
    end
    if ~valid
        continue
    end
    if ~autonomous
        [connected, reason] = lal_full_reachability(snapshot, 10000);
        if ~connected
            return
        end
        irreducibility = 'full_reachability';
    else
        irreducibility = 'autonomous';
    end
    % Positive product-form stationary mass and full reachability from one
    % state imply that the finite global chain is irreducible.
    proof = struct('rates', {rates}, 'marginals', {marginals}, 'irreducibility', irreducibility);
    reason = '';
    return
end
reason = 'No candidate satisfies the exact reversed-rate and multi-party balance conditions.';
end

function B = exactBlock(agent, keep)
% exact n-by-n cell of lal_rational summing the values of the kept transitions
n = numel(agent.states);
B = repmat({lal_rational(0)}, n, n);
t = agent.transitions;
for q = find(keep)
    i = find(strcmp(agent.states, t(q).source), 1);
    j = find(strcmp(agent.states, t(q).target), 1);
    B{i, j} = B{i, j} + lal_rational.fromDouble(t(q).value);
end
end

function C = addBlock(C, B, scale)
n = size(C, 1);
for i = 1:n
    for j = 1:n
        if B{i, j}.sign() ~= 0
            if isempty(scale)
                C{i, j} = C{i, j} + B{i, j};
            else
                C{i, j} = C{i, j} + scale * B{i, j};
            end
        end
    end
end
end

function tf = containsRational(values, x)
tf = false;
for k = 1:numel(values)
    if values{k} == x
        tf = true;
        return
    end
end
end

function result = exactStationary(q)
% exact Gauss-Jordan solve of pi*Q = 0, sum(pi) = 1 (port of _stationary)
result = {};
n = size(q, 1);
M = cell(n, n + 1);
for i = 1:n-1
    for j = 1:n
        M{i, j} = q{j, i};
    end
    M{i, n + 1} = lal_rational(0);
end
for j = 1:n+1
    M{n, j} = lal_rational(1);
end
for column = 1:n
    pivot = 0;
    for i = column:n
        if ~M{i, column}.iszero()
            pivot = i;
            break
        end
    end
    if pivot == 0
        return
    end
    tmp = M(column, :); M(column, :) = M(pivot, :); M(pivot, :) = tmp;
    scale = M{column, column};
    for j = 1:n+1
        M{column, j} = M{column, j} / scale;
    end
    for row = 1:n
        if row == column
            continue
        end
        scale = M{row, column};
        if ~scale.iszero()
            for j = 1:n+1
                M{row, j} = M{row, j} - scale * M{column, j};
            end
        end
    end
    for i = 1:n
        for j = 1:n+1
            if M{i, j}.bitLength() > 4096
                return
            end
        end
    end
end
result = M(:, n + 1)';
for k = 1:n
    if result{k}.sign() <= 0
        result = {};
        return
    end
end
end
