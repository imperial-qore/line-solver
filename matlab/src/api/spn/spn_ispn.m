function res = spn_ispn(pre, post, inh, rate, imm, srv, m0, p0, options)
% RES = SPN_ISPN(PRE, POST, INH, RATE, IMM, SRV, M0, P0)
% RES = SPN_ISPN(PRE, POST, INH, RATE, IMM, SRV, M0, P0, OPTIONS)
% Steady state of an infinite-state stochastic Petri net (iSPN) whose single
% unbounded place P0 is the level of a quasi-birth-death process, solved by the
% matrix-geometric method, after B.R. Haverkort, "Performance of Computer
% Communication Systems", Wiley 1998, ch. 17, and B.R. Haverkort, A. Ost,
% "Steady-state analysis of infinite stochastic Petri nets: comparing the
% spectral expansion and the matrix-geometric method", PNPM 1997, 36-45.
%
% The level is the marking of P0 and the phase is the marking of the other
% (bounded) places. The net is accepted only if it meets the iSPN requirements
% of Haverkort Sec. 17.2, each checked here and refused with
% LINE:unsupported:Structure, naming the violated condition, when it fails:
%   R1  from some level K on, every level has the same set of phase markings
%       (and the other places are bounded);
%   R2  every firing, including a timed firing followed by its chain of
%       immediate firings, moves the level by at most one;
%   R3  above K the enabling, inhibition and firing rates no longer depend on
%       the level, so the generator has the QBD form (17.3)
%         [B00 B01             ]
%         [B10 B11 B12         ]
%         [    ... BKK A0      ]
%         [        A2  A1  A0  ]
%         [            A2  A1 .]
%       with a multi-level boundary 0..K.
% K is found by exploring levels 0..KTOP and comparing the blocks: it is the
% smallest level from which every block in the window is identical, and the
% window always extends OPTIONS.extra levels past the structural threshold
% max(PRE(P0,t), INH(P0,t), PRE(P0,t)*min(SRV(t), degree from the other
% places)) at which the rates provably stop changing with the level.
%
% Immediate transitions are allowed: vanishing markings are eliminated within
% the explored window, Q = Q_TT + Q_TV (I - P_VV)^{-1} P_VT, before the blocks
% are read off, and their throughputs come from the expected number of firings
% along the vanishing chains. A marking in which an immediate transition is
% enabled is vanishing; immediate transitions then fire with probability
% proportional to RATE(t) * min(enabling degree, SRV(t)), as in SolverCTMC.
%
% R solves A0 + R A1 + R^2 A2 = 0 (QBD_R_LOGRED, logarithmic reduction), the
% boundary x_0..x_K solves (17.9) with B_KK + R A2 and the normalisation
% (17.10), and x_{K+i} = x_K R^i. Every measure is in closed form, with no
% truncation of the level: for a reward r that is affine in the level above K,
% r(K+j) = a + (j-1) b for j >= 1,
%   E[r] = sum_{i<=K} x_i r_i + x_K R N a + x_K R^2 N^2 b,   N = (I-R)^{-1},
% which gives (17.14) for the mean level and (17.17) for the level-independent
% rewards.
%
% -- Input (P places, T transitions, 1-based indices)
% PRE    : P x T input multiplicities (consumed on firing; enabling needs
%          m >= PRE(:,t))
% POST   : P x T output multiplicities
% INH    : P x T inhibitor thresholds (t is disabled when m(p) >= INH(p,t));
%          Inf for no inhibitor arc. [] means none
% RATE   : 1 x T firing rate of a timed transition, or weight of an immediate
% IMM    : 1 x T logical, true for an immediate transition. [] means all timed
% SRV    : 1 x T number of servers (Inf for infinite-server). [] means all 1.
%          A transition with no input place fires at RATE(t)
% M0     : P x 1 initial marking
% P0     : index of the unbounded place
% OPTIONS: struct, fields (all optional)
%   extra     - levels checked past the structural threshold (default 3, >= 3)
%   maxlevel  - largest window explored before refusing (default 200)
%   maxstates - largest number of explored markings (default 2e5)
%   tol       - relative tolerance of the block comparisons (default 1e-9)
%   distmax   - largest level of the reported level distribution (default:
%               until the tail mass falls below 1e-12, capped at 1e5)
%   rewards   - cell array of handles r(m) of the P x 1 marking, each affine in
%               the level above K
%   qbdmethod - 'logred' (default) or 'successive' (QBD_R)
% -- Output, struct with fields
%   K, L          first repeating level, number of phases of a repeating level
%   A0, A1, A2, R level-up, local and level-down blocks, rate matrix
%   B             boundary generator over levels 0..K (before adding R A2)
%   x             1 x (K+1) cell, x{i+1} the probability vector of level i
%   levelmarkings 1 x (K+1) cell, P x n_i tangible markings of level i
%   drift         [pi A0 1, pi A2 1] of the repeating chain, pi A = 0
%   spR           spectral radius of R
%   meanmarking   P x 1 mean marking of every place
%   varlevel      variance of the level
%   leveldist     1 x (D+1) probabilities of the level 0..D
%   leveltail     probability that the level exceeds D
%   marginal      1 x P cell, marginal{p}(n+1) = Pr{m(p) = n}; for P0 it is
%                 LEVELDIST
%   tput          1 x T firing rate of every transition (immediate included)
%   reward        1 x numel(OPTIONS.rewards) expected rewards
%   ntangible, nvanishing  markings explored in the window
%
% See also: qbd_R_logred, qbd_R, spn_metrics, solver_mam_ispn, SolverMAM.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 9 || isempty(options), options = struct(); end
opt = i_options(options);

[P, T] = size(pre);
if ~isequal(size(post), [P, T])
    line_error('LINE:input:Argument', mfilename, 'PRE and POST must both be P x T');
end
if isempty(inh), inh = Inf(P, T); end
if isempty(imm), imm = false(1, T); end
if isempty(srv), srv = ones(1, T); end
rate = rate(:)'; imm = logical(imm(:)'); srv = srv(:)'; m0 = m0(:);
if ~isequal(size(inh), [P, T]) || numel(rate) ~= T || numel(imm) ~= T ...
        || numel(srv) ~= T || numel(m0) ~= P
    line_error('LINE:input:Argument', mfilename, ...
        'INH must be P x T, RATE, IMM and SRV 1 x T and M0 P x 1');
end
if any(pre(:) < 0) || any(post(:) < 0) || any(m0 < 0) || any(rate < 0) || any(srv < 1)
    line_error('LINE:input:Argument', mfilename, ...
        'arc multiplicities, the initial marking and the rates must be non-negative, servers >= 1');
end
if any(pre(:) ~= round(pre(:))) || any(post(:) ~= round(post(:))) || any(m0 ~= round(m0))
    line_error('LINE:input:Argument', mfilename, 'arc multiplicities and the initial marking must be integers');
end
if ~isscalar(p0) || p0 < 1 || p0 > P || p0 ~= round(p0)
    line_error('LINE:input:Argument', mfilename, 'P0 must be the index of a place');
end

% ---- R2, structural part: one firing moves P0 by at most one
d0 = post(p0, :) - pre(p0, :);
bad = find(abs(d0) > 1, 1);
if ~isempty(bad)
    line_error('LINE:unsupported:Structure', mfilename, sprintf(['iSPN requirement 2 violated: ' ...
        'transition %d changes the unbounded place %d by %d tokens, but a firing may move ' ...
        'the level by at most one'], bad, p0, d0(bad)));
end
other = setdiff(1:P, p0);

% ---- R3, structural part: thresholds above which the rates stop depending on P0
Kstr = 0;
infdeg = false(1, T);              % degree on P0 capped only by the other places
for t = 1:T
    if pre(p0, t) > 0
        Kstr = max(Kstr, pre(p0, t));
        if isfinite(srv(t))
            Kstr = max(Kstr, pre(p0, t) * srv(t));
        elseif any(pre(other, t) > 0)
            infdeg(t) = true;
        else
            line_error('LINE:unsupported:Structure', mfilename, sprintf(['iSPN requirement 3 ' ...
                'violated: transition %d is infinite-server and consumes only from the unbounded ' ...
                'place %d, so its rate grows with the level and never becomes level independent'], t, p0));
        end
    end
    if isfinite(inh(p0, t))
        Kstr = max(Kstr, inh(p0, t));
    end
end

net = struct('pre', pre, 'post', post, 'inh', inh, 'rate', rate, 'imm', imm, ...
    'srv', srv, 'p0', p0, 'other', other, 'P', P, 'T', T);

% ---- explore a window of levels until K is found
Kneed = Kstr;
Ktop = Kneed + opt.extra;
K = -1;
while true
    if Ktop > opt.maxlevel
        line_error('LINE:unsupported:Structure', mfilename, sprintf(['iSPN requirement 1/3 ' ...
            'violated: the levels of place %d do not become identical (same phase markings and ' ...
            'level-independent rates) up to level %d; either another place is unbounded or the ' ...
            'rates depend on the level. Raise OPTIONS.maxlevel if the threshold is higher'], p0, opt.maxlevel));
    end
    W = i_explore(net, m0, Ktop + 2, opt);
    % an infinite-server transition drawing from P0 and another place has a
    % degree on P0 capped by the other place, which is bounded: read the cap
    for t = find(infdeg)
        inp = other(pre(other, t) > 0);
        dg = min(floor(W.S(inp, :) ./ pre(inp, t)), [], 1);
        Kneed = max(Kneed, pre(p0, t) * max([dg, 0]));
    end
    if Ktop < Kneed + opt.extra
        Ktop = Kneed + opt.extra;
        continue
    end
    E = i_eliminate(W, net, Ktop);
    K = i_findK(E, Ktop, opt);
    if K >= 0, break; end
    Ktop = 2 * Ktop + 1;
end

% ---- QBD blocks
lv = E.levidx;                       % lv{k+1}: tangible indices of level k, sorted
Qt = E.Q;
A0 = full(Qt(lv{K + 1}, lv{K + 2}));
A1 = full(Qt(lv{K + 2}, lv{K + 2}));
A2 = full(Qt(lv{K + 2}, lv{K + 1}));
nL = numel(lv{K + 1});
if all(A0(:) == 0)
    line_error('LINE:unsupported:Structure', mfilename, sprintf(['place %d is bounded: no ' ...
        'transition raises its marking above level %d. The net has a finite state space; ' ...
        'solve it with SolverCTMC'], p0, K));
end
if all(A2(:) == 0)
    line_error('LINE:numerical:Instability', mfilename, sprintf(['the iSPN is unstable: no ' ...
        'transition lowers the marking of place %d above level %d, so it grows without bound'], p0, K));
end

% ---- stability: drift of the repeating chain
A = A0 + A1 + A2;
Aa = A; Aa(:, end) = 1;
piA = [zeros(1, nL - 1), 1] / Aa;
up = piA * A0 * ones(nL, 1);
down = piA * A2 * ones(nL, 1);
drift = [up, down];
if ~(up < down * (1 - 1e-12))
    line_error('LINE:numerical:Instability', mfilename, sprintf(['the iSPN is unstable: the mean ' ...
        'drift of place %d above level %d is up %.6g >= down %.6g (Haverkort (17.7)); no ' ...
        'steady state exists'], p0, K, up, down));
end

switch lower(opt.qbdmethod)
    case 'logred'
        Rm = qbd_R_logred(A2, A1, A0);
    case 'successive'
        Rm = qbd_R(A2, A1, A0);
    otherwise
        line_error('LINE:input:Argument', mfilename, ...
            sprintf('unknown OPTIONS.qbdmethod ''%s''; use ''logred'' or ''successive''', opt.qbdmethod));
end
spR = max(abs(eig(Rm)));
if ~(spR < 1)
    line_error('LINE:numerical:Instability', mfilename, sprintf(['the iSPN is unstable: the ' ...
        'spectral radius of R is %.6g >= 1'], spR));
end
Ni = inv(eye(nL) - Rm);

% ---- boundary equations (17.9) and normalisation (17.10)
bidx = [lv{1:K + 1}];
nb = numel(bidx);
B = full(Qt(bidx, bidx));
Bm = B;
kk = nb - nL + 1:nb;
Bm(kk, kk) = Bm(kk, kk) + Rm * A2;
w = ones(nb, 1);
w(kk) = Ni * ones(nL, 1);
Bm(:, end) = w;
rhs = [zeros(1, nb - 1), 1];
xb = rhs / Bm;
xb(abs(xb) < 1e-300) = 0;
x = cell(1, K + 1);
off = 0;
for i = 0:K
    n = numel(lv{i + 1});
    x{i + 1} = xb(off + 1:off + n);
    off = off + n;
end
xK = x{K + 1};

% ---- closed-form expectation of a reward vector over the tangible markings
c1 = xK * Rm * Ni;                   % weights of a(.) above K
c2 = xK * Rm * Rm * Ni * Ni;         % weights of b(.) above K
ev = @(r, what) i_expect(r, what, x, lv, K, Ktop, c1, c2, opt.tol);

% ---- measures
S = E.S;                             % P x ntangible markings
meanmarking = zeros(P, 1);
for p = 1:P
    meanmarking(p) = ev(S(p, :)', sprintf('marking of place %d', p));
end
EL2 = i_secondmoment(x, lv, K, xK, Rm, Ni, nL);
varlevel = max(EL2 - meanmarking(p0) ^ 2, 0);

% level distribution, x_K R^j 1 above K
dist = zeros(1, K + 1);
for i = 0:K, dist(i + 1) = sum(x{i + 1}); end
v = xK * Rm;
tail = 1 - sum(dist);
lvl = K;
while lvl < opt.distmax && tail > 1e-12
    lvl = lvl + 1;
    dist(lvl + 1) = sum(v);
    tail = tail - dist(lvl + 1);
    v = v * Rm;
end
if isfinite(opt.distmax) && lvl > opt.distmax
    dist = dist(1:opt.distmax + 1);
end
leveltail = max(1 - sum(dist), 0);

marginal = cell(1, P);
for p = other
    nmax = max(S(p, :));
    mg = zeros(1, nmax + 1);
    for n = 0:nmax
        mg(n + 1) = ev(double(S(p, :)' == n), sprintf('marginal of place %d', p));
    end
    marginal{p} = mg;
end
marginal{p0} = dist;

tput = zeros(1, T);
for t = 1:T
    tput(t) = ev(E.trate(:, t), sprintf('firing rate of transition %d', t));
end

nr = numel(opt.rewards);
reward = zeros(1, nr);
for j = 1:nr
    f = opt.rewards{j};
    rv = zeros(size(S, 2), 1);
    for s = 1:size(S, 2), rv(s) = f(S(:, s)); end
    reward(j) = ev(rv, sprintf('reward %d', j));
end

levelmarkings = cell(1, K + 1);
for i = 0:K, levelmarkings{i + 1} = S(:, lv{i + 1}); end

res = struct();
res.K = K; res.L = nL;
res.A0 = A0; res.A1 = A1; res.A2 = A2; res.R = Rm; res.B = B;
res.x = x; res.levelmarkings = levelmarkings;
res.drift = drift; res.spR = spR;
res.meanmarking = meanmarking; res.varlevel = varlevel;
res.leveldist = dist; res.leveltail = leveltail;
res.marginal = marginal; res.tput = tput; res.reward = reward;
res.ntangible = size(S, 2); res.nvanishing = E.nvan;
end

% ------------------------------------------------------------------------
function opt = i_options(o)
opt = struct('extra', 3, 'maxlevel', 200, 'maxstates', 2e5, 'tol', 1e-9, ...
    'distmax', 1e5, 'rewards', {{}}, 'qbdmethod', 'logred');
f = fieldnames(o);
for i = 1:numel(f)
    if ~isfield(opt, f{i})
        line_error('LINE:input:Argument', 'spn_ispn', sprintf('unknown option ''%s''', f{i}));
    end
    if ~isempty(o.(f{i})), opt.(f{i}) = o.(f{i}); end
end
if opt.extra < 3
    line_error('LINE:input:Argument', 'spn_ispn', 'OPTIONS.extra must be at least 3');
end
if ~iscell(opt.rewards), opt.rewards = {opt.rewards}; end
end

% ------------------------------------------------------------------------
function [en, w] = i_enabled(net, m)
% Enabled transitions of marking m and their effective rate (timed) or weight
% (immediate), RATE * min(enabling degree, SRV).
T = net.T;
en = false(1, T); w = zeros(1, T);
for t = 1:T
    pr = net.pre(:, t);
    if any(m < pr) || any(m >= net.inh(:, t)), continue; end
    inp = pr > 0;
    if any(inp)
        dg = min(floor(m(inp) ./ pr(inp)));
    else
        dg = 1;
    end
    en(t) = true;
    w(t) = net.rate(t) * min(dg, net.srv(t));
end
end

% ------------------------------------------------------------------------
function W = i_explore(net, m0, cap, opt)
% Breadth-first reachability with the level capped at CAP. A firing that would
% exceed CAP is recorded as an escape, with target 0.
P = net.P; T = net.T;
S = zeros(P, 1024); n = 0;
keys = containers.Map('KeyType', 'char', 'ValueType', 'double');
    function id = lookup(m)
        k = sprintf('%d,', m);
        if isKey(keys, k)
            id = keys(k);
        else
            n = n + 1;
            if n > opt.maxstates
                line_error('LINE:unsupported:Structure', 'spn_ispn', sprintf(['iSPN requirement 1 ' ...
                    'violated: more than %d markings below level %d; a place other than %d appears ' ...
                    'unbounded. Raise OPTIONS.maxstates if the net is just large'], opt.maxstates, cap, net.p0));
            end
            if n > size(S, 2), S(:, 2 * n) = 0; end
            S(:, n) = m;
            keys(k) = n;
            id = n;
        end
    end
if m0(net.p0) > cap
    line_error('LINE:input:Argument', 'spn_ispn', 'the initial marking of P0 exceeds the explored window');
end
lookup(m0);
src = zeros(1, 0); dst = zeros(1, 0); val = zeros(1, 0); trn = zeros(1, 0);
isvan = false(1, 0);
head = 0;
while head < n
    head = head + 1;
    m = S(:, head);
    [en, w] = i_enabled(net, m);
    v = any(en & net.imm);
    isvan(head) = v;
    if v
        fire = find(en & net.imm & w > 0);
        tot = sum(w(fire));
        if tot <= 0
            line_error('LINE:input:Argument', 'spn_ispn', 'an enabled immediate transition has zero weight');
        end
        w = w / tot;
    else
        fire = find(en & ~net.imm & w > 0);
    end
    for t = fire
        mn = m - net.pre(:, t) + net.post(:, t);
        if mn(net.p0) > cap
            id = 0;
        else
            id = lookup(mn);
        end
        src(end + 1) = head; dst(end + 1) = id; val(end + 1) = w(t); trn(end + 1) = t; %#ok<AGROW>
    end
end
W = struct('S', S(:, 1:n), 'src', src, 'dst', dst, 'val', val, 'trn', trn, ...
    'isvan', isvan(1:n), 'cap', cap);
end

% ------------------------------------------------------------------------
function E = i_eliminate(W, net, Ktop)
% Tangible generator over the window, vanishing markings eliminated; an
% escaped firing goes to a dummy column CAP+1 levels up.
n = size(W.S, 2);
tg = find(~W.isvan); vn = find(W.isvan);
lev = W.S(net.p0, :);
% tangible order: by level, then lexicographically on the other places
[~, ord] = sortrows([lev(tg)', W.S(net.other, tg)']);
tg = tg(ord);
nT = numel(tg); nV = numel(vn);
mapT = zeros(1, n); mapT(tg) = 1:nT;
mapV = zeros(1, n); mapV(vn) = 1:nV;
esc = nT + 1;                                     % dummy escape column
fromT = ~W.isvan(W.src);
% timed part
sel = fromT;
dT = W.dst(sel); sT = mapT(W.src(sel)); vT = W.val(sel); tT = W.trn(sel);
toT = dT > 0 & ~W.isvan(max(dT, 1));
toV = dT > 0 & W.isvan(max(dT, 1));
toE = dT == 0;
QTT = sparse(sT(toT), mapT(dT(toT)), vT(toT), nT, nT + 1);
QTT = QTT + sparse(sT(toE), esc * ones(1, nnz(toE)), vT(toE), nT, nT + 1);
QTV = sparse(sT(toV), mapV(dT(toV)), vT(toV), nT, nV);
trate = full(sparse(sT, tT, vT, nT, net.T));    % timed firing rates per marking
% vanishing part
sel = ~fromT;
dV = W.dst(sel); sV = mapV(W.src(sel)); vV = W.val(sel); tV = W.trn(sel);
toT = dV > 0 & ~W.isvan(max(dV, 1));
toV = dV > 0 & W.isvan(max(dV, 1));
toE = dV == 0;
PVT = sparse(sV(toT), mapT(dV(toT)), vV(toT), nV, nT + 1);
PVT = PVT + sparse(sV(toE), esc * ones(1, nnz(toE)), vV(toE), nV, nT + 1);
PVV = sparse(sV(toV), mapV(dV(toV)), vV(toV), nV, nV);
if nV > 0
    IP = speye(nV) - PVV;
    if condest(IP) > 1e14
        line_error('LINE:unsupported:Structure', 'spn_ispn', ['the immediate transitions ' ...
            'contain a loop of vanishing markings that is never left (a timeless trap)']);
    end
    G = IP \ full(PVT);
    Q = QTT + QTV * sparse(G);
    Fimm = full(sparse(sV, tV, vV, nV, net.T));  % firing probability per vanishing marking
    trate = trate + full(QTV * (IP \ Fimm));
else
    Q = QTT;
end
Q = full(Q);
% R2 including the immediate chains: no move of more than one level
levT = [lev(tg), Ktop + 3];
[ii, jj, vv] = find(Q);
big = abs(levT(jj) - levT(ii)) > 1 & abs(vv') > 1e-14;
rowsok = levT(ii) <= Ktop;
k = find(big & rowsok, 1);
if ~isempty(k)
    line_error('LINE:unsupported:Structure', 'spn_ispn', sprintf(['iSPN requirement 2 violated: ' ...
        'a timed firing followed by immediate firings moves the unbounded place from level %d ' ...
        'to level %d, but a level may change by at most one'], levT(ii(k)), levT(jj(k))));
end
Q(:, 1:nT) = Q(:, 1:nT) - diag(diag(Q(:, 1:nT)));
Q(:, 1:nT) = Q(:, 1:nT) - diag(sum(Q, 2));      % the escape mass leaves too
Q = Q(:, 1:nT);
levidx = cell(1, Ktop + 2);
lt = lev(tg);
for k = 0:Ktop + 1
    levidx{k + 1} = find(lt == k);
end
E = struct('Q', Q, 'S', W.S(:, tg), 'levidx', {levidx}, 'trate', trate, 'nvan', nV, 'p0', net.p0);
end

% ------------------------------------------------------------------------
function K = i_findK(E, Ktop, opt)
% smallest K whose blocks repeat throughout the window K..Ktop
lv = E.levidx; Q = E.Q; S = E.S;
K = -1;
for c = 0:Ktop - 3
    ref = lv{c + 1};
    if isempty(ref), continue; end
    ok = true;
    ph = S(:, ref); ph(E.p0, :) = [];
    for k = c + 1:Ktop + 1
        idx = lv{k + 1};
        pk = S(:, idx); pk(E.p0, :) = [];
        if ~isequal(pk, ph), ok = false; break; end
    end
    if ~ok, continue; end
    F0 = Q(lv{c + 1}, lv{c + 2});
    L1 = Q(lv{c + 2}, lv{c + 2});
    D1 = Q(lv{c + 2}, lv{c + 1});
    sc = max([1, max(abs(F0(:))), max(abs(L1(:))), max(abs(D1(:)))]);
    for k = c + 1:Ktop
        if max(max(abs(Q(lv{k + 1}, lv{k + 2}) - F0))) > opt.tol * sc, ok = false; break; end
        if max(max(abs(Q(lv{k + 1}, lv{k + 1}) - L1))) > opt.tol * sc, ok = false; break; end
        if max(max(abs(Q(lv{k + 1}, lv{k}) - D1))) > opt.tol * sc, ok = false; break; end
    end
    if ok
        K = c;
        return
    end
end
end

% ------------------------------------------------------------------------
function y = i_expect(r, what, x, lv, K, Ktop, c1, c2, tol)
% E[r] for a reward r over the tangible markings, affine in the level above K:
% r(K+j) = a + (j-1) b for j >= 1, verified over the explored window.
y = 0;
for i = 0:K
    y = y + x{i + 1} * r(lv{i + 1});
end
a = r(lv{K + 2});
b = r(lv{K + 3}) - a;
sc = max([1; abs(a); abs(b)]);
for j = 3:Ktop - K
    if max(abs(r(lv{K + j + 1}) - a - (j - 1) * b)) > tol * sc * j
        line_error('LINE:input:Argument', 'spn_ispn', sprintf(['the %s is not affine in the ' ...
            'level above K = %d, so it has no closed form'], what, K));
    end
end
y = y + c1 * a + c2 * b;
end

% ------------------------------------------------------------------------
function m2 = i_secondmoment(x, lv, K, xK, Rm, Ni, nL)
% E[level^2] = sum_{i<=K} i^2 x_i 1 + x_K [K^2 R N + 2K R N^2 + R (I+R) N^3] 1
m2 = 0;
for i = 0:K
    m2 = m2 + i ^ 2 * sum(x{i + 1});
end
e = ones(nL, 1);
I = eye(nL);
m2 = m2 + xK * (K ^ 2 * Rm * Ni + 2 * K * Rm * Ni * Ni + Rm * (I + Rm) * Ni ^ 3) * e;
end
