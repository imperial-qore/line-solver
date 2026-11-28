function [alpha, ci, info] = cosimla_core(A, K, trans, reward, options, isctmc, caller)
% [ALPHA, CI, INFO] = COSIMLA_CORE(A, K, TRANS, REWARD, OPTIONS, ISCTMC, CALLER)
%
% Shared engine of dtmc_cosimla and ctmc_cosimla: COSIMLA (COmbined
% SIMulation and Linear Algebra) with a general finite regeneration set,
% Glynn and Zheng (WSC 2023), extending Zheng, Infanger and Glynn (WSC 2022).
%
% A DTMC is analysed directly. A CTMC is analysed through its embedded jump
% chain: the jump chain with reward r(x)/q(x) in the numerator and holding
% weight 1/q(x) in the denominator has the ratio of the CTMC stationary
% expectation, so the paper's estimator (1) applies with e replaced by the
% holding weight h. In the DTMC case h = 1, which is the paper's e.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

%% options
if nargin < 5 || isempty(options)
    options = struct();
end
nsamples = cosimla_opt(options, 'nsamples', 1000);
seed = cosimla_opt(options, 'seed', 23000);
maxsteps = cosimla_opt(options, 'maxsteps', 1e7);
conflevel = cosimla_opt(options, 'conflevel', 0.95);
if ~isscalar(nsamples) || nsamples < 2 || nsamples ~= round(nsamples)
    line_error('LINE:input:Option', caller, 'options.nsamples must be an integer >= 2 (it sets the variance estimate of every boundary state).');
end
if ~isscalar(conflevel) || conflevel <= 0 || conflevel >= 1
    line_error('LINE:input:Option', caller, 'options.conflevel must lie in (0,1).');
end
if ~isscalar(maxsteps) || maxsteps < 1
    line_error('LINE:input:Option', caller, 'options.maxsteps must be a positive number.');
end

%% center set A and regeneration set K
if isempty(A) || ~isnumeric(A) || ~ismatrix(A)
    line_error('LINE:input:Argument', caller, 'The center set A must be a non-empty numeric matrix with one state per row.');
end
nA = size(A,1);
if islogical(K)
    if numel(K) ~= nA
        line_error('LINE:input:Argument', caller, 'A logical K must have one entry per row of A.');
    end
    Kidx = find(K(:)');
else
    Kidx = unique(K(:)');
end
if isempty(Kidx) || any(Kidx < 1) || any(Kidx > nA) || any(Kidx ~= round(Kidx))
    line_error('LINE:input:Argument', caller, 'The regeneration set K must be a non-empty set of row indices of A.');
end
isK = false(1,nA); isK(Kidx) = true;
Aprime = find(~isK);
nK = numel(Kidx);
posK = zeros(1,nA); posK(Kidx) = 1:nK;   % position of a state of A inside K

Amap = containers.Map('KeyType','char','ValueType','double');
for i=1:nA
    key = cosimla_key(A(i,:));
    if isKey(Amap, key)
        line_error('LINE:input:Argument', caller, 'The center set A contains the state [%s] twice.', num2str(A(i,:)));
    end
    Amap(key) = i;
end

%% one-step transitions out of every state of A, boundary set D
tla = tic;
Dmap = containers.Map('KeyType','char','ValueType','double');
Dstates = zeros(0, size(A,2));
nD = 0;
rA = [];      % raw reward on A (truncation baseline)
rrA = [];     % reward of the analysed chain: r (DTMC) or r/q (CTMC)
hA = zeros(nA,1);
tI = []; tJ = []; tV = []; tR = [];        % A -> A triplets (probability, raw weight)
dI = []; dJ = []; dV = []; dR = [];        % A -> D triplets
for i=1:nA
    x = A(i,:);
    [Y, p, w, h] = cosimla_step(trans, x, isctmc, caller);
    rx = cosimla_reward(reward, x, caller);
    if i == 1
        R = numel(rx);
        rA = zeros(nA, R); rrA = zeros(nA, R);
    elseif numel(rx) ~= R
        line_error('LINE:input:Argument', caller, 'The reward function must return the same number of rewards in every state.');
    end
    rA(i,:) = rx;
    rrA(i,:) = rx * h;
    hA(i) = h;
    for j=1:size(Y,1)
        key = cosimla_key(Y(j,:));
        if isKey(Amap, key)
            tI(end+1) = i; tJ(end+1) = Amap(key); tV(end+1) = p(j); tR(end+1) = w(j); %#ok<AGROW>
        else
            if isKey(Dmap, key)
                d = Dmap(key);
            else
                nD = nD + 1; d = nD;
                Dmap(key) = d;
                Dstates(d,:) = Y(j,:);
            end
            dI(end+1) = i; dJ(end+1) = d; dV(end+1) = p(j); dR(end+1) = w(j); %#ok<AGROW>
        end
    end
end
PAA = sparse(tI, tJ, tV, nA, nA);
PAD = sparse(dI, dJ, dV, nA, nD);

%% linear algebra on the center (Section 3 of the paper)
P11 = PAA(Kidx, Kidx);
P12 = PAA(Kidx, Aprime);
P21 = PAA(Aprime, Kidx);
P22 = PAA(Aprime, Aprime);
P13 = PAD(Kidx, :);
P23 = PAD(Aprime, :);
nAp = numel(Aprime);
if nAp > 0
    X = (speye(nAp) - P22) \ [rrA(Aprime,:), hA(Aprime), full(P21), full(P23)];
    Xr = X(:, 1:R);
    Xh = X(:, R+1);
    X21 = X(:, R+1+(1:nK));
    X23 = X(:, R+1+nK+(1:nD));
    ar = rrA(Kidx,:) + P12*Xr;               % a(r) = r1 + P12 (I-P22)^-1 r2
    ae = hA(Kidx) + P12*Xh;                  % a(e), e replaced by the holding weight
    Atil = full(P11) + P12*X21;              % A~ = P11 + P12 (I-P22)^-1 P21
    F = full(P13) + P12*X23;                 % F  = P13 + P12 (I-P22)^-1 P23
else
    ar = rrA(Kidx,:);
    ae = hA(Kidx);
    Atil = full(P11);
    F = full(P13);
end
ar = full(ar); ae = full(ae); Atil = full(Atil); F = full(F);
latime = toc(tla);

%% simulation of the excursions from D back to K
tsim = tic;
stream = RandStream('mt19937ar', 'Seed', seed);
wr = zeros(nD, R);       % w~_n(r)
we = zeros(nD, 1);       % w~_n(e)
Hn = zeros(nD, nK);      % H~_n
pathR = zeros(nsamples, R, nD);
pathE = zeros(nsamples, nD);
pathHit = zeros(nsamples, nD);
cache = containers.Map('KeyType','char','ValueType','any');
totsteps = 0;
for d=1:nD
    for s=1:nsamples
        x = Dstates(d,:);
        key = cosimla_key(x);
        Rsum = zeros(1,R); Esum = 0; steps = 0;
        while true
            if isKey(cache, key)
                c = cache(key);
            else
                [Yc, pc, ~, hc] = cosimla_step(trans, x, isctmc, caller);
                rc = cosimla_reward(reward, x, caller);
                if numel(rc) ~= R
                    line_error('LINE:input:Argument', caller, 'The reward function must return the same number of rewards in every state.');
                end
                c = struct('Y', Yc, 'cum', cumsum(pc(:)'), 'r', rc * hc, 'h', hc);
                cache(key) = c;
            end
            Rsum = Rsum + c.r;
            Esum = Esum + c.h;
            u = rand(stream);
            j = find(c.cum > u * c.cum(end), 1, 'first');
            if isempty(j)
                j = numel(c.cum);
            end
            x = c.Y(j,:);
            key = cosimla_key(x);
            steps = steps + 1;
            if isKey(Amap, key)
                ia = Amap(key);
                if isK(ia)
                    break
                end
            end
            if steps >= maxsteps
                line_error('LINE:numerical:NonConvergence', caller, 'An excursion from boundary state [%s] did not return to the regeneration set within options.maxsteps = %g steps; the chain may not be positive recurrent, or K should be enlarged.', num2str(Dstates(d,:)), maxsteps);
            end
        end
        totsteps = totsteps + steps;
        pathR(s,:,d) = Rsum;
        pathE(s,d) = Esum;
        pathHit(s,d) = posK(ia);
    end
    wr(d,:) = mean(pathR(:,:,d), 1);
    we(d) = mean(pathE(:,d));
    Hn(d,:) = accumarray(pathHit(:,d), 1, [nK 1])' / nsamples;
end
simtime = toc(tsim);

%% estimator (1)
PKhat = Atil + F*Hn;
piK = dtmc_solve(PKhat);
piK = piK(:)' / sum(piK);
num = piK * (ar + F*wr);
den = piK * (ae + F*we);
alpha = num / den;

%% delta-method confidence interval (linearization after (1))
% alpha_n - alpha ~ [ pi F (w_n(r) - alpha w_n(e)) + pi F (H_n - H) G (a(r) - alpha a(e)
%                     + F (w(r) - alpha w(e))) ] / (pi (a(e) + F w(e))),
% G = (I - P_K + Pi_K)^-1. Every term is a mean over independent paths from a
% boundary state y, so per path Z = R - alpha*E + c(X_TK), c = G(...), and
% Var(alpha_n) = sum_y (pi F)_y^2 Var(Z_y) / n / den^2.
z = sim_norminv((1 + conflevel)/2);
stderr = zeros(1,R);
if nD > 0
    G = inv(eye(nK) - PKhat + ones(nK,1)*piK);
    f = piK * F;
    for k=1:R
        c = G * (ar(:,k) - alpha(k)*ae + F*(wr(:,k) - alpha(k)*we));
        v = 0;
        for d=1:nD
            Z = pathR(:,k,d) - alpha(k)*pathE(:,d) + c(pathHit(:,d));
            v = v + f(d)^2 * var(Z) / nsamples;
        end
        stderr(k) = sqrt(v) / den;
    end
end
halfwidth = z * stderr;
ci = [alpha(:) - halfwidth(:), alpha(:) + halfwidth(:)];

%% plain truncation at the same center, for comparison
if isctmc
    QA = sparse(tI, tJ, tR, nA, nA);
    QA = QA - diag(sum(QA,2));
    piT = ctmc_solve(full(QA));
else
    PT = PAA + spdiags(full(sum(PAD,2)), 0, nA, nA);  % mass leaving A stays put
    piT = dtmc_solve(full(PT));
end
alphaTrunc = piT(:)' * rA;

info = struct();
info.halfwidth = halfwidth;
info.stderr = stderr;
info.conflevel = conflevel;
info.piK = piK;
info.PK = PKhat;
info.D = Dstates;
info.nA = nA;
info.nK = nK;
info.nD = nD;
info.nsamples = nsamples;
info.steps = totsteps;
info.alphaTrunc = alphaTrunc;
info.latime = latime;
info.simtime = simtime;
end

function v = cosimla_opt(options, name, default)
if isfield(options, name) && ~isempty(options.(name))
    v = options.(name);
else
    v = default;
end
end

function key = cosimla_key(x)
key = sprintf('%.17g,', x + 0);   % + 0 folds -0 onto 0
end

function rx = cosimla_reward(reward, x, caller)
rx = reward(x);
rx = double(rx(:)');
if isempty(rx) || any(~isfinite(rx))
    line_error('LINE:input:Argument', caller, 'The reward function returned an empty or non-finite value at state [%s].', num2str(x));
end
end

function [Y, p, w, h] = cosimla_step(trans, x, isctmc, caller)
% Successors Y of state x, their jump probabilities p, raw weights w (rates or
% probabilities) and the holding weight h (1/q(x) for a CTMC, 1 for a DTMC).
[Y, w] = trans(x);
w = double(w(:));
if size(Y,1) ~= numel(w) || (~isempty(Y) && size(Y,2) ~= numel(x))
    line_error('LINE:input:Argument', caller, 'The transition function must return one successor row of width %d per weight.', numel(x));
end
if any(w < 0) || any(~isfinite(w))
    line_error('LINE:input:Argument', caller, 'The transition function returned a negative or non-finite weight at state [%s].', num2str(x));
end
keep = w > 0;
if isctmc
    keep = keep & ~all(Y == x, 2);   % a self-loop is not a CTMC transition
end
Y = Y(keep,:);
w = w(keep);
q = sum(w);
if isctmc
    if q <= 0
        line_error('LINE:input:Argument', caller, 'State [%s] is absorbing (zero total outgoing rate): the chain is not irreducible.', num2str(x));
    end
    p = w / q;
    h = 1 / q;
else
    if abs(q - 1) > 1e-8
        line_error('LINE:input:Argument', caller, 'The transition probabilities out of state [%s] sum to %g, not 1.', num2str(x), q);
    end
    p = w;
    h = 1;
end
end
