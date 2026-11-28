function res = sim_prio_tailquantile(lambda, mu, p, varargin)
% SIM_PRIO_TAILQUANTILE Tail quantile of the sojourn time in a non-preemptive priority M/M/1.
%
% RES = SIM_PRIO_TAILQUANTILE(LAMBDA, MU, P) estimates, for every class k, the
% P-quantile Q_k(P) of the steady-state response (sojourn) time of a single
% server with K classes, Poisson arrivals of rate LAMBDA(k), exponential service
% of rate MU(k) and NON-PREEMPTIVE priority, class 1 highest, FCFS within a
% class. P is meant to be close to 1 (0.999, 1-1e-5, 1-1e-10), where a plain
% simulation sees almost no sample in the tail.
%
% The method is Algorithm 1 of Guang et al. (WSC 2022):
%   1. m2 regenerative cycles under the original law give E[alpha_k], the mean
%      number of class-k jobs per cycle (renewal-reward denominator).
%   2. The adaptive cross-entropy method learns exponential importance rates
%      (lambda~, mu~), raising a level gamma_t (the (1-rho) sample quantile of
%      the per-cycle maximum class-k response time) until it reaches gammaMax.
%   3. m1 cycles are sampled under a SWITCHING change of measure: the
%      importance rates apply until tau_k, the arrival of the first class-k job
%      whose lower bound R' (its own service, the queued work of classes <= k
%      and the residual service in progress) exceeds gammaMax, and the original
%      law applies from then on. Each class-k job carries the likelihood ratio
%      L(E) at its enter-service epoch E.
%   4. Q^ = R~_(n_p), n_p = min{n : sum_{i>=n} L_(i) <= (1-p) (m1/m2) sum alpha_k},
%      over the class-k response times sorted ascending (eq. 8).
% The interval is the batching interval of Section 4: the cycles are split into
% r batches, eq. (8) is re-evaluated on each, and
% CI = Q^ -/+ t sigma^_m/sqrt(r), sigma^_m^2 = sum (Q^_b - Q^)^2/(r-1),
% with t the Student-t quantile with r-1 degrees of freedom. Section 4 prints
% the normal 1.96, which is the r -> infinity limit only: with r fixed and the
% batches growing, Theorem 1 makes the r batch quantiles asymptotically iid
% normal, so the studentized pivot is t_{r-1} (the batching method of Hsieh and
% Glynn 2002 the paper cites). At the default r = 10 the normal multiplier
% covers only P(|t_9| < 1.96) = 92%, which is what 10000 seeds measured for
% both classes of the (0.1, 0.2, 1, 1) queue; t_9 restores 95%.
%
% Without 'gammaMax' the CE loop stops by the heuristic of Remark 1: it ends at
% the first level gamma_t whose estimated tail probability is significantly
% below 1-p (upper normal bound at the requested confidence), i.e. the first
% level that is plausibly above Q_k(p). Two choices make this default efficient
% without a known gammaMax: (a) during CE the cycles stay under the importance
% rates for their whole length while those rates are stable (sum lambda~/mu~ <
% 0.95), so the CE statistics see the full excursion, and switch back at the
% previous level otherwise; (b) once Remark 1 stops the loop, the switching level
% of step 3 is the eq. (8) estimate of Q_k(p) from the last CE batch (a pilot
% quantile) rather than the last CE level, which Remark 1 places above Q_k(p).
% gammaMax only affects EFFICIENCY: the
% estimator is unbiased under any switching level, so a CE loop that hits
% 'maxIter' warns and proceeds with its last level and rates.
%
% Options (name/value):
%   'cycles'     m1 = m2, regenerative cycles (default 10000)
%   'm1', 'm2'   importance-sampled and plain cycles separately (override 'cycles')
%   'ceSamples'  N, cycles per cross-entropy iteration (default 10000)
%   'rho'        CE elite fraction (default 0.1)
%   'maxIter'    CE iteration cap (default 50)
%   'gammaMax'   known upper bound of Q_k(p), scalar or one per class (default
%                [], use the Remark 1 test)
%   'importance' 'ce' (default) or 'none' (plain regenerative estimator, the
%                paper's Naive benchmark)
%   'isRates'    [lambda~, mu~] (1 x 2K, or one row per class) to skip CE;
%                requires 'gammaMax' (e.g. the LDP rates of Setayeshgar 2012)
%   'classes'    target classes (default 1:K)
%   'batches'    r, batches for the interval (default 10)
%   'confidence' interval level (default 0.95)
%   'seed'       nonnegative integer below 2^31 (default 23000)
%
% RES is a struct array, one element per target class, with fields
%   class, p, quantile, ciLower, ciUpper, halfWidth, tailProb (estimated
%   P(R > quantile)), batchQuantiles, lambdaIS, muIS, gammaMax, ceIterations,
%   ceLevels, numSamples (class-k jobs in the m1 cycles), meanAlpha
%   (E[alpha_k] estimate), m1, m2, importance.
%
% RANDOM NUMBERS. All draws come from one MRG32k3a stream (L'Ecuyer 1999) in
% L'Ecuyer's double-precision form, seeded from SEED by a fixed affine map and
% consumed in a fixed order (plain cycles, then CE and IS per class). The JAR,
% Python and C++ ports implement the same stream and the same order, so they
% return the same estimates for the same seed up to the last-ulp differences
% of the platform's log().
%
% Example:
%   r = sim_prio_tailquantile([0.1 0.2], [1 1], 0.999);   % Q ~ 8.524, 11.541
%
% Reference: J. Guang, G. Hong, X. Chen, X. Peng, L. Chen, B. Bai, G. Zhang,
% "Tail quantile estimation for non-preemptive priority queues", Proc. Winter
% Simulation Conference 2022, 85-96.
%
% See also SIM_FQUEST, SIM_FIRQUEST.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lambda = lambda(:)';
mu = mu(:)';
K = numel(lambda);
if K < 1 || numel(mu) ~= K
    line_error(mfilename, 'lambda and mu must be nonempty vectors of equal length.');
end
if any(~isfinite(lambda)) || any(lambda <= 0) || any(~isfinite(mu)) || any(mu <= 0)
    line_error(mfilename, 'The arrival and service rates must be positive and finite.');
end
if sum(lambda ./ mu) >= 1
    line_error(mfilename, sprintf('The queue must be stable, utilization %g >= 1.', sum(lambda ./ mu)));
end
if ~isscalar(p) || ~(p > 0 && p < 1)
    line_error(mfilename, 'p must be a scalar in (0,1).');
end

opt = struct('cycles', 10000, 'm1', [], 'm2', [], 'cesamples', 10000, 'rho', 0.1, ...
    'maxiter', 50, 'gammamax', [], 'importance', 'ce', 'isrates', [], 'classes', 1:K, ...
    'batches', 10, 'confidence', 0.95, 'seed', 23000);
for i = 1:2:numel(varargin)
    if i+1 > numel(varargin)
        line_error(mfilename, sprintf('option %s has no value', char(varargin{i})));
    end
    name = lower(char(varargin{i}));
    if ~isfield(opt, name)
        line_error(mfilename, sprintf('unknown option %s', char(varargin{i})));
    end
    opt.(name) = varargin{i+1};
end
if isempty(opt.m1), opt.m1 = opt.cycles; end
if isempty(opt.m2), opt.m2 = opt.cycles; end
m1 = opt.m1; m2 = opt.m2; N = opt.cesamples; r = opt.batches;
isInt = @(x) isscalar(x) && isfinite(x) && x == floor(x);
if ~isInt(r) || r < 2
    line_error(mfilename, 'batches must be an integer >= 2.');
end
if ~isInt(m1) || ~isInt(m2) || m1 < r || m2 < r
    line_error(mfilename, 'm1 and m2 must be integers no smaller than the number of batches.');
end
if ~isInt(N) || N < 1
    line_error(mfilename, 'ceSamples must be a positive integer.');
end
if ~(opt.rho > 0 && opt.rho < 1)
    line_error(mfilename, 'rho must lie in (0,1).');
end
if ~isInt(opt.maxiter) || opt.maxiter < 1
    line_error(mfilename, 'maxIter must be a positive integer.');
end
if ~(opt.confidence > 0 && opt.confidence < 1)
    line_error(mfilename, 'confidence must lie in (0,1).');
end
if ~isInt(opt.seed) || opt.seed < 0 || opt.seed >= 2^31
    line_error(mfilename, 'seed must be an integer in [0, 2^31).');
end
classes = opt.classes(:)';
if isempty(classes) || any(classes < 1) || any(classes > K) || any(classes ~= floor(classes))
    line_error(mfilename, 'classes must be indices in 1..K.');
end
nc = numel(classes);
importance = lower(char(opt.importance));
if ~any(strcmp(importance, {'ce', 'none'}))
    line_error(mfilename, 'importance must be ''ce'' or ''none''.');
end
gmax = opt.gammamax(:)';
if ~isempty(gmax)
    if isscalar(gmax), gmax = repmat(gmax, 1, nc); end
    if numel(gmax) ~= nc || any(~(gmax > 0))
        line_error(mfilename, 'gammaMax must be positive, a scalar or one value per target class.');
    end
end
isr = opt.isrates;
if ~isempty(isr)
    if size(isr, 2) ~= 2*K || ~(size(isr, 1) == 1 || size(isr, 1) == nc)
        line_error(mfilename, 'isRates must be 1 x 2K or one row of 2K rates per target class.');
    end
    if any(~(isr(:) > 0)) || any(~isfinite(isr(:)))
        line_error(mfilename, 'isRates must be positive and finite.');
    end
    if isempty(gmax)
        line_error(mfilename, 'isRates needs gammaMax, the level at which the measure switches back.');
    end
    if size(isr, 1) == 1, isr = repmat(isr, nc, 1); end
    importance = 'given';
end
z = sim_norminv((1 + opt.confidence)/2);       % Remark 1 test (large-sample CLT)
tcrit = sim_tinv((1 + opt.confidence)/2, r - 1);  % batching interval (r batches)

rng = prio_mrg_seed(opt.seed);

% Step 1: plain cycles, shared by every target class (the renewal-reward denominator).
alphaAll = zeros(m2, K);
for i = 1:m2
    [~, ~, nArr, ~, ~, ~, ~, rng] = prio_cycle(lambda, mu, lambda, mu, 1, Inf, false, rng);
    alphaAll(i, :) = nArr;
end

res = struct('class', {}, 'p', {}, 'quantile', {}, 'ciLower', {}, 'ciUpper', {}, ...
    'halfWidth', {}, 'tailProb', {}, 'batchQuantiles', {}, 'lambdaIS', {}, 'muIS', {}, ...
    'gammaMax', {}, 'ceIterations', {}, 'ceLevels', {}, 'numSamples', {}, 'meanAlpha', {}, ...
    'm1', {}, 'm2', {}, 'importance', {});

for ci = 1:nc
    k = classes(ci);
    alpha = alphaAll(:, k);
    abar = mean(alpha);
    if abar <= 0
        line_error(mfilename, sprintf('No class-%d job was seen in %d cycles; increase m2.', k, m2));
    end
    ceLevels = zeros(1, 0);
    ceIter = 0;
    switch importance
        case 'none'
            lamIS = lambda; muIS = mu; gsw = Inf; useIS = false;
        case 'given'
            lamIS = isr(ci, 1:K); muIS = isr(ci, K+1:2*K); gsw = gmax(ci); useIS = true;
        otherwise
            % Step 2: adaptive cross-entropy search for the importance rates.
            lamIS = lambda; muIS = mu; useIS = true;
            gPrev = Inf; reached = false;
            if ~isempty(gmax), gTarget = gmax(ci); else, gTarget = []; end
            for it = 1:opt.maxiter
                % CE-stage switching level: with a known target, switch there;
                % otherwise keep the whole cycle under the importance rates while
                % they are stable, so the CE statistics see the full excursion,
                % and fall back to the last level when they are not (an unstable
                % tilted queue would never empty).
                if ~isempty(gTarget)
                    gswCE = gTarget;
                elseif sum(lamIS ./ muIS) < 0.95
                    gswCE = Inf;
                else
                    gswCE = gPrev;
                end
                maxR = zeros(N, 1); T = zeros(N, 1); nA = zeros(N, K); nS = zeros(N, K); sS = zeros(N, K);
                jobsR = cell(N, 1); jobsL = cell(N, 1);
                for i = 1:N
                    [R, logL, ~, Ti, nAi, nSi, sSi, rng] = prio_cycle(lambda, mu, lamIS, muIS, k, gswCE, true, rng);
                    jobsR{i} = R; jobsL{i} = exp(logL);
                    if ~isempty(R), maxR(i) = max(R); end
                    T(i) = Ti; nA(i, :) = nAi; nS(i, :) = nSi; sS(i, :) = sSi;
                end
                srt = sort(maxR);
                g = srt(ceil((1 - opt.rho) * N));
                if ~isempty(gTarget), g = min(g, gTarget); end
                w = zeros(N, 1);
                for i = 1:N
                    w(i) = sum(jobsL{i}(jobsR{i} > g));
                end
                [lamIS, muIS] = prio_ce_update(w, T, nA, nS, sS, lamIS, muIS);
                ceIter = it;
                ceLevels(end+1) = g; %#ok<AGROW>
                if ~isempty(gTarget)
                    stop = (g >= gTarget);
                else
                    % Remark 1: is gamma_t plausibly above Q_k(p)?
                    Ghat = mean(w) / abar;
                    se = sqrt(prio_var(w)/N + Ghat^2 * prio_var(alpha)/m2) / abar;
                    stop = (Ghat + z*se < 1 - p);
                end
                gPrev = g;
                if stop
                    reached = true;
                    break
                end
            end
            if ~reached
                line_warning(mfilename, sprintf(['class %d: the CE level did not pass Q(p) in %d iterations ', ...
                    '(last level %g); the estimate stays unbiased but may be inefficient.'], k, opt.maxiter, gPrev));
            end
            gsw = gPrev;
            if isempty(gTarget) && reached
                % Pilot switching level: the eq. (8) quantile of the last CE
                % batch, which is unbiased under any measure. Switching at the
                % pilot estimate instead of at the last CE level (which Remark 1
                % places well above Q_k(p)) keeps the importance rates on for
                % less of the excursion and cuts the variance sharply in the
                % far tail.
                Rp = vertcat(jobsR{:}); Lp = vertcat(jobsL{:});
                if ~isempty(Rp)
                    gsw = prio_quantile(Rp, Lp, p, N, m2, sum(alpha));
                end
            end
    end

    % Step 3: importance-sampled cycles under the switching change of measure.
    Rcell = cell(m1, 1); Lcell = cell(m1, 1);
    for i = 1:m1
        [R, logL, ~, ~, ~, ~, ~, rng] = prio_cycle(lambda, mu, lamIS, muIS, k, gsw, useIS, rng);
        Rcell{i} = R; Lcell{i} = exp(logL);
    end
    cnt = cellfun(@numel, Rcell);
    if sum(cnt) == 0
        line_error(mfilename, sprintf('No class-%d job was seen in %d importance-sampled cycles; increase m1.', k, m1));
    end
    Rall = vertcat(Rcell{:}); Lall = vertcat(Lcell{:});
    % Step 4: the quantile, eq. (8), and its batching interval.
    [q, tailNum] = prio_quantile(Rall, Lall, p, m1, m2, sum(alpha));
    qb = zeros(1, r);
    cyc = [0; cumsum(cnt)];
    for b = 0:r-1
        i1 = floor(b*m1/r); i2 = floor((b+1)*m1/r);
        j1 = floor(b*m2/r); j2 = floor((b+1)*m2/r);
        idx = cyc(i1+1)+1:cyc(i2+1);
        if isempty(idx)
            line_error(mfilename, sprintf('Batch %d holds no class-%d job; increase m1 or reduce batches.', b+1, k));
        end
        qb(b+1) = prio_quantile(Rall(idx), Lall(idx), p, i2-i1, j2-j1, sum(alpha(j1+1:j2)));
    end
    sig = sqrt(sum((qb - q).^2) / (r - 1));
    hw = tcrit * sig / sqrt(r);

    e = struct();
    e.class = k;
    e.p = p;
    e.quantile = q;
    e.ciLower = q - hw;
    e.ciUpper = q + hw;
    e.halfWidth = hw;
    e.tailProb = (tailNum / m1) / abar;
    e.batchQuantiles = qb;
    e.lambdaIS = lamIS;
    e.muIS = muIS;
    e.gammaMax = gsw;
    e.ceIterations = ceIter;
    e.ceLevels = ceLevels;
    e.numSamples = numel(Rall);
    e.meanAlpha = abar;
    e.m1 = m1;
    e.m2 = m2;
    e.importance = importance;
    res(ci) = e;
end
end

function v = prio_var(x)
% Sample variance with the n-1 divisor, 0 for a single value.
n = numel(x);
if n < 2
    v = 0;
else
    mx = sum(x) / n;
    v = sum((x - mx).^2) / (n - 1);
end
end

function [q, tailNum] = prio_quantile(R, L, p, m1, m2, sumAlpha)
% Eq. (8): the smallest order statistic whose tail weight is within the budget.
[Rs, ord] = sort(R);
Ls = L(ord);
n = numel(Rs);
thr = (1 - p) * m1 / m2 * sumAlpha;
suf = 0;
np = n + 1;
for i = n:-1:1
    suf = suf + Ls(i);
    if suf <= thr
        np = i;
    else
        break
    end
end
if np > n
    % Not even the largest sample is light enough to drop: P^(R > R_(n)) = 0
    % already, so R_(n) is the infimum in eq. (7).
    np = n;
end
q = Rs(np);
tailNum = 0;
for i = n:-1:1
    if Rs(i) > q
        tailNum = tailNum + Ls(i);
    else
        break
    end
end
end

function [lamNew, muNew] = prio_ce_update(w, T, nA, nS, sS, lamOld, muOld)
% Closed-form CE solution, eqs. (5)-(6): weighted MLE of exponential rates over
% the importance-sampled part [0, tau_k ^ alpha] of every cycle. A rate whose
% weighted count or exposure is zero keeps its previous value, since the elite
% cycles carry no information about it.
K = numel(lamOld);
lamNew = lamOld; muNew = muOld;
wT = sum(w .* T);
for l = 1:K
    na = sum(w .* nA(:, l));
    if na > 0 && wT > 0
        lamNew(l) = na / wT;
    end
    ns = sum(w .* nS(:, l));
    ws = sum(w .* sS(:, l));
    if ns > 0 && ws > 0
        muNew(l) = ns / ws;
    end
end
end

function [R, logL, nArr, T, nA, nS, sS, rng] = prio_cycle(lam, mu, lamIS, muIS, k, gsw, useIS, rng)
% One regenerative cycle, from an empty system to the departure that empties it.
% R, logL: response time and log-likelihood ratio L(E) of each class-k job, in
% departure order. nArr: arrivals per class. T = tau_k ^ alpha, and nA, nS, sS:
% arrivals, importance-drawn services and their total per class over [0, T].
K = numel(lam);
R = zeros(0, 1); logL = zeros(0, 1);
nArr = zeros(1, K); nA = zeros(1, K); nS = zeros(1, K); sS = zeros(1, K);
T = 0;
isOn = useIS;
logJ = 0;
c = sum(lamIS - lam);
logFrozen = 0;
na = zeros(1, K);
for l = 1:K
    if isOn, rate = lamIS(l); else, rate = lam(l); end
    [u, rng] = prio_mrg_next(rng);
    na(l) = -log(u) / rate;
end
cap = 16;
Qa = zeros(K, cap); Qs = zeros(K, cap);
head = ones(1, K); tail = zeros(1, K);
busy = false; dep = Inf; svcCls = 0; svcArr = 0; svcLogL = 0;
work = 0; nqk = 0;
while true
    tmin = na(1); l = 1;
    for j = 2:K
        if na(j) < tmin
            tmin = na(j); l = j;
        end
    end
    if busy && dep <= tmin
        % Departure.
        t = dep;
        if svcCls == k
            R(end+1, 1) = t - svcArr; %#ok<AGROW>
            logL(end+1, 1) = svcLogL; %#ok<AGROW>
        end
        j = 0;
        for jj = 1:K
            if tail(jj) >= head(jj)
                j = jj;
                break
            end
        end
        if j == 0
            if isOn, T = t; end
            return
        end
        arr = Qa(j, head(j)); S = Qs(j, head(j));
        head(j) = head(j) + 1;
        if j <= k
            work = work - S;
            nqk = nqk - 1;
            if nqk == 0, work = 0; end
        end
        % Start service of the dequeued job.
        if j > k
            if isOn, rate = muIS(j); else, rate = mu(j); end
            [u, rng] = prio_mrg_next(rng);
            S = -log(u) / rate;
            if isOn
                nS(j) = nS(j) + 1; sS(j) = sS(j) + S;
                logJ = logJ + log(mu(j)/muIS(j)) - (mu(j) - muIS(j)) * S;
            end
        end
        dep = t + S; svcCls = j; svcArr = arr;
        if j == k
            if isOn, svcLogL = logJ + c*t; else, svcLogL = logFrozen; end
        end
    else
        % Arrival of class l.
        t = tmin;
        nArr(l) = nArr(l) + 1;
        if isOn
            nA(l) = nA(l) + 1;
            logJ = logJ + log(lam(l)/lamIS(l));
        end
        S = 0;
        if l <= k
            if isOn, rate = muIS(l); else, rate = mu(l); end
            [u, rng] = prio_mrg_next(rng);
            S = -log(u) / rate;
            if isOn
                nS(l) = nS(l) + 1; sS(l) = sS(l) + S;
                logJ = logJ + log(mu(l)/muIS(l)) - (mu(l) - muIS(l)) * S;
            end
        end
        switched = false;
        if l == k && isOn
            if busy, Rp = dep - t + work + S; else, Rp = work + S; end
            if Rp > gsw
                % tau_k: freeze L and return to the original law. The arrival
                % clocks in progress are memoryless, so their residuals are
                % redrawn under the original rates.
                isOn = false; switched = true;
                T = t;
                logFrozen = logJ + c*t;
                for j = 1:K
                    [u, rng] = prio_mrg_next(rng);
                    na(j) = t - log(u) / lam(j);
                end
            end
        end
        if ~switched
            if isOn, rate = lamIS(l); else, rate = lam(l); end
            [u, rng] = prio_mrg_next(rng);
            na(l) = t - log(u) / rate;
        end
        if ~busy
            % Only the first arrival of a cycle finds the server idle.
            if l > k
                if isOn, rate = muIS(l); else, rate = mu(l); end
                [u, rng] = prio_mrg_next(rng);
                S = -log(u) / rate;
                if isOn
                    nS(l) = nS(l) + 1; sS(l) = sS(l) + S;
                    logJ = logJ + log(mu(l)/muIS(l)) - (mu(l) - muIS(l)) * S;
                end
            end
            busy = true; dep = t + S; svcCls = l; svcArr = t;
            if l == k
                if isOn, svcLogL = logJ + c*t; else, svcLogL = logFrozen; end
            end
        else
            tail(l) = tail(l) + 1;
            if tail(l) > cap
                Qa = [Qa, zeros(K, cap)]; %#ok<AGROW>
                Qs = [Qs, zeros(K, cap)]; %#ok<AGROW>
                cap = 2*cap;
            end
            Qa(l, tail(l)) = t; Qs(l, tail(l)) = S;
            if l <= k
                work = work + S;
                nqk = nqk + 1;
            end
        end
    end
end
end

function s = prio_mrg_seed(seed)
% Six MRG32k3a seeds from one integer by a fixed affine map, exact in doubles
% (seed < 2^31 and multipliers < 2^17 keep every product below 2^48).
m1 = 4294967087; m2 = 4294944443;
A = [1, 65539, 69069, 1, 65539, 69069];
B = [12345, 54321, 98765, 13579, 24680, 11111];
s = zeros(1, 6);
for i = 1:6
    if i <= 3, m = m1; else, m = m2; end
    s(i) = 1 + mod(seed * A(i) + B(i), m - 1);
end
end

function [u, s] = prio_mrg_next(s)
% L'Ecuyer's MRG32k3a in its double-precision form (SSJ's nextValue), so every
% codebase reproduces the stream bit for bit.
m1 = 4294967087; m2 = 4294944443;
p1 = 1403580 * s(2) - 810728 * s(1);
p1 = p1 - floor(p1 / m1) * m1;
if p1 < 0, p1 = p1 + m1; end
s(1) = s(2); s(2) = s(3); s(3) = p1;
p2 = 527612 * s(6) - 1370589 * s(4);
p2 = p2 - floor(p2 / m2) * m2;
if p2 < 0, p2 = p2 + m2; end
s(4) = s(5); s(5) = s(6); s(6) = p2;
if p1 > p2
    u = (p1 - p2) * 2.328306549295727688e-10;
else
    u = (p1 - p2 + m1) * 2.328306549295727688e-10;
end
end
