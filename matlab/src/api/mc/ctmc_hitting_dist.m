function [F, info] = ctmc_hitting_dist(trans, x0, target, t, options)
% [F, INFO] = CTMC_HITTING_DIST(TRANS, X0, TARGET, T, OPTIONS)
%
% Distribution of the hitting time of a rarely visited set by regenerative
% simulation of a continuous-time Markov chain, with the five estimators of
% Glynn, Nakayama and Tuffin (WSC 2020): exponential, convolution, corrected
% convolution, gamma and bootstrap.
%
% The chain starts in the regeneration state X0, and a cycle ends at its first
% return to X0. With T the hitting time of the target set A and tau the cycle
% length, T = S + V, where S is the geometric sum of the M cycles completed
% before the first one that reaches A and V is the time to reach A inside that
% cycle. Every estimator needs p = P(T < tau), which is small, and some cycle
% statistics under the original law. They are obtained by measure-specific
% importance sampling (Goyal et al. 1992): n*gamma cycles of crude simulation
% (CS) estimate the cycle statistics, and the other n*(1-gamma) cycles, run
% under the change of measure OPTIONS.istrans, estimate p and the law H of V.
%
%   'exp'    F(t) = 1 - exp(-t/mu), mu = E[T ^ tau]/p                (eq. 6)
%   'conv'   exponential law of S, mean eta, convolved with H        (eq. 10)
%   'corr'   Blanchet-Glynn corrected exponential law of S with H    (Estimator 3)
%   'gamma'  gamma law with the first two moments of T, E[T^2] from
%            Proposition 1                                           (Estimator 4)
%   'boot'   semi-parametric bootstrap of S + V                      (Estimator 5)
%
% The convolutions are evaluated as E[I(V <= t) G(t - V)]. The printed form of
% Estimator 3 writes G((t - V)^+) without the indicator, which is the same
% thing only for a law of S with no mass at 0; the corrected law has some.
%
% The change of measure acts on the embedded jump chain only. Holding times are
% drawn from the original total rate, so the likelihood ratio of a path is the
% product of P(x,y)/P'(x,y) over its jumps.
%
% Input:
%   TRANS  - either a function handle [Y, RATES] = TRANS(x), returning for a
%            1-by-d state x the m-by-d successor states Y and their rates (rows
%            equal to x and zero rates are ignored), or a square generator
%            matrix Q, in which case a state is its row index
%   X0     - regeneration state (1-by-d, or a row index of Q); must not be in A
%   TARGET - function handle tf = TARGET(x) returning true on A, or, with a
%            matrix Q, a vector of row indices or a logical mask over the rows
%   T      - vector of times at which the distribution is evaluated
%   OPTIONS - struct with fields
%     method     'exp', 'conv' (default), 'corr', 'gamma' or 'boot': which
%                estimate F returns. INFO carries all four analytic estimates.
%     nsamples   total number of cycles n (default 10000)
%     gamma      fraction of the n cycles run by crude simulation (default 0.5)
%     istrans    change of measure: a function handle RATES' = ISTRANS(x, Y,
%                RATES) returning the importance rates of the successors Y that
%                TRANS gave, or, with a matrix Q, an importance generator Q' of
%                the same size. Every transition with a positive rate must keep
%                a positive importance rate. Default [] (no importance
%                sampling, which suits a set that is only moderately rare).
%     nboot      bootstrap replications n' (default nsamples)
%     maxbootdraws  cap on the expected number of cycle draws of the bootstrap,
%                n'(1-p)/p (default 1e8)
%     maxsteps   jumps allowed in one cycle (default 1e7)
%     q          quantile levels for INFO.quantile and INFO.cte (default [])
%     conflevel  level of the intervals in INFO (default 0.95)
%     seed       nonnegative integer below 2^31 (default 23000)
%
% Output:
%   F    - column vector, the estimate of P(T <= t) at each entry of T
%   INFO - struct with fields mu, muci (delta-method interval), p, zeta =
%          E[T ^ tau], eta = E[S], theta and r (corrected law), shape and rate
%          (gamma law), nCS, nIS, hitsCS, hitsIS, Fexp, Fconv, Fcorr, Fgamma,
%          Fboot (only for method 'boot'), and, when OPTIONS.q is set, the
%          exponential quantile -log(1-q)*mu and conditional tail expectation
%          (1-log(1-q))*mu of eq. (7) with their intervals.
%          A field is NaN when its estimator is undefined on the sample: corr
%          needs a CS cycle that returned before reaching A, gamma a positive
%          variance estimate.
%
% RANDOM NUMBERS. All draws come from one MRG32k3a stream in L'Ecuyer's
% double-precision form, seeded from OPTIONS.seed by the same affine map as
% SIM_PRIO_TAILQUANTILE and consumed in a fixed order: CS cycles, then IS
% cycles, then the bootstrap; in a cycle each jump takes the holding time
% first and the successor second. The JAR, Python and C++ ports consume the
% same stream in the same order.
%
% Example (M/M/1, lambda = 0.5, mu = 1, A = {x >= 10}, IS swaps the rates):
%   trans = @(x) deal([x+1; x-1], [0.5; 1*(x>0)]);
%   istrans = @(x, Y, r) 1*(Y > x) + 0.5*(Y < x);
%   F = ctmc_hitting_dist(trans, 0, @(x) x >= 10, [1e3 4e3], ...
%       struct('istrans', istrans));
%
% Reference: P. W. Glynn, M. K. Nakayama, B. Tuffin, "Comparing regenerative-
% simulation-based estimators of the distribution of the hitting time to a
% rarely visited set", Proc. Winter Simulation Conference 2020, 421-432.
%
% See also CTMC_HITTING_TIME, CTMC_COSIMLA.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 5 || isempty(options)
    options = struct();
end
caller = mfilename;
opt = struct('method', 'conv', 'nsamples', 10000, 'gamma', 0.5, 'istrans', [], ...
    'nboot', [], 'maxbootdraws', 1e8, 'maxsteps', 1e7, 'q', [], ...
    'conflevel', 0.95, 'seed', 23000);
fn = fieldnames(options);
for i = 1:numel(fn)
    name = lower(fn{i});
    if ~isfield(opt, name)
        line_error('LINE:input:Option', caller, 'Unknown option ''%s''.', fn{i});
    end
    opt.(name) = options.(fn{i});
end
if isempty(opt.nboot), opt.nboot = opt.nsamples; end
method = lower(char(opt.method));
if ~any(strcmp(method, {'exp', 'conv', 'corr', 'gamma', 'boot'}))
    line_error('LINE:input:Option', caller, 'options.method must be one of exp, conv, corr, gamma, boot.');
end
isInt = @(v) isscalar(v) && isnumeric(v) && isfinite(v) && v == floor(v);
if ~isInt(opt.nsamples) || opt.nsamples < 4
    line_error('LINE:input:Option', caller, 'options.nsamples must be an integer >= 4.');
end
if ~isscalar(opt.gamma) || ~(opt.gamma > 0 && opt.gamma < 1)
    line_error('LINE:input:Option', caller, 'options.gamma must lie in (0,1).');
end
nCS = floor(opt.gamma * opt.nsamples + 0.5);
nIS = opt.nsamples - nCS;
if nCS < 2 || nIS < 2
    line_error('LINE:input:Option', caller, 'options.gamma leaves fewer than 2 cycles to crude or importance sampling.');
end
if ~isInt(opt.nboot) || opt.nboot < 1
    line_error('LINE:input:Option', caller, 'options.nboot must be a positive integer.');
end
if ~isscalar(opt.maxsteps) || ~(opt.maxsteps >= 1)
    line_error('LINE:input:Option', caller, 'options.maxsteps must be a positive number.');
end
if ~isscalar(opt.maxbootdraws) || ~(opt.maxbootdraws >= 1)
    line_error('LINE:input:Option', caller, 'options.maxbootdraws must be a positive number.');
end
if ~isscalar(opt.conflevel) || ~(opt.conflevel > 0 && opt.conflevel < 1)
    line_error('LINE:input:Option', caller, 'options.conflevel must lie in (0,1).');
end
if ~isInt(opt.seed) || opt.seed < 0 || opt.seed >= 2^31
    line_error('LINE:input:Option', caller, 'options.seed must be an integer in [0, 2^31).');
end
qlev = opt.q(:);
if any(~(qlev > 0 & qlev < 1))
    line_error('LINE:input:Option', caller, 'options.q must lie in (0,1).');
end
if isempty(t) || ~isnumeric(t) || any(~isfinite(t(:))) || any(t(:) < 0)
    line_error('LINE:input:Argument', caller, 'T must be a non-empty vector of finite nonnegative times.');
end
t = t(:);

%% successor and target functions
ismatrixmode = isnumeric(trans);
if ismatrixmode
    Q = trans;
    n = size(Q, 1);
    if ~ismatrix(Q) || size(Q, 2) ~= n || n < 2
        line_error('LINE:input:Argument', caller, 'A generator TRANS must be a square matrix of order >= 2.');
    end
    if ~isInt(x0) || x0 < 1 || x0 > n
        line_error('LINE:input:Argument', caller, 'X0 must be a row index of the generator.');
    end
    if isa(target, 'function_handle')
        isA = false(n, 1);
        for i = 1:n, isA(i) = logical(target(i)); end
    elseif islogical(target)
        if numel(target) ~= n
            line_error('LINE:input:Argument', caller, 'A logical TARGET must have one entry per state.');
        end
        isA = target(:);
    else
        tv = target(:);
        if isempty(tv) || any(tv < 1) || any(tv > n) || any(tv ~= round(tv))
            line_error('LINE:input:Argument', caller, 'TARGET must be a non-empty set of row indices of the generator.');
        end
        isA = false(n, 1); isA(tv) = true;
    end
    succ = cell(n, 1); srate = cell(n, 1);
    for i = 1:n
        row = full(Q(i, :)); row(i) = 0;
        if any(row < 0) || any(~isfinite(row))
            line_error('LINE:input:Argument', caller, 'The off-diagonal rates of the generator must be finite and nonnegative.');
        end
        succ{i} = find(row > 0)';
        srate{i} = row(succ{i})';
    end
    stepfun = @(x) deal(succ{x}, srate{x});
    targetfun = @(x) isA(x);
    if ~isempty(opt.istrans)
        Qis = opt.istrans;
        if ~isnumeric(Qis) || ~isequal(size(Qis), [n n])
            line_error('LINE:input:Option', caller, 'With a generator TRANS, options.istrans must be a generator of the same size.');
        end
        isrfun = @(x, Y, r) full(Qis(x, Y))';
    else
        isrfun = [];
    end
else
    if ~isa(trans, 'function_handle')
        line_error('LINE:input:Argument', caller, 'TRANS must be a function handle or a generator matrix.');
    end
    if ~isa(target, 'function_handle')
        line_error('LINE:input:Argument', caller, 'With a function TRANS, TARGET must be a function handle.');
    end
    if isempty(x0) || ~isnumeric(x0) || ~isrow(x0)
        line_error('LINE:input:Argument', caller, 'X0 must be a 1-by-d state.');
    end
    stepfun = @(x) hit_step(trans, x, caller);
    targetfun = @(x) logical(target(x));
    if ~isempty(opt.istrans)
        if ~isa(opt.istrans, 'function_handle')
            line_error('LINE:input:Option', caller, 'With a function TRANS, options.istrans must be a function handle.');
        end
        isrfun = opt.istrans;
    else
        isrfun = [];
    end
end
if targetfun(x0)
    line_error('LINE:input:Argument', caller, 'The regeneration state X0 lies in the target set.');
end

%% cycles
rng = hit_mrg_seed(opt.seed);
aCS = zeros(nCS, 1); hitCS = false(nCS, 1);
for i = 1:nCS
    [aCS(i), hitCS(i), ~, rng] = hit_cycle(stepfun, targetfun, [], x0, ismatrixmode, opt.maxsteps, rng, caller);
end
aIS = zeros(nIS, 1); hitIS = false(nIS, 1); LIS = ones(nIS, 1);
for i = 1:nIS
    [aIS(i), hitIS(i), LIS(i), rng] = hit_cycle(stepfun, targetfun, isrfun, x0, ismatrixmode, opt.maxsteps, rng, caller);
end

%% moment estimators
wIS = LIS .* hitIS;                 % I(T' < tau') L'
p = sum(wIS) / nIS;
if ~(p > 0)
    line_error('LINE:numerical:NoSample', caller, ...
        'No importance-sampled cycle reached the target set; increase options.nsamples or supply options.istrans.');
end
zeta = sum(aCS) / nCS;
mu = zeta / p;
ret = ~hitCS;                       % CS cycles with tau < T
s1 = sum(aCS .* ret) / nCS;         % E[tau I(tau < T)]
s2 = sum(aCS.^2 .* ret) / nCS;
s3 = sum(aCS.^3 .* ret) / nCS;
eta = s1 / p;

% delta-method interval for mu (independent CS and IS samples)
z = sim_norminv(1 - (1 - opt.conflevel) / 2);
varzeta = hit_var(aCS) / nCS;
varp = hit_var(wIS) / nIS;
semu = sqrt(varzeta / p^2 + zeta^2 * varp / p^4);
muci = [mu - z * semu, mu + z * semu];

% law of V: atoms aIS(j) of weight wIS(j)/sum(wIS) over the hitting IS cycles
vidx = find(hitIS);
vval = aIS(vidx);
vw = wIS(vidx) / sum(wIS(vidx));

nt = numel(t);
Fexp = 1 - exp(-t / mu);

Fconv = zeros(nt, 1);
for k = 1:nt
    x = t(k) - vval;
    in = x >= 0;
    if eta > 0
        g = 1 - exp(-x(in) / eta);
    else
        g = ones(nnz(in), 1);       % S = 0 almost surely
    end
    Fconv(k) = sum(vw(in) .* g);
end

theta = NaN; r = NaN;
Fcorr = NaN(nt, 1);
if p < 1 && s1 > 0
    m1 = s1 / (1 - p); m2 = s2 / (1 - p); m3 = s3 / (1 - p);
    chi1 = 1 / m1;
    chi2 = (2 * m1^2 - m2) / (2 * m1^3);
    chi3 = (3 * m2^2 - 6 * m2 * m1^2 + 6 * m1^4 - m1 * m3) / (6 * m1^5);
    del1 = (2 * m1^2 - m2) / (2 * m1^2);
    del2 = (12 * m1^4 - 12 * m2 * m1^2 + 15 * m2^2 - 8 * m3 * m1) / (24 * m1^4);
    theta = chi1 * p + chi2 * p^2 + chi3 * p^3;
    r = del1 * p + del2 * p^2;
    for k = 1:nt
        x = t(k) - vval;
        in = x >= 0;
        g = 1 - (1 - p) * exp(-theta * x(in) + r);
        Fcorr(k) = sum(vw(in) .* g);
    end
end

ET2 = (sum(aCS.^2) / nCS + 2 * s1 * mu) / p;    % Proposition 1
sigma2 = ET2 - mu^2;
if sigma2 > 0
    shape = mu^2 / sigma2;
    rate = mu / sigma2;
    Fgamma = gammainc(rate * t, shape);
else
    shape = NaN; rate = NaN;
    Fgamma = NaN(nt, 1);
end

Fboot = [];
if strcmp(method, 'boot')
    if p >= 1
        line_error('LINE:numerical:Infeasible', caller, ...
            'The estimate of p is %g >= 1, so the geometric number of cycles of the bootstrap is undefined.', p);
    end
    nb = opt.nboot;
    if nb * (1 - p) / p > opt.maxbootdraws
        line_error('LINE:input:Option', caller, ...
            'The bootstrap would draw about %g cycles (p = %g); use another method or raise options.maxbootdraws.', nb * (1 - p) / p, p);
    end
    kval = aCS(ret);
    nK = numel(kval);
    if nK == 0
        line_error('LINE:numerical:NoSample', caller, ...
            'No crude cycle returned before reaching the target set, so the bootstrap has no cycle length to resample.');
    end
    lq = log(1 - p);
    Tb = zeros(nb, 1);
    for l = 1:nb
        [u, rng] = hit_mrg_next(rng);
        M = floor(log(u) / lq);
        S = 0;
        for j = 1:M
            [u, rng] = hit_mrg_next(rng);
            S = S + kval(floor(u * nK) + 1);
        end
        [u, rng] = hit_mrg_next(rng);
        Tb(l) = S + vval(hit_pick(vw, u));
    end
    Fboot = zeros(nt, 1);
    for k = 1:nt
        Fboot(k) = sum(Tb <= t(k)) / nb;
    end
end

switch method
    case 'exp',   F = Fexp;
    case 'conv',  F = Fconv;
    case 'corr',  F = Fcorr;
    case 'gamma', F = Fgamma;
    case 'boot',  F = Fboot;
end

info = struct();
info.method = method;
info.mu = mu;
info.muci = muci;
info.p = p;
info.zeta = zeta;
info.eta = eta;
info.theta = theta;
info.r = r;
info.shape = shape;
info.rate = rate;
info.nCS = nCS;
info.nIS = nIS;
info.hitsCS = nnz(hitCS);
info.hitsIS = nnz(hitIS);
info.Fexp = Fexp;
info.Fconv = Fconv;
info.Fcorr = Fcorr;
info.Fgamma = Fgamma;
info.Fboot = Fboot;
if ~isempty(qlev)
    c = -log(1 - qlev);
    info.q = qlev;
    info.quantile = c * mu;
    info.quantileci = c * muci;
    info.cte = (1 + c) * mu;
    info.cteci = (1 + c) * muci;
end
end

function [a, hit, L, rng] = hit_cycle(stepfun, targetfun, isrfun, x0, ismatrixmode, maxsteps, rng, caller)
% One regenerative cycle from X0: returns T ^ tau, I(T < tau) and the
% likelihood ratio of the path (1 without a change of measure).
x = x0;
a = 0; L = 1; hit = false;
nsteps = 0;
while true
    [Y, rt] = stepfun(x);
    q = sum(rt);
    if ~(q > 0)
        line_error('LINE:input:Argument', caller, ...
            'The chain reached an absorbing state outside the target set, so the cycle never ends.');
    end
    [u, rng] = hit_mrg_next(rng);
    a = a - log(u) / q;
    if isempty(isrfun)
        [u, rng] = hit_mrg_next(rng);
        j = hit_pick(rt, u);
    else
        ri = isrfun(x, Y, rt);
        ri = ri(:);
        if numel(ri) ~= numel(rt) || any(~isfinite(ri)) || any(ri < 0)
            line_error('LINE:input:Option', caller, ...
                'options.istrans must return one finite nonnegative rate per successor.');
        end
        if any(rt > 0 & ri <= 0)
            line_error('LINE:input:Option', caller, ...
                'The change of measure gives zero rate to a transition the chain can take.');
        end
        qi = sum(ri);
        [u, rng] = hit_mrg_next(rng);
        j = hit_pick(ri, u);
        L = L * (rt(j) / q) / (ri(j) / qi);
    end
    if ismatrixmode
        x = Y(j);
    else
        x = Y(j, :);
    end
    if targetfun(x)
        hit = true;
        return
    end
    if isequal(x, x0)
        return
    end
    nsteps = nsteps + 1;
    if nsteps >= maxsteps
        line_error('LINE:numerical:MaxIter', caller, ...
            'A cycle took more than options.maxsteps = %g jumps.', maxsteps);
    end
end
end

function [Y, rt] = hit_step(trans, x, caller)
% Successors of X with positive rate, self-loops removed.
[Y, rt] = trans(x);
rt = rt(:);
if size(Y, 1) ~= numel(rt)
    line_error('LINE:input:Argument', caller, 'TRANS must return one rate per successor row.');
end
if any(~isfinite(rt)) || any(rt < 0)
    line_error('LINE:input:Argument', caller, 'TRANS must return finite nonnegative rates.');
end
keep = rt > 0;
for j = 1:numel(rt)
    if keep(j) && isequal(Y(j, :), x)
        keep(j) = false;
    end
end
Y = Y(keep, :);
rt = rt(keep);
end

function j = hit_pick(w, u)
% Index drawn from the weights W by the uniform U, by a left-to-right scan.
target = u * sum(w);
acc = 0;
j = 0;
for k = 1:numel(w)
    if w(k) > 0
        acc = acc + w(k);
        j = k;
        if target < acc
            return
        end
    end
end
end

function v = hit_var(x)
n = numel(x);
m = sum(x) / n;
v = sum((x - m).^2) / (n - 1);
end

function s = hit_mrg_seed(seed)
% Six MRG32k3a seeds from one integer by a fixed affine map, exact in doubles
% (the map of SIM_PRIO_TAILQUANTILE).
m1 = 4294967087; m2 = 4294944443;
A = [1, 65539, 69069, 1, 65539, 69069];
B = [12345, 54321, 98765, 13579, 24680, 11111];
s = zeros(1, 6);
for i = 1:6
    if i <= 3, m = m1; else, m = m2; end
    s(i) = 1 + mod(seed * A(i) + B(i), m - 1);
end
end

function [u, s] = hit_mrg_next(s)
% L'Ecuyer's MRG32k3a in its double-precision form (SSJ's nextValue).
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
