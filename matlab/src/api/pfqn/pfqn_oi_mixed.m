function [W, H, S, stable, tau, method] = pfqn_oi_mixed(lambda, N, mu, options, admissible)
% [W, H, S, STABLE, TAU, METHOD] = PFQN_OI_MIXED(LAMBDA, N, MU, OPTIONS, ADMISSIBLE)
%
% Closed-lattice station tables of an order-independent (OI) station visited
% by CLOSED and OPEN classes, with the open classes summed out exactly. Class r
% is closed when N(r) is finite and open when N(r) = Inf. For each closed
% count vector c (0 <= c <= N on the closed classes) the routine returns
%
%   W(c)   = sum_o Phi(c, o) * prod_r lambda_r^{n_r},
%   H_r(c) = sum_o n_r Phi(c, o) * prod_r lambda_r^{n_r},
%   S_r(c) = sum_o Xi_r(c, o) * prod_r lambda_r^{n_r},
%
% where o runs over ALL open count vectors, n = (c, o), Phi is the OI balance
% function (PFQN_NCOI) and Xi_r its in-service weight (PFQN_OI_INSVC). LAMBDA is
% the visit ratio v_r of a closed class (the v-weighted balance of the closed
% analyzer) and the offered traffic lambda_r * V_ir of an open class. W is the
% station's factor in the closed-chain convolution of a MIXED product-form
% network (OI queues are quasi-reversible, Berezner, Kriel, Krzesinski 1995);
% H and S give the per-class mean and in-service weights for that convolution.
% With no closed class the lattice is the single point c = 0 and
% E[n_r] = H_r/W, E[sir_r] = S_r/W are the open station's means (PFQN_OI_OPEN).
%
% SATURATION RECURSION. The open sums are infinite. With tau_r the per-class
% cutoffs of the OPEN classes, mu(c, o) = mu(c, min(o, tau)) for every closed
% c <= N, the open coordinates collapse into macrostates (m_r = tau_r stands
% for every o_r >= tau_r) while the closed coordinates stay exact (they never
% saturate inside the box). Summing the balance recursion over a macrostate,
% with den(m) = mu(m) - sum_{r open, m_r = tau_r} lambda_r,
%
%   G(m)   den(m) = sum_{r: m_r>0} lambda_r G(m - e_r)
%   H_j(m) den(m) = sum_{r: m_r>0} lambda_r H_j(m - e_r)
%                   + lambda_j 1{m_j>0} (1{j open, m_j = tau_j} G(m) + G(m - e_j))
%   S_j(m) den(m) = sum_{r: m_r>0} lambda_r S_j(m - e_r)
%                   + lambda_j 1{m_j>0} 1{mu(m) > mu(m - e_j)} G(m - e_j)
%
% and W, H, S are the sums of G, H, S over the open macrostates at each c. A
% reachable macrostate with den(m) <= 0 makes its open series diverge: the
% station is unstable (STABLE = false). With every cutoff 1 and no closed class
% this is the Bonald-Comte-Mathieu (2017) class-subset recursion.
%
% NON-SATURATING RATES. When the open coordinates do not saturate within
% OPTIONS.taumax, the rate is frozen at a uniform open cutoff T and T is doubled
% until the tables move by less than OPTIONS.tol (relative); METHOD is then
% 'oi.trunc', and the run fails by name past OPTIONS.maxstates macrostates.
%
% ADMISSIBLE SET. With ADMISSIBLE given, the station only holds count vectors n
% with ADMISSIBLE(n) true, and an arrival that would leave the set is lost. The
% stationary law is the unrestricted OI law renormalized over the set (Berezner,
% Kriel, Krzesinski 1995, Sec. 6; Berezner, Krzesinski 1996), which holds when
% the set contains 0 and is closed under removing a job (n admissible implies
% n - e_r admissible for every r with n_r > 0); a mask that is not is refused by
% name. The recursion above then runs over the admissible macrostates only. The
% cutoff search treats the mask as part of the rate and then probes it
% OPTIONS.taumax beyond each saturated coordinate, growing the cutoffs until the
% mask is constant on each macrostate; a mask that does not saturate within
% OPTIONS.taumax is frozen with the rate in the 'oi.trunc' branch. Example: the FCFM non-bipartite
% matching model (Comte 2022) is the open station with
% mu(n) = lambda(N(supp n)) and ADMISSIBLE(n) true when supp n is an independent
% set of the compatibility graph. A loss station is NOT quasi-reversible, so the
% tables with a mask describe the station in isolation only.
%
% Parameters:
%   lambda  - (1 x R) closed visit ratios / open offered traffic (>= 0).
%   N       - (1 x R) closed populations, Inf for an open class.
%   mu      - function handle mu(n) on the per-class count vector (1 x R).
%   options - struct; fields tol (1e-8), taumax (64), maxstates (2e6). A solver
%             options struct may be passed as is.
%   admissible - optional function handle ADMISSIBLE(n) on the per-class count
%             vector (1 x R) returning true for an admissible state; [] or
%             omitted for no restriction.
%
% Returns:
%   W      - (prod(Nc+1) x 1) column-major table over the closed lattice, Nc the
%            closed populations (closed classes in their original order).
%   H, S   - (prod(Nc+1) x R) per-class mean and in-service weight tables.
%   stable - false when some reachable macrostate has den(m) <= 0.
%   tau    - (1 x R) open cutoffs used (0 for closed and idle classes).
%   method - 'oi' (exact) or 'oi.trunc'.
%
% See also PFQN_OI_OPEN, PFQN_NCOI, PFQN_OI_INSVC.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 4 || isempty(options)
    options = struct();
end
if nargin < 5
    admissible = [];
end
if ~isempty(admissible) && ~isa(admissible, 'function_handle')
    line_error(mfilename, 'admissible must be a function handle admissible(n) on the per-class count vector.');
end
tol = oi_opt(options, 'tol', 1e-8);
taumax = oi_opt(options, 'taumax', 64);
maxstates = oi_opt(options, 'maxstates', 2e6);
if ~isa(mu, 'function_handle')
    line_error(mfilename, 'mu must be a function handle mu(n) on the per-class count vector.');
end
lambda = lambda(:)';
N = N(:)';
R = numel(lambda);
if numel(N) ~= R
    line_error(mfilename, 'lambda and N must have the same number of classes.');
end
if any(~isfinite(lambda)) || any(lambda < 0)
    line_error(mfilename, 'lambda must be finite and nonnegative.');
end
isOpen = isinf(N);
Nc = N;
Nc(isOpen) = 0;
Nc = round(Nc);
closedIdx = find(~isOpen);
dimsC = Nc(closedIdx) + 1;
ncl = prod(dimsC);          % closed lattice size (1 when there is no closed class)

% classes that ever hold a job: closed with N>0 and lambda>0, open with lambda>0
act = find(lambda > 0 & (isOpen | Nc > 0));
W = zeros(ncl, 1);
H = zeros(ncl, R);
S = zeros(ncl, R);
tau = zeros(1, R);
method = 'oi';
stable = true;
if isempty(act)
    W(1) = 1;       % only the empty station is reachable
    return
end
lamA = lambda(act);
openA = isOpen(act);
capA = Nc(act);                         % closed box extent (ignored for open)
muA = @(na) oi_rate_san(mu, na, act, R);
if isempty(admissible)
    admA = [];
    fCut = muA;
else
    admA = @(na) oi_adm(admissible, na, act, R);
    if ~admA(zeros(1, numel(act)))
        line_error(mfilename, 'the admissible set must contain the empty state.');
    end
    fCut = @(na) oi_rate_masked(muA, admA, na);   % -1 marks an inadmissible state
end

[tauA, bounded] = oi_cutoffs(fCut, openA, capA, taumax, maxstates);
% The cutoff search compares neighbours inside the current box only, which a
% joint constraint such as sum(n) <= K passes long before it binds: verify the
% mask far beyond each saturated coordinate and grow the cutoffs until it holds.
while bounded && ~isempty(admA)
    bad = oi_mask_check(admA, tauA, openA, capA, taumax);
    if isempty(bad)
        break
    end
    grow = openA & bad > tauA;
    tauA(grow) = tauA(grow) + 1;
    boxT = tauA + 1;
    boxT(~openA) = capA(~openA) + 1;
    if any(tauA(openA) > taumax) || prod(boxT) > maxstates
        tauA(grow) = tauA(grow) - 1;
        bounded = false;
        break
    end
    [tauA, bounded] = oi_cutoffs(fCut, openA, capA, taumax, maxstates, tauA);
end
if ~bounded
    method = 'oi.trunc';
    T = max(max(tauA(openA)), 2);
    prevW = [];
    while true
        tauT = tauA;
        tauT(openA) = T;
        dimsT = tauT + 1;
        dimsT(~openA) = capA(~openA) + 1;
        if prod(dimsT) > maxstates
            line_error(mfilename, sprintf(['the order-independent rate does not saturate in the open ' ...
                'classes and the truncated macrostate box (cutoff %d) exceeds maxstates = %g before ' ...
                'the tables settled to tol = %g; give the station a saturating rate.'], T, maxstates, tol));
        end
        muT = @(na) muA(oi_freeze(na, tauT, openA));
        if isempty(admA)
            admT = [];
        else
            admT = @(na) admA(oi_freeze(na, tauT, openA));
        end
        [Ga, Ha, Sa, stable] = oi_macro(lamA, muT, tauT, openA, capA, admT);
        if stable
            [Wn, Hn, Sn] = oi_marginalize(Ga, Ha, Sa, tauT, openA, capA, act, closedIdx, dimsC, R);
            if ~isempty(prevW) && max(abs(Wn - prevW) ./ max(abs(Wn), 1e-300)) < tol ...
                    && max(max(abs(Hn - prevH) ./ max(abs(Hn), 1e-300))) < tol
                W = Wn; H = Hn; S = Sn;
                break
            end
            prevW = Wn; prevH = Hn;
        end
        T = 2 * T;
    end
    tauA = tauT;
else
    [Ga, Ha, Sa, stable] = oi_macro(lamA, muA, tauA, openA, capA, admA);
    if stable
        [W, H, S] = oi_marginalize(Ga, Ha, Sa, tauA, openA, capA, act, closedIdx, dimsC, R);
    end
end
if ~stable
    W(:) = Inf;
    H(:) = Inf;
    S(:) = Inf;
end
tau(act(openA)) = tauA(openA);
end

% =========================================================================

function v = oi_opt(options, name, default)
v = default;
if isstruct(options) && isfield(options, name) && ~isempty(options.(name))
    v = options.(name);
end
end

function v = oi_rate_san(mu, na, act, R)
n = zeros(1, R);
n(act) = na;
v = double(mu(n));
if ~isfinite(v) || v < 0
    v = 0;
end
end

function b = oi_adm(admissible, na, act, R)
n = zeros(1, R);
n(act) = na;
b = logical(admissible(n));
if ~isscalar(b)
    line_error('pfqn_oi_mixed', 'admissible(n) must return a logical scalar.');
end
end

function v = oi_rate_masked(muA, admA, na)
if admA(na)
    v = muA(na);
else
    v = -1;
end
end

function n = oi_freeze(n, tau, openA)
n(openA) = min(n(openA), tau(openA));
end

function [tau, bounded] = oi_cutoffs(fAt, openA, capA, taumax, maxstates, tau0)
% Smallest open cutoffs tau (>= TAU0 when given) with f(m + e_r) == f(m)
% whenever m_r = tau_r, over the box (open: 0..tau, closed: 0..cap). Closed
% classes are never searched.
K = numel(openA);
tolr = 1e-9;
tau = zeros(1, K);
tau(openA) = 1;
if nargin >= 6
    tau(openA) = max(tau(openA), tau0(openA));
end
bounded = true;
boxOf = @(t) [t(openA) + 1, capA(~openA) + 1];
changed = any(openA);
while changed
    changed = false;
    for r = find(openA)
        lim = tau + 1;
        lim(~openA) = capA(~openA) + 1;
        lim(r) = 1;
        total = prod(lim);
        sat = true;
        for li = 0:(total - 1)
            m = zeros(1, K);
            rem = li;
            for j = 1:K
                if j == r
                    m(j) = tau(r);
                else
                    m(j) = mod(rem, lim(j));
                    rem = floor(rem / lim(j));
                end
            end
            mp = m;
            mp(r) = mp(r) + 1;
            a = fAt(m); b = fAt(mp);
            if abs(b - a) > tolr * max(1, abs(a))
                sat = false;
                break
            end
        end
        if ~sat
            tau(r) = tau(r) + 1;
            changed = true;
            if tau(r) > taumax || prod(boxOf(tau)) > maxstates
                bounded = false;
                tau(r) = tau(r) - 1;
                return
            end
        end
    end
end
end

function bad = oi_mask_check(admA, tau, openA, capA, far)
% First count vector n with admA(n) false although admA(min(n, tau)) is true,
% probing each admissible macrostate m with every nonempty subset of its
% saturated open coordinates pushed FAR further out ([] when none). For a set
% closed under removing a job, admissibility at the far point covers every
% state in between.
K = numel(openA);
dims = tau + 1;
dims(~openA) = capA(~openA) + 1;
bad = [];
for li = 0:(prod(dims) - 1)
    m = zeros(1, K);
    rem = li;
    for j = 1:K
        m(j) = mod(rem, dims(j));
        rem = floor(rem / dims(j));
    end
    satIdx = find(openA & m == tau);
    if isempty(satIdx) || ~admA(m)
        continue
    end
    for sbits = 1:(2^numel(satIdx) - 1)
        pick = satIdx(bitget(sbits, 1:numel(satIdx)) > 0);
        n = m;
        n(pick) = n(pick) + far;
        if ~admA(n)
            bad = n;
            return
        end
    end
end
end

function [G, H, S, stable] = oi_macro(lam, mu, tau, openA, capA, adm)
% The saturation recursion over the box (open: 0..tau, closed: 0..cap),
% restricted to the macrostates with adm(m) true when ADM is a function handle.
R = numel(lam);
dims = tau + 1;
dims(~openA) = capA(~openA) + 1;
ngrid = prod(dims);
strides = [1, cumprod(dims(1:end-1))];
lin0 = (0:ngrid-1)';
counts = zeros(ngrid, R);
for r = 1:R
    counts(:, r) = mod(floor(lin0 / strides(r)), dims(r));
end
[~, ord] = sort(sum(counts, 2));
G = zeros(ngrid, 1);
H = zeros(ngrid, R);
S = zeros(ngrid, R);
muv = zeros(ngrid, 1);
masked = ~isempty(adm);
admv = true(ngrid, 1);
stable = true;
G(1) = 1;
for kk = 2:ngrid
    k = ord(kk);
    m = counts(k, :);
    pos = find(m > 0);
    if masked
        admv(k) = adm(m);
        if ~admv(k)
            continue    % outside the admissible set: weightless
        end
        if ~all(admv(k - strides(pos)))
            line_error('pfqn_oi_mixed', sprintf(['the admissible set is not closed under removing a job: ' ...
                'macrostate [%s] is admissible but one of its predecessors is not.'], num2str(m)));
        end
    end
    muv(k) = mu(m);
    satm = false(1, R);
    satm(pos) = openA(pos) & (m(pos) == tau(pos));
    den = muv(k) - sum(lam(satm));
    numG = 0;
    for r = pos
        numG = numG + lam(r) * G(k - strides(r));
    end
    if numG <= 0
        continue        % unreachable macrostate (all predecessors weightless)
    end
    if den <= 0 || ~isfinite(den)
        if any(satm)
            stable = false;   % an open series diverges
            return
        end
        continue              % zero rate at a finite closed state: weightless
    end
    G(k) = numG / den;
    for j = 1:R
        hj = 0;
        sj = 0;
        for r = pos
            hj = hj + lam(r) * H(k - strides(r), j);
            sj = sj + lam(r) * S(k - strides(r), j);
        end
        if m(j) > 0
            kj = k - strides(j);
            hj = hj + lam(j) * (satm(j) * G(k) + G(kj));
            if muv(k) - muv(kj) > 1e-12 * max(1, abs(muv(k)))
                sj = sj + lam(j) * G(kj);
            end
        end
        H(k, j) = hj / den;
        S(k, j) = sj / den;
    end
end
end

function [W, Hout, Sout] = oi_marginalize(G, H, S, tau, openA, capA, act, closedIdx, dimsC, R)
% Sum the macro tables over the open coordinates, indexed by the closed counts
% in the closed-lattice order of the caller (all closed classes, active or not).
Ra = numel(tau);
dims = tau + 1;
dims(~openA) = capA(~openA) + 1;
ngrid = prod(dims);
ncl = prod(dimsC);
stridesC = [1, cumprod(dimsC(1:end-1))];
W = zeros(ncl, 1);
Hout = zeros(ncl, R);
Sout = zeros(ncl, R);
% position of each active closed class in closedIdx
posC = zeros(1, Ra);
for a = 1:Ra
    if ~openA(a)
        posC(a) = find(closedIdx == act(a));
    end
end
for k = 1:ngrid
    if G(k) == 0 && ~any(H(k, :)) && ~any(S(k, :))
        continue
    end
    li = k - 1;
    lc = 1;
    for a = 1:Ra
        ma = mod(li, dims(a));
        li = floor(li / dims(a));
        if ~openA(a)
            lc = lc + ma * stridesC(posC(a));
        end
    end
    W(lc) = W(lc) + G(k);
    Hout(lc, act) = Hout(lc, act) + H(k, :);
    Sout(lc, act) = Sout(lc, act) + S(k, :);
end
end
