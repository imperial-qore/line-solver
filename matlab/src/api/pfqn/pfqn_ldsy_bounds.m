%{
%{
 % @file pfqn_ldsy_bounds.m
 % @brief Shanthikumar-Yao (1988) throughput bounds for single-class closed
 %        networks with arbitrary queue-dependent service rates.
%}
%}

function [Xlo,Xhi,info] = pfqn_ldsy_bounds(L,N,Z,mu)
%{
%{
 % @brief Shanthikumar and Yao, "Throughput Bounds for Closed Queueing
 %        Networks with Queue-Dependent Service Rates", Perform. Eval. 9
 %        (1988) 69-78. Station i at population n has demand L(i)/mu(i,n).
 %        A station whose scaling is mu(i,1)*n for every n <= N is an infinite
 %        server on the reachable range and is moved into Z exactly. Then:
 %          Thm 3.1, both sides: the fixed-rate networks at the per-station
 %            minimum and maximum rate over n = 1..N, solved exactly by MVA.
 %          Thm 3.2, lower, when every rate function is nondecreasing: the
 %            maximum-rate network with N-|a| jobs, a_i = n_i - 1, n_i the
 %            first population at which station i reaches its maximum rate.
 %          Thm 3.3, both sides (closed form): mu*_i = max_n N mu_i(n)/n
 %            (upper) and min_n N mu_i(n)/n (lower), X <= or >=
 %            1/(sum_i L_i/mu*_i + Z/N).
 %          Thm 4.2, lower, at a c-server station (mu = mu1*min(n,c),
 %            1 < c < N): a single server of rate c*mu1 plus an infinite
 %            server of rate c*mu1/(c-1); every other load-dependent station
 %            is first set to its minimum rate (the Thm 3.1 step), so the
 %            replaced network is made of nondecreasing rate functions.
 %          Sec. 4.2, upper: each load-dependent station becomes K single
 %            servers of rate max_n (n+K-1) mu(n)/n; the balanced-load upper
 %            bound of the result, capped by its bottleneck, is minimized over
 %            the common K by the paper's stop-when-it-stops-improving scan.
 %            The delay is dropped there, which can only raise the throughput.
 %        Xlo is the largest applicable lower bound, Xhi the smallest upper.
 % @fn pfqn_ldsy_bounds(L, N, Z, mu)
 % @param L Base demands (M x 1).
 % @param N Population (scalar, >= 1).
 % @param Z Total think time of the infinite-server stations (default 0).
 % @param mu Rate scaling (M x Nmu), the pfqn_mvald convention; columns beyond
 %        Nmu repeat the last one (limited load dependence). Default ones.
 % @return Xlo Lower throughput bound.
 % @return Xhi Upper throughput bound.
 % @return info Struct with each bound (NaN when inapplicable): thm31_lo,
 %         thm31_hi, thm32_lo, thm33_lo, thm33_hi, thm42_lo, sec42_bjb (the
 %         uncapped balanced-load bound UB(Kopt) the paper reports), sec42_hi
 %         and Kopt.
%}
%}
if nargin < 3 || isempty(Z), Z = 0; end
L = L(:);
M = numel(L);
Z = sum(Z(:));
if N < 1
    line_error('LINE:input:Invalid', mfilename, 'pfqn_ldsy_bounds needs N >= 1.');
end
if nargin < 4 || isempty(mu)
    mu = ones(M, N);
end
if size(mu,1) ~= M
    line_error('LINE:input:Invalid', mfilename, 'pfqn_ldsy_bounds: mu must have one row per station.');
end
if size(mu,2) < N
    mu = [mu, repmat(mu(:,end), 1, N - size(mu,2))];
end
mu = mu(:,1:N);
if any(~isfinite(mu(:))) || any(mu(:) <= 0)
    line_error('LINE:input:Invalid', mfilename, 'pfqn_ldsy_bounds: rate scalings must be finite and positive.');
end
tol = 1e-12;
keep = L > 0;
L = L(keep);
mu = mu(keep,:);
nvec = 1:N;
% Exact reduction: an infinite server on 1..N is a delay.
lin = mu(:,1) * nvec;
isinfst = all(abs(mu - lin) <= tol * lin, 2);
Z = Z + sum(L(isinfst) ./ mu(isinfst,1));
L = L(~isinfst);
mu = mu(~isinfst,:);
info = struct('thm31_lo',NaN,'thm31_hi',NaN,'thm32_lo',NaN,'thm33_lo',NaN, ...
    'thm33_hi',NaN,'thm42_lo',NaN,'sec42_bjb',NaN,'sec42_hi',NaN,'Kopt',NaN);
if isempty(L)
    if Z <= 0
        line_error('LINE:input:Invalid', mfilename, 'pfqn_ldsy_bounds needs a station with positive demand or a positive think time.');
    end
    X = N / Z;
    info.thm31_lo = X; info.thm31_hi = X; info.thm33_lo = X; info.thm33_hi = X;
    Xlo = X; Xhi = X;
    return
end
Ms = numel(L);
muL = min(mu, [], 2);
muU = max(mu, [], 2);
isld = (muU - muL) > tol * muU;

% Theorem 3.1
info.thm31_lo = ldsy_mva_x(L ./ muL, N, Z);
info.thm31_hi = ldsy_mva_x(L ./ muU, N, Z);
lows = info.thm31_lo;
highs = info.thm31_hi;

% Theorem 3.2 (nondecreasing rates)
nondecr = (N == 1) || all(all(diff(mu, 1, 2) >= -tol * mu(:,2:end)));
if nondecr
    a = zeros(Ms,1);
    for i = 1:Ms
        a(i) = find(mu(i,:) >= muU(i) * (1 - tol), 1, 'first') - 1;
    end
    A = sum(a);
    if A < N
        info.thm32_lo = ldsy_mva_x(L ./ muU, N - A, Z);
        lows(end+1) = info.thm32_lo;
    end
end

% Theorem 3.3 (closed form)
ratio = N * mu ./ repmat(nvec, Ms, 1);
info.thm33_hi = 1 / (sum(L ./ max(ratio, [], 2)) + Z/N);
info.thm33_lo = 1 / (sum(L ./ min(ratio, [], 2)) + Z/N);
lows(end+1) = info.thm33_lo;
highs(end+1) = info.thm33_hi;

% Theorem 4.2 (c-server stations)
shape = mu ./ repmat(mu(:,1), 1, N);
isms = false(Ms,1);
cvec = zeros(Ms,1);
for i = 1:Ms
    c = round(shape(i,end));
    cap = min(nvec, c);
    if c > 1 && c < N && all(abs(shape(i,:) - cap) <= tol * cap)
        isms(i) = true;
        cvec(i) = c;
    end
end
if any(isms)
    Dq = L ./ muL;                  % Thm 3.1 step at the other LD stations
    Zq = Z;
    for i = find(isms)'
        m1 = mu(i,1);
        c = cvec(i);
        Dq(i) = L(i) / (c * m1);
        Zq = Zq + L(i) * (c - 1) / (c * m1);
    end
    info.thm42_lo = ldsy_mva_x(Dq, N, Zq);
    lows(end+1) = info.thm42_lo;
end

% Section 4.2 upper bound over a common K. K is chosen as the paper does, by
% scanning the balanced-load bound UB(K) from K = 1 and stopping when it
% ceases to improve (f(K) of eq. (7) is concave); every scanned K gives a
% valid bound, which is further capped by the bottleneck of its network.
if any(isld)
    prevUb = Inf;
    Kopt = 1;
    best = Inf;
    for K = 1:N
        [ubK, capK] = ldsy_sec42(L, mu, isld, K, N, nvec);
        best = min([best, ubK, capK]);
        if ubK >= prevUb
            break
        end
        prevUb = ubK;
        Kopt = K;
    end
    info.sec42_bjb = prevUb;
    info.sec42_hi = best;
    info.Kopt = Kopt;
    highs(end+1) = best;
end

Xlo = max(lows);
Xhi = min(highs);
end

function X = ldsy_mva_x(D, N, Z)
% Exact throughput of a single-class closed network of fixed-rate single
% servers with demands D and think time Z (Reiser-Lavenberg MVA).
Q = zeros(size(D));
X = 0;
for n = 1:N
    R = D .* (1 + Q);
    X = n / (Z + sum(R));
    Q = X * R;
end
end

function [ub, cap] = ldsy_sec42(L, mu, isld, K, N, nvec)
% Section 4.2: every load-dependent station is replaced by K single servers of
% rate max_n (n+K-1) mu(n)/n. Returns the balanced-load upper bound UB(K) of
% the paper and the bottleneck bound 1/Dmax of the same network.
% a station whose rate is constant on 1..N serves at that rate, not at 1
Dfix = L(~isld) ./ mu(~isld,1);
muld = mu(isld,:);
muStar = max((repmat(nvec, size(muld,1), 1) + K - 1) .* muld ./ repmat(nvec, size(muld,1), 1), [], 2);
Dk = L(isld) ./ muStar;            % demand of each of the K replicas
Mtot = numel(Dfix) + K * numel(Dk);
Dtot = sum(Dfix) + K * sum(Dk);
Dmax = max([Dfix; Dk]);
ub = N / (Dtot + (N - 1) * Dtot / Mtot);
cap = 1 / Dmax;
end
