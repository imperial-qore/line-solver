function c = lqn_setup_charge(self, lqn, tidx, S)
% C = LQN_SETUP_CHARGE(SELF, LQN, TIDX, S) Mean extra time one request of task
% TIDX spends because its threads power down, 0 when it declares no setup
%
% A SetupTask powers a thread down when its delay-off countdown expires while it
% is idle, and a request that finds no warm thread waits for a setup. The task's
% thread pool is therefore an M/M/k queue with setup and delayed-off servers
% (Gandhi, Harchol-Balter and Adan, Performance Evaluation 67(11), 2010), with k
% the multiplicity and the admission rules of the LDES engine, and it is solved
% EXACTLY by qbd_setupdelayoff_mmk, at the callers' population N and
% complementary delay Z = (N - Q)/X of the layer where TIDX is the server (or at
% its arrival rate X when a visiting class is open), and at the base service
% time S of a request, i.e. the sum of the task's entry services before any
% charge. The layer serves the pool as a plain M/M/k, so the charge is the
% EQUIVALENT extra service:
%
%   charge = S' - S,  with  R_M/M/k(S') = QN/X (setup, delay-off),
%
% S' found by bisection. Subtracting the two response times instead counted the
% queueing behind a setup twice, once in the chain and again in the layer, and
% ran the one-thread model of test_ln_setup 5.6% below LDES. The result is
% continuous in the load and exact at any thread count; it replaces a closure
% that assumed max(1,b) hot threads at offered load b, which dropped the charge
% to zero above one busy thread and oscillated at the kink (BUG-78).
%
% Called with S, it computes the charge from the current layer solution and
% stores it in SELF.setupcharge, as updateMetricsDefault does once per
% iteration; called without, it returns the stored value, so updateThinkTimes
% and method 'srvn.ph' (phSetupProb) charge the same cold start. Before anything
% has been computed the thread is down when the first request arrives, and the
% charge is the setup mean.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

c = 0;
if ~isfield(lqn,'hassetup') || isempty(lqn.hassetup) || tidx > numel(lqn.hassetup) ...
        || ~full(lqn.hassetup(tidx))
    return
end
s = setupmean(lqn, 'setuptime', tidx);
d = setupmean(lqn, 'delayofftime', tidx);
if ~(s > GlobalConstants.FineTol) || ~(d > GlobalConstants.FineTol)
    return
end
mult = full(lqn.mult(tidx));
if ~isfinite(mult) || mult <= 0
    return % an infinite-server task holds no thread to power down
end
if numel(self.setupcharge) < lqn.nidx
    self.setupcharge(end+1:lqn.nidx, 1) = NaN;
end
if nargin < 4
    c = self.setupcharge(tidx);
    if isnan(c)
        c = s;
    end
    return
end
c = setup_charge_exact(self, lqn, tidx, round(mult), S, s, d);
self.setupcharge(tidx) = c;
end

function c = setup_charge_exact(self, lqn, tidx, k, S, s, d)
% The charge of lqn_setup_charge from the layer where TIDX is the server.
c = s; % nothing has arrived yet, so the thread is down when the first does
if ~(S > GlobalConstants.FineTol) || numel(self.idxhash) < tidx || isnan(self.idxhash(tidx)) ...
        || isempty(self.results)
    return
end
[e, sIdx] = self.layerOf(tidx);
if e > size(self.results, 2) || isempty(self.results{end,e}) || ~isfield(self.results{end,e}, 'TN')
    return
end
TN = self.results{end,e}.TN;
QN = self.results{end,e}.QN;
% per replica: the layer's station is one representative replica
X = sum(TN(sIdx,:), 'omitnan');
Q = sum(QN(sIdx,:), 'omitnan');
if ~isfinite(X) || X <= GlobalConstants.FineTol
    return
end
% N is the population of every CHAIN that visits the station: under 'srvn.cs'
% a caller's jobs sit in a class of the chain other than the one served here
sn = self.ensemble{e}.getStruct();
N = 0;
isopen = false;
for ch = 1:sn.nchains
    inch = find(sn.chains(ch,:));
    inch = inch(inch <= size(TN,2));
    if ~any(TN(sIdx,inch) > 0)
        continue
    end
    pop = sum(sn.njobs(inch));
    if isfinite(pop)
        N = N + pop;
    else
        isopen = true;
    end
end
mu = 1/S;
ascv = setupscv(lqn, 'setuptime', tidx);
bscv = setupscv(lqn, 'delayofftime', tidx);
if isopen || N <= 0
    if X >= k*mu
        c = 0; % a saturated pool never idles, so no thread powers down
        return
    end
    [QNs, Xs] = qbd_setupdelayoff_mmk(k, Inf, X, mu, 1/s, ascv, 1/d, bscv);
    resp = @(Sp) mmk_open_resp(k, X, 1/Sp);
    hi = k/X;
else
    N = round(N);
    Z = max((N - min(Q, N)) / X, GlobalConstants.FineTol);
    [QNs, Xs] = qbd_setupdelayoff_mmk(k, N, Z, mu, 1/s, ascv, 1/d, bscv);
    resp = @(Sp) mmk_closed_resp(k, N, Z, 1/Sp);
    hi = QNs/Xs;
end
if ~(Xs > GlobalConstants.FineTol)
    return
end
% The layer serves the pool as a plain M/M/k, so the charge is what that station
% needs on top of S to answer in the setup pool's response time.
c = mmk_equiv_service(resp, S, QNs/Xs, hi) - S;
end

function Sp = mmk_equiv_service(resp, S, Rs, hi)
% Service time SP >= S at which the M/M/k response time RESP(SP) equals RS,
% found by bisection on [S, HI]; S itself when the pool already answers in RS.
lo = S;
if resp(lo) >= Rs
    Sp = S;
    return
end
for it = 1:200
    mid = (lo + hi)/2;
    if resp(mid) < Rs
        lo = mid;
    else
        hi = mid;
    end
    if hi - lo <= 1e-12 * hi
        break
    end
end
Sp = (lo + hi)/2;
end

function R = mmk_closed_resp(k, N, Z, mu)
% Mean response time of an M/M/k station visited by N customers that spend a
% mean Z elsewhere: the birth-death chain of the machine-repairman model.
p = zeros(1, N+1);
p(1) = 1;
for n = 1:N
    p(n+1) = p(n) * ((N-n+1)/Z) / (min(n,k)*mu);
    if p(n+1) > 1e250
        p(1:n+1) = p(1:n+1) / p(n+1);
    end
end
p = p / sum(p);
n = 0:N;
R = (p*n') / (p*((N-n)'/Z));
end

function R = mmk_open_resp(k, lam, mu)
% Mean response time of an open M/M/k queue (Erlang C).
a = lam/mu;
rho = a/k;
term = 1;
acc = 1;
for i = 1:k-1
    term = term * a/i;
    acc = acc + term;
end
tk = term * a/k;
C = tk/(1-rho) / (acc + tk/(1-rho));
R = 1/mu + C/(k*mu - lam);
end

function v = setupscv(lqn, fieldname, tidx)
% SCV of task TIDX's setup or delay-off time, 1 when it declares none.
v = 1;
if ~isfield(lqn, fieldname) || isempty(lqn.(fieldname)) || tidx > numel(lqn.(fieldname))
    return
end
proc = lqn.(fieldname){tidx};
if isempty(proc) || ~isa(proc,'Distribution')
    return
end
v = proc.getSCV();
if ~isfinite(v) || v <= 0
    v = 1;
end
end

function m = setupmean(lqn, fieldname, tidx)
% Mean of task TIDX's setup or delay-off time, 0 when it declares none.
m = 0;
if ~isfield(lqn, fieldname) || isempty(lqn.(fieldname)) || tidx > numel(lqn.(fieldname))
    return
end
proc = lqn.(fieldname){tidx};
if isempty(proc) || ~isa(proc,'Distribution')
    return
end
m = proc.getMean();
if ~isfinite(m)
    m = 0;
end
end
