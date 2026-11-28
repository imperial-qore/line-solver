function [XN,UN,QN,RN,TN,CN,h,nsteps] = solver_ssa_analyzer_tstep(sn, options)
% [XN,UN,QN,RN,TN,CN,H,NSTEPS] = SOLVER_SSA_ANALYZER_TSTEP(SN, OPTIONS)
%
% Fixed-increment (time-stepped) approximate simulation of a Markovian
% queueing network: SolverSSA method 'tstep'.
%
% Reference: T. Wang, Y. Song and L. J. Hong, "Fast approximation to
% discrete-event simulation of Markovian queueing networks", Proc. 2023
% Winter Simulation Conference, pp. 3613-3624 (WanSH23).
%
% The horizon is cut into steps of length H and the per-(station, class) job
% counts are advanced once per step from the events of that step, ignoring
% their order. Within a step, arrivals (external and routed) are pushed to the
% END of the step, so a job that arrives in a step is not served before the
% next one (the paper's upper-bound construction, Algorithm 1):
%
%   - Delay (INF): each of the n jobs present completes with probability
%     1-exp(-mu*h), d ~ Bin(n, 1-exp(-mu*h)).
%   - single-class FCFS/SIRO/PS station with c servers (Algorithm 1): with
%     b = min(n,c) busy servers, m1 ~ Bin(b, p1) servers complete at least one
%     job, p1 = P(s>=1) = 1-exp(-mu*h); each of them may start one waiting job
%     and complete it too, m2 ~ Bin(min(m1, n-b), p2), with p2 = P(s>=2|s>=1)
%     for a Poisson(mu*h) count s; d = m1 + m2 (at most two completions per
%     server per step).
%   - multiclass PS station (extension, not in the paper): the PS share is
%     frozen over the step, d_r ~ Bin(n_r, 1-exp(-mu_r*min(n,c)/n*h)).
%   - Source: a_r ~ Poisson(lambda_r*h) external arrivals.
% Departures and arrivals are then routed by one multinomial draw per
% (station, class) over the station-level routing matrix (SN_RT_STATIONS, so
% Router/ClassSwitch nodes and class switching are folded in), drawn as a
% sequence of conditional binomials; mass routed back to the Source leaves
% the network. Counts never go negative and closed populations are conserved
% exactly.
%
% Estimators. QN averages the counts at the step boundaries (the paper's
% Q_tau), TN counts departures per unit time, UN = TN/(mu*c) at queueing
% stations (the work-delivered convention of the other SSA engines) and
% UN = QN at Delays, RN = QN/TN, XN = TN at the reference station and
% CN = N/XN. The first options.config.warmupfrac of the steps is discarded.
%
% Options. H is options.timestep when set (> 0); otherwise
% H = min(0.1, 1/sqrt(c*log(c))) / mumax, with mumax the largest per-server
% service rate and c the largest finite server count: the paper's
% recommendation h = 1/sqrt(m log m) (in units of the mean service time)
% capped at a tenth of the fastest service time. NSTEPS is options.samples.
%
% The method is an APPROXIMATION: its bias is O(h) per unit of time and
% vanishes as h -> 0 (Theorem 1 of the paper); its cost is O(nsteps) per
% routing row instead of O(events). See _kb/06-solver-catalog.md.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

[ok, reason] = ssa_tstep_refusal(sn);
if ~ok
    line_error('LINE:unsupported:Structure', mfilename, reason);
end

M = sn.nstations;
K = sn.nclasses;
MK = M*K;
NK = sn.njobs(:)';
c = sn.nservers(:);
mu = sn.rates;
mu(~isfinite(mu)) = 0;
[P, Vst] = sn_rt_stations(sn);
P = full(P);

isSrc = false(M,1);
for ist = 1:M
    isSrc(ist) = sn.nodetype(sn.stationToNode(ist)) == NodeType.Source;
end
active = Vst > 0;
active(isSrc,:) = false;
mu(~active & ~repmat(isSrc,1,K)) = 0;

% ---- station kinds ---------------------------------------------------------
kindInf = false(M,1); kindAlg1 = false(M,1); kindPS = false(M,1);
for ist = 1:M
    if isSrc(ist)
        continue
    end
    if sn.sched(ist) == SchedStrategy.INF
        kindInf(ist) = true;
    elseif sum(active(ist,:)) <= 1
        kindAlg1(ist) = true;   % FCFS, SIRO or PS serving one class
    else
        kindPS(ist) = true;     % PS serving several classes
    end
end

% ---- time step ---------------------------------------------------------------
h = [];
if isfield(options,'timestep') && ~isempty(options.timestep)
    h = options.timestep;
    if ~(isscalar(h) && isfinite(h) && h > 0)
        line_error('LINE:input:InvalidOption', mfilename, ...
            'options.timestep must be a finite positive scalar for the ''tstep'' method.');
    end
end
if isempty(h)
    h = ssa_tstep_default_step(mu(~isSrc,:), active(~isSrc,:), c(~isSrc), kindInf(~isSrc));
end
nsteps = max(1, round(options.samples));
wf = 0;
if isfield(options,'config') && isfield(options.config,'warmupfrac') && ~isempty(options.config.warmupfrac)
    wf = max(0, min(0.99, options.config.warmupfrac));
end
nwarm = floor(wf * nsteps);

% ---- routing rows: destinations and conditional probabilities ----------------
% row index (ist-1)*K+r, as in sn_rt_stations; mass sent to the Source exits.
exitIdx = MK + 1;
isSrcCol = reshape(repmat(isSrc',K,1),[],1);
srcRows = repmat(isSrc,1,K) & isfinite(sn.rates) & sn.rates > 0;
rowsAll = find(reshape((active | srcRows)',[],1));
nr = numel(rowsAll);
deg = zeros(nr,1);
dests = cell(nr,1); probs = cell(nr,1);
for q = 1:nr
    row = P(rowsAll(q),:);
    js = find(row > 0);
    pj = row(js);
    dj = js;
    dj(isSrcCol(js)) = exitIdx;
    % merge all exits into one slot, keep the order of the rest
    ex = dj == exitIdx;
    if any(ex)
        pex = sum(pj(ex));
        dj = [dj(~ex), exitIdx];
        pj = [pj(~ex), pex];
    end
    pj = pj / sum(pj);   % rows of rt are stochastic; guard round-off
    dests{q} = dj; probs{q} = pj; deg(q) = numel(dj);
end
maxdeg = max([deg; 1]);
D = exitIdx * ones(nr, maxdeg);
Qc = zeros(nr, maxdeg);
for q = 1:nr
    pj = probs{q};
    rem = 1;
    for t = 1:deg(q)
        D(q,t) = dests{q}(t);
        if t == deg(q)
            Qc(q,t) = 1;
        else
            Qc(q,t) = min(1, max(0, pj(t) / rem));
        end
        rem = rem - pj(t);
    end
end

% ---- per-row service parameters --------------------------------------------
rowSt = floor((rowsAll-1)/K) + 1;
rowCl = mod(rowsAll-1, K) + 1;
rowMu = mu(sub2ind([M K], rowSt, rowCl));
rowSrc = isSrc(rowSt);
rowInf = kindInf(rowSt);
rowAlg1 = kindAlg1(rowSt);
rowPS = kindPS(rowSt);
rowC = c(rowSt);
x = rowMu * h;
p1 = -expm1(-x);
p2 = zeros(nr,1);
pos = x > 0;
% P(s>=2 | s>=1) for s ~ Poisson(x): (1 - e^-x (1+x)) / (1 - e^-x)
p2(pos) = (-expm1(-x(pos)) - x(pos).*exp(-x(pos))) ./ p1(pos);
lamh = rowMu .* h;  % Source rows: arrivals per step

% ---- initial state -----------------------------------------------------------
N = zeros(M, K);
aggr = sn_get_state_aggr(sn);
for ist = 1:M
    if isSrc(ist)
        continue
    end
    isf = sn.stationToStateful(ist);
    a = aggr{isf};
    N(ist,:) = a(1,:);
end
Nv = reshape(N', [], 1);   % (ist-1)*K + r

% ---- main loop ------------------------------------------------------------------
Qacc = zeros(MK,1);
Tacc = zeros(nr,1);
for tau = 1:nsteps
    if tau > nwarm
        Qacc = Qacc + Nv;
    end
    n = Nv(rowsAll);
    d = zeros(nr,1);
    % sources
    if any(rowSrc)
        d(rowSrc) = poissrnd(lamh(rowSrc));
    end
    % delays
    if any(rowInf)
        d(rowInf) = binornd(n(rowInf), p1(rowInf));
    end
    % Algorithm 1
    if any(rowAlg1)
        na = n(rowAlg1);
        b = min(na, rowC(rowAlg1));
        m1 = binornd(b, p1(rowAlg1));
        m2 = binornd(min(m1, na - b), p2(rowAlg1));
        d(rowAlg1) = m1 + m2;
    end
    % multiclass PS: frozen share over the step
    if any(rowPS)
        Nm = reshape(Nv, K, M)';
        ntot = sum(Nm, 2);
        share = zeros(M,1);
        nz = ntot > 0;
        share(nz) = min(ntot(nz), c(nz)) ./ ntot(nz);
        pps = -expm1(-rowMu(rowPS) .* share(rowSt(rowPS)) * h);
        d(rowPS) = binornd(n(rowPS), pps);
    end
    % route
    if tau > nwarm
        Tacc = Tacc + d;
    end
    rem = d;
    X = zeros(nr, maxdeg);
    for t = 1:maxdeg
        live = rem > 0;
        if ~any(live)
            break
        end
        xt = zeros(nr,1);
        xt(live) = binornd(rem(live), Qc(live,t));
        X(:,t) = xt;
        rem = rem - xt;
    end
    inflow = accumarray(D(:), X(:), [exitIdx 1]);
    out = zeros(MK,1);
    out(rowsAll(~rowSrc)) = d(~rowSrc);
    Nv = Nv - out + inflow(1:MK);
end

% ---- estimators ----------------------------------------------------------------
nobs = nsteps - nwarm;
Ttot = nobs * h;
QN = reshape(Qacc / nobs, K, M)';
TN = zeros(M,K);
TN(sub2ind([M K], rowSt, rowCl)) = Tacc / Ttot;
QN(isSrc,:) = 0;
UN = zeros(M,K);
RN = zeros(M,K);
for ist = 1:M
    if isSrc(ist)
        continue
    end
    for k = 1:K
        if kindInf(ist)
            UN(ist,k) = QN(ist,k);
        elseif mu(ist,k) > 0
            UN(ist,k) = TN(ist,k) / mu(ist,k) / c(ist);
        end
        if TN(ist,k) > 0
            RN(ist,k) = QN(ist,k) / TN(ist,k);
        end
    end
end
XN = zeros(1,K);
CN = zeros(1,K);
for k = 1:K
    XN(k) = TN(sn.refstat(k), k);
    if XN(k) > 0
        CN(k) = NK(k) / XN(k);
    end
end
QN(isnan(QN)) = 0; UN(isnan(UN)) = 0; RN(isnan(RN)) = 0;
XN(isnan(XN)) = 0; TN(isnan(TN)) = 0; CN(isnan(CN)) = 0;
end

function h = ssa_tstep_default_step(mu, active, c, isInf)
% Default step: min(0.1, 1/sqrt(cmax*log(cmax))) / mumax.
rates = mu(active);
if isempty(rates)
    h = 0.1;
    return
end
mumax = max(rates);
cq = c(~isInf & isfinite(c));
cmax = max([cq; 1]);
if cmax > 1
    scale = min(0.1, 1/sqrt(cmax*log(cmax)));
else
    scale = 0.1;
end
h = scale / mumax;
end
