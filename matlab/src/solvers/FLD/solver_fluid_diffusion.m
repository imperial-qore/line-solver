function [QN,UN,RN,TN,xvec_it,QNt,UNt,TNt,xvec_t,t,iters,runtime] = solver_fluid_diffusion(sn, options)
% SOLVER_FLUID_DIFFUSION Diffusion approximation for closed multiclass BCMP networks
%
% [QN,UN,RN,TN,XVEC_IT,QNT,UNT,TNT,XVEC_T,T,ITERS,RUNTIME] = SOLVER_FLUID_DIFFUSION(SN, OPTIONS)
%
% Euler-Maruyama simulation of the diffusion limit. Every routing arc a -> b
% carries the flux phi_a(x) P(a,b), with phi = mu*x at an INF station and
% mu*x/max(1,n_i) at a single server (n_i the station total), plus its own
% Brownian noise sqrt(phi_a P(a,b) dt) Z moved from a to b, so each step
% conserves the chain populations exactly. A transfer that would drive a
% coordinate below zero is scaled down until it lands there, which keeps the
% population exact without re-projecting the state.
%
% QN is the time average over the second half of the trajectory (the first is
% discarded as warm-up). TN is X_c * V(i,r) per chain, with X_c the mean
% departure rate E[phi]/V at the chain's reference coordinate (the one holding
% the most mean mass), so the throughputs are flow-balanced by construction; UN
% is TN/mu at a single server and QN at an INF station.
%
% Supported models:
%   - Closed multiclass queueing networks only
%   - Scheduling: PS, FCFS, SIRO, INF (delay stations)
%   - Single-server or infinite-server stations
%
% Options:
%   - timestep: Euler-Maruyama step (default: 0.01)
%   - timespan: a finite end sets the horizon, ceil(timespan(end)/timestep)
%     steps; otherwise 100000 steps are taken. iter_max is NOT read: it is
%     the closing-iteration count every FLD run carries a default for, and
%     reading it once capped the run at a few hundred steps.
%
% IT IS A STOCHASTIC METHOD: reproducible for a fixed options.seed, and in
% agreement with the Java, Python and C++ ports in distribution only.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

runtime_start = tic;

M = sn.nstations;    % number of stations
K = sn.nclasses;     % number of classes
N_vec = sn.njobs';   % population per class (column vector)

%% Model validation - diffusion only supports closed networks
if any(isinf(N_vec))
    line_error('LINE:unsupported:OpenClass', mfilename, 'Diffusion method only supports closed queueing networks (no open classes).');
end

% Check for sources or sinks (not allowed in closed networks for diffusion)
for ist = 1:M
    if sn.sched(ist) == SchedStrategy.EXT
        line_error('LINE:unsupported:OpenClass', mfilename, 'Diffusion method does not support Source nodes. Use closed networks only.');
    end
end

% Check scheduling disciplines - only PS, FCFS, INF supported
for ist = 1:M
    switch sn.sched(ist)
        case {SchedStrategy.PS, SchedStrategy.FCFS, SchedStrategy.INF, SchedStrategy.SIRO}
            % supported
        otherwise
            line_error('LINE:unsupported:Scheduling', mfilename, sprintf('Diffusion method does not support scheduling strategy %s at station %d.', ...
                SchedStrategy.toText(sn.sched(ist)), ist));
    end
end

% Check for single-server or infinite-server only
for ist = 1:M
    if sn.nservers(ist) > 1 && ~isinf(sn.nservers(ist))
        line_error('LINE:unsupported:MultiServer', mfilename, sprintf('Diffusion method only supports single-server (c=1) or infinite-server stations. Station %d has %d servers.', ...
            ist, sn.nservers(ist)));
    end
end

%% Horizon and step
if isfield(options, 'timestep') && ~isempty(options.timestep) && options.timestep > 0
    dt = options.timestep;
else
    dt = 0.01;
end
tend = Inf;
if isfield(options, 'timespan') && ~isempty(options.timespan)
    tend = options.timespan(end);
end
if isfinite(tend)
    steps = max(2, ceil(tend/dt));
else
    steps = 100000;
end

rates = sn.rates(1:M,1:K);
served = rates > 0 & ~isnan(rates);
mu = zeros(M, K);
mu(served) = rates(served);
isInf = isinf(sn.nservers(1:M));
isInf = isInf(:);

%% Routing arcs between (station, class) coordinates, station-major a = (i-1)*K + r
idx = zeros(1, M*K);
for ist = 1:M
    isf = sn.stationToStateful(ist);
    idx((ist-1)*K + (1:K)) = (isf-1)*K + (1:K);
end
P = full(sn.rt(idx, idx));
P(1:M*K+1:end) = 0;  % a self-loop moves no job
[src, dst] = find(P);
prob = P(sub2ind(size(P), src, dst));

line_debug('Diffusion solver starting: steps=%d, dt=%g, nstations=%d, nclasses=%d', steps, dt, M, K);

%% Euler-Maruyama
x = zeros(M, K);
for r = 1:K
    % each class starts spread evenly over the stations that serve it
    x(served(:,r), r) = N_vec(r) / sum(served(:,r));
end
burn = floor(steps/2);
Xt = zeros(steps, M*K);
Ft = zeros(steps, M*K);
xv = reshape(x', [], 1);
Xt(1,:) = xv';
Ft(1,:) = i_phi(xv, mu, isInf, M, K)';
nc = M*K;
for step = 2:steps
    fl = Ft(step-1, src)' .* prob * dt;
    inc = fl + sqrt(fl) .* randn(numel(src), 1);
    % a transfer drains its source when positive and its destination when negative
    pos = inc > 0;
    loser = dst; loser(pos) = src(pos);
    gainer = src; gainer(pos) = dst(pos);
    amt = abs(inc);
    for it = 1:100
        gain = accumarray(gainer, amt, [nc 1]);
        loss = accumarray(loser, amt, [nc 1]);
        xn = xv + gain - loss;
        neg = xn < -GlobalConstants.FineTol;
        if ~any(neg)
            break
        end
        theta = ones(nc, 1);
        theta(neg) = (xv(neg) + gain(neg)) ./ loss(neg);
        amt = amt .* theta(loser);
    end
    xv = max(xn, 0);
    Xt(step,:) = xv';
    Ft(step,:) = i_phi(xv, mu, isInf, M, K)';
end
runtime = toc(runtime_start);
iters = 1;  % Diffusion runs a single trajectory
t = (0:steps-1)' * dt;

%% Metrics
avgIdx = max(burn,1)+1:steps;
QN = reshape(mean(Xt(avgIdx,:), 1), K, M)';
Fbar = reshape(mean(Ft(avgIdx,:), 1), K, M)';

% per chain: the mean rate at its bottleneck, spread over the visits
TN = zeros(M, K);
for c = 1:sn.nchains
    inchain = find(sn.chains(c,:));
    V = zeros(M, K);
    for ist = 1:M
        V(ist, inchain) = sn.visits{c}(sn.stationToStateful(ist), inchain);
    end
    cand = served & V > 0;
    cand(:, setdiff(1:K, inchain)) = false;
    if ~any(cand(:))
        continue
    end
    % the reference is the coordinate holding the MOST MEAN MASS. The transfers
    % are clipped at the boundary, which inflates the mean of a coordinate that
    % sits near zero, so E[phi] is not flow-balanced across stations and the
    % chain rate can be read at one station only. Reading it where the mass is
    % largest reads it where clipping bites least; an INF station read this way
    % keeps R = 1/mu exactly (phi is linear there), which the former rule (the
    % single server with the largest V/mu) broke whenever that server held
    % little mass: T exceeded mu*Q at the delay
    D = -Inf(M, K);
    D(cand) = QN(cand);
    [~, best] = max(D(:));
    Xc = Fbar(best) / V(best);
    sel = served;
    sel(:, setdiff(1:K, inchain)) = false;
    TN(sel) = Xc * V(sel);
end

UN = zeros(M, K);
UN(isInf, :) = QN(isInf, :);
fs = served & repmat(~isInf, 1, K);
UN(fs) = TN(fs) ./ mu(fs);

% Response times using Little's law: RN = QN / TN
RN = zeros(M, K);
% See solver_fluid_closing.m: TN is zero only to the integrator's accuracy.
pos = TN > GlobalConstants.Zero;
RN(pos) = QN(pos) ./ TN(pos);

QNt = cell(M, K);
UNt = cell(M, K);
TNt = cell(M, K);
for ist = 1:M
    for r = 1:K
        a = (ist-1)*K + r;
        QNt{ist, r} = Xt(:, a);
        TNt{ist, r} = Ft(:, a);
        if isInf(ist)
            UNt{ist, r} = Xt(:, a);
        elseif served(ist, r)
            UNt{ist, r} = Ft(:, a) / mu(ist, r);
        else
            UNt{ist, r} = zeros(steps, 1);
        end
    end
end

% State vectors for compatibility
xvec_it = {reshape(QN', [], 1)};
xvec_t = Xt;

line_debug('Diffusion solver completed in %g seconds', runtime);

end

%% Departure rates
function f = i_phi(xv, mu, isInf, M, K)
% Departure rate of each coordinate: mu*x at INF, mu*x/max(1,n_i) at a single server.
X = reshape(xv, K, M)';
den = max(1, sum(X, 2));
den(isInf) = 1;
f = reshape((mu .* X ./ den)', [], 1);
end
