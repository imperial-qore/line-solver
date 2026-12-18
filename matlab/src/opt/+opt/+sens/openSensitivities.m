function sens = openSensitivities(model)
% openSensitivities  Analytic d(metric)/d(rate) for open product-form networks
% (single-server and multiserver queueing stations and infinite-server delay
% stations, which decouple), mirroring native-Python _open_sensitivities.
% Returns [] for closed or mixed networks (finite-difference fallback).
%
% A c-server station (c > 1) is the M/M/c queue: with offered loads
% a_r = lambda_r*D_r, a = sum_r a_r and the Erlang-C waiting probability
% C(c,a), the residence time is RespT_r = D_r*(1 + C(c,a)/(c-a)), the queue
% length QLen_r = a_r*(1 + C(c,a)/(c-a)) and the per-server utilization
% Util = a/c. At c = 1, C(1,a) = a and these reduce to the M/M/1 formulas.
%
% Reference: Z. Liu and P. Nain, INRIA RR-1144 (1989), Thm 3.2 (open BCMP).

sens = [];
sn = model.getStruct();
R = sn.nclasses;
njobs = sn.njobs(:);
if isempty(njobs) || ~all(isinf(njobs))
    return;   % open only
end

nstations = sn.nstations;
rates = sn.rates;
nservers = sn.nservers(:);

% visits per (station,class): sum over chains (sn.visits is a cell per chain)
visits = zeros(nstations, R);
gotVisits = false;
if iscell(sn.visits) && ~isempty(sn.visits)
    for c = 1:numel(sn.visits)
        vm = sn.visits{c};
        if ~isempty(vm) && size(vm, 1) == nstations && size(vm, 2) == R
            visits = visits + full(vm);
            gotVisits = true;
        end
    end
end
if ~gotVisits || all(visits(:) == 0), visits(:) = 1.0; end

extId = SchedStrategy.toId(SchedStrategy.EXT);
infId = SchedStrategy.toId(SchedStrategy.INF);

lam = zeros(1, R);
for i = 1:nstations
    if sn.sched(i) == extId
        for r = 1:R
            if isfinite(rates(i, r)), lam(r) = lam(r) + rates(i, r); end
        end
    end
end

sens = opt.SensitivityData();
for i = 1:nstations
    sc = sn.sched(i);
    if sc == extId, continue; end
    isDelay = (sc == infId);
    stName = sn.nodenames{sn.stationToNode(i)};

    D = zeros(1, R); rho = zeros(1, R);
    for r = 1:R
        mu = rates(i, r);
        if isfinite(mu) && mu > 0 && visits(i, r) > 0
            D(r) = visits(i, r) / mu;
            rho(r) = lam(r) * D(r);
        end
    end
    if ~isDelay && nservers(i) > 1
        % ---- multiserver M/M/c station: Erlang-C closed form ----
        c = nservers(i);
        a = sum(rho);
        if a >= c, sens = []; return; end   % unstable: sensitivity diverges
        [Cw, dCw] = i_erlangc(c, a);
        f = Cw / (c - a);                         % waiting factor
        df = (dCw * (c - a) + Cw) / (c - a)^2;    % df/da
        for s = 1:R
            muS = rates(i, s);
            if isfinite(muS) && muS > 0 && visits(i, s) > 0
                sens.add('Util', stName, opt.SensitivityData.paramKey(stName, sn.classnames{s}), -rho(s) / (c * muS));
            end
        end
        for r = 1:R
            mu = rates(i, r);
            if visits(i, r) <= 0 || ~(isfinite(mu) && mu > 0), continue; end
            cl = sn.classnames{r};
            mkey = opt.SensitivityData.metricKey(stName, cl);
            for s = 1:R
                muS = rates(i, s);
                if ~(isfinite(muS) && muS > 0 && visits(i, s) > 0), continue; end
                pkey = opt.SensitivityData.paramKey(stName, sn.classnames{s});
                da = -rho(s) / muS;               % da/dmu_s
                if s == r, dDr = -D(r) / muS; dRhoR = -rho(r) / muS; else, dDr = 0.0; dRhoR = 0.0; end
                sens.add('RespT', mkey, pkey, dDr * (1 + f) + D(r) * df * da);
                sens.add('QLen', mkey, pkey, dRhoR * (1 + f) + rho(r) * df * da);
            end
            sens.add('Tput', mkey, opt.SensitivityData.paramKey(stName, cl), 0.0);
        end
        continue;
    end
    U = 0.0; if ~isDelay, U = sum(rho); end
    denom = 1.0 - U;
    if ~isDelay && denom <= 0, sens = []; return; end

    for s = 1:R
        muS = rates(i, s);
        if isfinite(muS) && muS > 0 && visits(i, s) > 0
            sens.add('Util', stName, opt.SensitivityData.paramKey(stName, sn.classnames{s}), -rho(s) / muS);
        end
    end

    for r = 1:R
        mu = rates(i, r);
        if visits(i, r) <= 0 || ~(isfinite(mu) && mu > 0), continue; end
        cl = sn.classnames{r};
        mkey = opt.SensitivityData.metricKey(stName, cl);
        for s = 1:R
            muS = rates(i, s);
            if ~(isfinite(muS) && muS > 0 && visits(i, s) > 0), continue; end
            pkey = opt.SensitivityData.paramKey(stName, sn.classnames{s});
            dU = 0.0; if ~isDelay, dU = -rho(s) / muS; end
            if s == r, dDr = -D(r) / muS; dRhoR = -rho(r) / muS; else, dDr = 0.0; dRhoR = 0.0; end
            if isDelay
                dResp = dDr; dQ = dRhoR;
            else
                dResp = (dDr * denom + D(r) * dU) / (denom * denom);
                dQ = (dRhoR * denom + rho(r) * dU) / (denom * denom);
            end
            sens.add('RespT', mkey, pkey, dResp);
            sens.add('QLen', mkey, pkey, dQ);
        end
        sens.add('Tput', mkey, opt.SensitivityData.paramKey(stName, cl), 0.0);
    end
end
end

function [C, dC] = i_erlangc(c, a)
% Erlang-C waiting probability C(c,a) of an M/M/c queue with offered load a,
% and its derivative dC/da. Erlang B is built by the stable recursion
% B_k = a*B_{k-1}/(k + a*B_{k-1}), differentiated alongside, and then
% C = c*B/(c - a*(1 - B)).
B = 1.0; dB = 0.0;
for k = 1:c
    g = a * B;
    dg = B + a * dB;
    B = g / (k + g);
    dB = dg * k / (k + g)^2;
end
den = c - a + a * B;
dden = -1 + B + a * dB;
C = c * B / den;
dC = c * (dB * den - B * dden) / den^2;
end
