function RD = solver_oi_open_cdfrespt(sn, options)
% RD = SOLVER_OI_OPEN_CDFRESPT(SN, OPTIONS)
%
% Per-visit response-time distributions of an OPEN network of
% order-independent (OI) and BCMP stations, the getCdfRespT route of SolverNC
% for the models SOLVER_OI_OPEN_ANALYZER solves. Every station is quasi-
% reversible, so in an open network it sees Poisson traffic of rate
% lambda_ir and its sojourn-time law is that of the isolated station:
%   - OI station whose rate is a NESTED collaborative pool: the phase-type law
%     of PFQN_OI_RESPT (Gardner, Righter 2020, Thm 4.5);
%   - INF: the service law;
%   - c-server FCFS with a class-independent exponential rate mu: the
%     M/M/c sojourn, Exp(mu) plus an Erlang-C-weighted Exp(c*mu - lambda).
% Anything else is refused by name: no response-time theorem is known for a
% general OI rate, PS, LCFS-PR or SIRO companions have no phase-type sojourn
% law of this form, and the OI loss queue and unstable stations have no
% stationary Poisson-fed sojourn.
%
% RD{ist,r} is [F(t) t] on a common logarithmic grid of 100 points spanning
% two decades below to one above the largest mean sojourn, the layout of
% SolverNC.getCdfRespT on closed FCFS networks; Source rows and classes with
% no traffic at a station are empty.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

M = sn.nstations;
K = sn.nclasses;
if ~all(isinf(sn.njobs))
    line_error('LINE:unsupported:Analysis', mfilename, ...
        'solver_oi_open_cdfrespt serves open networks only.');
end
oiReason = nc_oi_refusal(sn, 'oi');
if ~isempty(oiReason)
    line_error('LINE:unsupported:Structure', mfilename, oiReason);
end
if sn_is_oi_loss(sn)
    line_error('LINE:unsupported:Analysis', mfilename, ...
        'getCdfRespT has no exact law for the order-independent LOSS queue; use SolverCTMC or SolverLDES.');
end
L = oi_open_traffic(sn);
laws = cell(M, K);
for ist = 1:M
    ind = sn.stationToNode(ist);
    if sn.nodetype(ind) == NodeType.Source
        continue
    end
    name = sn.nodenames{ind};
    if sn.sched(ist) == SchedStrategy.OI || sn.sched(ist) == SchedStrategy.PAS
        fun = sn.nodeparam{ind}.svcRateFun;
        rate = @(n) fun(repelem(1:numel(n), round(n)));
        [PH, ok, why] = pfqn_oi_respt(L(ist, :), rate, options);
        if ~ok
            switch why
                case 'unstable'
                    msg = sprintf('station ''%s'' is unstable, so it has no stationary response time.', name);
                case 'not support-only'
                    msg = sprintf(['the rate of OI station ''%s'' depends on how many jobs of a class are present; ' ...
                        'the exact response-time law (Gardner, Righter 2020) needs a collaborative server pool, ' ...
                        'whose rate depends only on which classes are present.'], name);
                case 'not nested'
                    msg = sprintf(['two classes at OI station ''%s'' share some but not all servers; the exact ' ...
                        'response-time law (Gardner, Righter 2020) needs a NESTED compatibility structure.'], name);
                case 'not a pool'
                    msg = sprintf(['the rate of OI station ''%s'' is not the rate of a nested collaborative server ' ...
                        'pool, which the exact response-time law (Gardner, Righter 2020) requires.'], name);
                otherwise
                    msg = sprintf('OI station ''%s'' has more than 16 classes with traffic.', name);
            end
            line_error('LINE:unsupported:Analysis', mfilename, ...
                ['getCdfRespT: ', msg, ' Use SolverCTMC, SolverSSA or SolverLDES for this model.']);
        end
        for r = 1:K
            if L(ist, r) > 0
                laws{ist, r} = PH{r};
            end
        end
    elseif sn.sched(ist) == SchedStrategy.INF
        for r = 1:K
            if L(ist, r) > 0
                laws{ist, r} = sn.proc{ist}{r};
            end
        end
    elseif sn.sched(ist) == SchedStrategy.FCFS
        rho = L(ist, :) ./ sn.rates(ist, :);
        rho(~isfinite(rho) | L(ist, :) <= 0) = 0;
        a = sum(rho);
        c = sn.nservers(ist);
        if ~isfinite(c) || c <= 0
            c = 1;
        end
        if a >= c
            line_error('LINE:unsupported:Analysis', mfilename, ...
                sprintf('getCdfRespT: station ''%s'' is unstable, so it has no stationary response time.', name));
        end
        rpos = find(L(ist, :) > 0);
        if isempty(rpos)
            continue
        end
        mu = sn.rates(ist, rpos(1));         % class-independent, gated by nc_oi_refusal
        PC = erlang_c(a, c);
        D0 = [-(c*mu - a*mu), c*mu - a*mu; 0, -mu];
        alpha = [PC, 1 - PC];
        law = {D0, -sum(D0, 2) * alpha};
        for r = rpos
            laws{ist, r} = law;
        end
    else
        line_error('LINE:unsupported:Analysis', mfilename, sprintf(['getCdfRespT on an open order-independent network ' ...
            'supports OI, INF and FCFS stations; station ''%s'' is %s. Use SolverCTMC, SolverSSA or SolverLDES for this model.'], ...
            name, SchedStrategy.toText(sn.sched(ist))));
    end
end
% common grid around the largest mean sojourn
Tm = 0;
for ist = 1:M
    for r = 1:K
        if ~isempty(laws{ist, r})
            Tm = max(Tm, map_mean(laws{ist, r}));
        end
    end
end
RD = cell(M, K);
if Tm <= 0
    return
end
tset = logspace(log10(Tm) - 2, log10(Tm) + 1, 100);
for ist = 1:M
    for r = 1:K
        if ~isempty(laws{ist, r})
            RD{ist, r} = [map_cdf(laws{ist, r}, tset(:))', tset(:)];
        end
    end
end
end

function PC = erlang_c(a, c)
% Erlang-C probability of waiting in an M/M/c queue with offered load a < c.
if a <= 0
    PC = 0;
    return
end
k = 0:(c-1);
logterms = k * log(a) - gammaln(k + 1);
lastlog = c * log(a) - gammaln(c + 1) - log(1 - a / c);
mx = max([logterms, lastlog]);
PC = exp(lastlog - mx) / (sum(exp(logterms - mx)) + exp(lastlog - mx));
end
