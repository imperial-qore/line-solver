function RD = solver_nc_open_cdfrespt(sn, options)
% RD = SOLVER_NC_OPEN_CDFRESPT(SN, OPTIONS)
%
% Per-visit response-time distributions of an OPEN product-form (BCMP /
% Jackson) network with no order-independent station, the getCdfRespT route
% of SolverNC for all-open models that NC_IS_OI_MODEL does not claim.
%
% TWO FACTS CARRY THE LAWS. In an open product-form network an arriving job
% sees the time-average state (the open arrival theorem), WITH or without
% feedback; and on a route that never returns to a station, the arrivals
% that follow a tagged job are a Poisson stream independent of the state it
% found (Burke's output theorem applied upstream of the station), so the
% station is the isolated queue fed by Poisson traffic of rate lambda_ir.
%   - FCFS, c servers, one exponential rate mu for every class: the M/M/c
%     sojourn, Exp(mu) plus an Erlang-C-weighted Exp(c*mu - lambda). A FCFS
%     job's sojourn depends only on the jobs ahead of it, so this holds at
%     EVERY visit, feedback included.
%   - INF: the class's own (phase-type) service law, at every visit.
%   - PS, one server, NO FEEDBACK to the station: the M/PH/1-PS law of
%     QSYS_MG1_PS (Ott 1984), the requirement being the traffic-weighted mix
%     of the class laws and class r's law the conditional sojourn V(x)
%     averaged over class r's own requirement ('tagalpha').
%   - LCFS-PR, one server, NO FEEDBACK: the per-class sojourn of the
%     MMAP[K]/G[K]/1 LCFS-PR queue fed by K independent Poisson streams,
%     QSYS_MMAPGK1_LCFSPR (Takine 2002), i.e. the busy period started by the
%     tagged job.
% A PS or LCFS-PR sojourn depends on the jobs that arrive AFTER the tagged
% one, and with feedback those arrivals are correlated with the state it
% found, so a fed-back PS or LCFS-PR station is refused rather than
% approximated. Anything outside product form is refused by name: a
% non-Poisson source, a finite buffer, a class-dependent or non-exponential
% FCFS station, a multiserver PS or LCFS-PR station, SIRO, a fork, a
% state-dependent rate.
%
% RD{ist,r} is [F(t) t] on a common logarithmic grid of 100 points from two
% decades below the largest mean sojourn Tm up to the first of 10*Tm, ...,
% 1e4*Tm by which every law holds 1 - FineTol; Source rows and classes with
% no traffic at a station are empty.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

M = sn.nstations;
K = sn.nclasses;
use = ' Use SolverMAM (single queue), SolverFluid, SolverLDES or SolverJMT for this model.';
if ~all(isinf(sn.njobs))
    line_error('LINE:unsupported:Analysis', mfilename, ...
        'solver_nc_open_cdfrespt serves open networks only.');
end
if any(sn.nodetype == NodeType.Fork)
    line_error('LINE:unsupported:Structure', mfilename, ...
        ['getCdfRespT has no exact per-visit law for an open fork-join network.', use]);
end
if ~isempty(sn.lldscaling) || ~isempty(sn.cdscaling) || ~isempty(sn.jdscaling)
    line_error('LINE:unsupported:Structure', mfilename, ...
        ['getCdfRespT on an open network reads no load-, class- or joint-dependent rate.', use]);
end

% the exogenous streams must be Poisson for the network to be product form
for r = 1:K
    ref = sn.refstat(r);
    if sn.nodetype(sn.stationToNode(ref)) ~= NodeType.Source || ~(sn.rates(ref, r) > 0)
        continue
    end
    proc = sn.proc{ref}{r};
    if ~iscell(proc) || size(proc{1}, 1) ~= 1
        line_error('LINE:unsupported:Distribution', mfilename, sprintf(['getCdfRespT on an open network needs ' ...
            'Poisson arrivals; class ''%s'' arrives as a non-exponential process, which breaks the product form.%s'], ...
            sn.classnames{r}, use));
    end
end

L = local_traffic(sn);
fb = local_feedback(sn);

laws = cell(M, K);       % phase-type laws {D0, D1}
tabs = cell(M, K);       % tabulated laws, a handle t -> F(t)
means = zeros(M, K);
for ist = 1:M
    ind = sn.stationToNode(ist);
    if sn.nodetype(ind) == NodeType.Source
        continue
    end
    name = sn.nodenames{ind};
    rpos = find(L(ist, :) > 0);
    if isempty(rpos)
        continue
    end
    if isfinite(sn.cap(ist)) || any(isfinite(sn.classcap(ist, rpos)))
        line_error('LINE:unsupported:Structure', mfilename, sprintf(['getCdfRespT: station ''%s'' has a finite ' ...
            'buffer, which drops or blocks jobs and breaks the product form.%s'], name, use));
    end
    c = sn.nservers(ist);
    switch sn.sched(ist)
        case SchedStrategy.INF
            for r = rpos
                local_need_ph(sn, ist, r, name, use);
                laws{ist, r} = sn.proc{ist}{r};
                means(ist, r) = map_mean(laws{ist, r});
            end
        case SchedStrategy.FCFS
            mu = zeros(1, numel(rpos));
            for j = 1:numel(rpos)
                proc = sn.proc{ist}{rpos(j)};
                if ~iscell(proc) || size(proc{1}, 1) ~= 1
                    line_error('LINE:unsupported:Distribution', mfilename, sprintf(['getCdfRespT: FCFS station ''%s'' ' ...
                        'serves class ''%s'' with a non-exponential law, which breaks the product form.%s'], ...
                        name, sn.classnames{rpos(j)}, use));
                end
                mu(j) = sn.rates(ist, rpos(j));
            end
            if max(mu) - min(mu) > 1e-9 * max(mu)
                line_error('LINE:unsupported:Structure', mfilename, sprintf(['getCdfRespT: FCFS station ''%s'' has ' ...
                    'class-dependent service rates, which break the product form.%s'], name, use));
            end
            mu = mu(1);
            if ~isfinite(c) || c <= 0
                c = 1;
            end
            a = sum(L(ist, rpos)) / mu;
            if a >= c
                line_error('LINE:unsupported:Analysis', mfilename, sprintf( ...
                    'getCdfRespT: station ''%s'' is unstable, so it has no stationary response time.', name));
            end
            PC = local_erlang_c(a, c);
            D0 = [-(c*mu - a*mu), c*mu - a*mu; 0, -mu];
            law = {D0, -sum(D0, 2) * [PC, 1 - PC]};
            for r = rpos
                laws{ist, r} = law;
                means(ist, r) = map_mean(law);
            end
        case {SchedStrategy.PS, SchedStrategy.LCFSPR}
            disc = SchedStrategy.toText(sn.sched(ist));
            if c ~= 1
                line_error('LINE:unsupported:Structure', mfilename, sprintf(['getCdfRespT: %s station ''%s'' has %d ' ...
                    'servers; the exact sojourn law is known for a single server only.%s'], disc, name, c, use));
            end
            if fb(ist)
                line_error('LINE:unsupported:Structure', mfilename, sprintf(['getCdfRespT: jobs can return to %s ' ...
                    'station ''%s''; its sojourn depends on the arrivals after the tagged job, which feedback makes ' ...
                    'correlated with the state it found, so no exact law is known.%s'], disc, name, use));
            end
            lam = sum(L(ist, rpos));
            rho = 0;
            for r = rpos
                local_need_ph(sn, ist, r, name, use);
                rho = rho + L(ist, r) * map_mean(sn.proc{ist}{r});
            end
            if rho >= 1
                line_error('LINE:unsupported:Analysis', mfilename, sprintf( ...
                    'getCdfRespT: station ''%s'' is unstable, so it has no stationary response time.', name));
            end
            for r = rpos
                means(ist, r) = map_mean(sn.proc{ist}{r}) / (1 - rho);
            end
            if sn.sched(ist) == SchedStrategy.PS
                % one M/PH/1-PS queue whose requirement is the traffic mix
                alpha = [];
                T = [];
                blk = cell(1, K);
                for r = rpos
                    pr = sn.proc{ist}{r};
                    blk{r} = numel(alpha) + (1:size(pr{1}, 1));
                    alpha = [alpha, (L(ist, r) / lam) * map_pie(pr)]; %#ok<AGROW>
                    T = blkdiag(T, pr{1});
                end
                for r = rpos
                    talpha = zeros(1, numel(alpha));
                    talpha(blk{r}) = map_pie(sn.proc{ist}{r});
                    tabs{ist, r} = @(t) local_ps_cdf(lam, alpha, T, talpha, t);
                end
            else
                % MMAP[K]/G[K]/1 LCFS-PR with K independent Poisson streams
                D = cell(1, 2 + numel(rpos));
                D{1} = -lam;
                D{2} = lam;
                svc = cell(1, numel(rpos));
                for j = 1:numel(rpos)
                    D{2 + j} = L(ist, rpos(j));
                    svc{j} = sn.proc{ist}{rpos(j)};
                end
                for j = 1:numel(rpos)
                    tabs{ist, rpos(j)} = @(t) local_lcfspr_cdf(D, svc, j, t);
                end
            end
        otherwise
            line_error('LINE:unsupported:Scheduling', mfilename, sprintf(['getCdfRespT on an open network ' ...
                'supports FCFS, INF, PS and LCFS-PR stations; station ''%s'' is %s, whose per-visit sojourn law ' ...
                'is not known in product form.%s'], name, SchedStrategy.toText(sn.sched(ist)), use));
    end
end

% common grid around the largest mean sojourn
Tm = max(means(:));
RD = cell(M, K);
if ~(Tm > 0)
    return
end
% The top of the grid is the first decade above Tm by which EVERY law holds
% 1 - FineTol: a slow service phase gives a PS or LCFS-PR sojourn a tail far
% beyond ten means (a HyperExp of SCV 4 still misses 1e-2 at 10*Tm).
tend = Tm * 10.^(1:4);
Fend = ones(1, numel(tend));
for ist = 1:M
    for r = 1:K
        if ~isempty(laws{ist, r})
            Fe = map_cdf(laws{ist, r}, tend(:));
            Fend = min(Fend, Fe(:)');
        elseif ~isempty(tabs{ist, r})
            Fe = tabs{ist, r}(tend);
            Fend = min(Fend, Fe(:)');
        end
    end
end
iend = find(1 - Fend <= GlobalConstants.FineTol, 1);
if isempty(iend)
    iend = numel(tend);
    line_warning(mfilename, 'The response time CDFs hold only %.6f of their mass on the computed support.\n', Fend(end));
end
tset = logspace(log10(Tm) - 2, log10(tend(iend)), 100);
for ist = 1:M
    for r = 1:K
        if ~isempty(laws{ist, r})
            RD{ist, r} = [map_cdf(laws{ist, r}, tset(:))', tset(:)];
        elseif ~isempty(tabs{ist, r})
            F = tabs{ist, r}(tset);
            RD{ist, r} = [F(:), tset(:)];
        end
    end
end
end

function F = local_ps_cdf(lam, alpha, T, talpha, t)
res = qsys_mg1_ps(lam, alpha, T, 't', t, 'tagalpha', talpha);
F = res.cdfUncond;
end

function F = local_lcfspr_cdf(D, svc, j, t)
res = qsys_mmapgk1_lcfspr(D, svc, 'wPoints', t);
F = res.respCDF(j, :);
end

function local_need_ph(sn, ist, r, name, use)
% the sojourn laws here are phase-type computations on a RENEWAL service law:
% sn.proc holds a fitted approximation for a non-Markovian law, and a MAP's
% correlation between successive services is not a per-job law at all
proc = sn.proc{ist}{r};
ph = [ProcessType.EXP, ProcessType.ERLANG, ProcessType.HYPEREXP, ProcessType.PH, ...
    ProcessType.APH, ProcessType.COXIAN, ProcessType.COX2];
if ~any(sn.procid(ist, r) == ph) || ~iscell(proc) || numel(proc) < 2
    line_error('LINE:unsupported:Distribution', mfilename, sprintf(['getCdfRespT: station ''%s'' serves class ' ...
        '''%s'' with a %s law, which is not phase-type.%s'], name, sn.classnames{r}, ...
        ProcessType.toText(sn.procid(ist, r)), use));
end
end

function L = local_traffic(sn)
% L(i,r): class-r traffic offered to station i, the chain's exogenous rate
% times the class visits normalized to the chain's reference station
M = sn.nstations;
K = sn.nclasses;
L = zeros(M, K);
refstatchain = sn_get_refstat_chain(sn);
for c = 1:sn.nchains
    inchain = find(sn.chains(c, :));
    ref = refstatchain(c);
    lamc = sum(sn.rates(ref, inchain), 'omitnan');
    if ~(lamc > 0)
        continue
    end
    vis = sn.visits{c};
    vref = sum(vis(sn.stationToStateful(ref), inchain));
    if ~(vref > 0)
        continue
    end
    for ist = 1:M
        L(ist, inchain) = lamc * vis(sn.stationToStateful(ist), inchain) / vref;
    end
end
end

function fb = local_feedback(sn)
% fb(i): some route leads from station i back to station i, in any class
nsf = sn.nstateful;
K = sn.nclasses;
A = false(nsf);
for i = 1:nsf
    for j = 1:nsf
        blk = sn.rt((i-1)*K + (1:K), (j-1)*K + (1:K));
        A(i, j) = any(blk(:) > 0);
    end
end
% sn.rt closes an open network by sending departing jobs back to the Source;
% that edge is a departure, not a route, so no path may pass through a Source
for ist = 1:sn.nstations
    if sn.nodetype(sn.stationToNode(ist)) == NodeType.Source
        A(:, sn.stationToStateful(ist)) = false;
    end
end
R = A;
for k = 1:nsf
    R = R | (R(:, k) & R(k, :));
end
fb = false(sn.nstations, 1);
for ist = 1:sn.nstations
    isf = sn.stationToStateful(ist);
    fb(ist) = R(isf, isf);
end
end

function PC = local_erlang_c(a, c)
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
