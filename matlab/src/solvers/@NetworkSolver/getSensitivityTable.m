function [SensTable, sens] = getSensitivityTable(self, varargin)
% GETSENSITIVITYTABLE Performance sensitivities with respect to service rates.
%
% [SENSTABLE, SENS] = GETSENSITIVITYTABLE(SELF) returns a table with one row
% per (Station, JobClass) giving the derivative of that row's mean performance
% measures with respect to that station-class service RATE:
%   dTput_dRate, dRespT_dRate, dQLen_dRate, dUtil_dRate.
%
% Two branches produce the derivatives, selected automatically:
%
%   'exact'  Analytic differentiation of a product-form recursion, exact to
%            machine precision and cheaper than a single extra solve. Closed
%            networks use pfqn_sens (differentiated MVA), open networks the
%            closed-form BCMP sensitivities (their stations decouple). Rate
%            derivatives follow the chain rule d(.)/d(rate) = -(L/rate) d(.)/dL,
%            since L(i,r) = visits(i,r)/rate(i,r). Available only on the solvers
%            that evaluate that recursion, SolverMVA and SolverNC, and only for
%            single-server queues plus an optional delay. A mixed
%            (open+closed) model differentiates the mixed MVA of pfqn_mvamx:
%            the closed chains see the demands inflated by 1/(1-U_open) and
%            the open classes the closed queue at their arrival instants.
%
%   'fd'     Forward or central finite differences on the CALLING solver's own
%            predictions: the service process at (station,class) is rate-scaled
%            by (1+h), the same solver with the same options is re-run, and the
%            difference quotient is formed. This costs 1+M*R solves (forward) or
%            2*M*R (central), and it is the only branch that applies to
%            non-product-form models, so it is what every solver other than
%            SolverMVA and SolverNC uses.
%
% [...] = GETSENSITIVITYTABLE(SELF, 'method', M, 'step', H, 'scheme', S) sets
%   M in {'auto','exact','fd'}   default 'auto': exact where available and in
%                                scope, finite differences otherwise
%   H  relative step of the rate perturbation, default 1e-4 for deterministic
%      solvers and 1e-2 for the simulators under 'forward', whose Monte Carlo
%      error would otherwise dominate the difference quotient. A simulator
%      under 'central' with H unset does not use a fixed step at all: see
%      TUNED STEP below
%   S in {'forward','central'}   default 'forward'
%
% TUNED STEP (simulators, 'central', no 'step' given). A fixed step trades the
% h^2 truncation bias against the sigma^2/h^2 Monte Carlo variance blindly.
% This branch instead estimates the optimal step from the simulator itself by
% the EM-CFD scheme of Li and Lam (2020), through sim_fd_emcfd: the solver's
% sample budget is split into FD_EMCFD_PAIRS independent replications of
% samples/FD_EMCFD_PAIRS samples each (so the cost matches the fixed-step
% central sweep), the first quarter of them, at varied pilot steps, estimates
% the third derivative and the noise variance, and the rest run at the
% MSE-optimal step d* = (sigma^2/(4 n2 B^2))^(1/6). Replication k runs both
% perturbed solves with seed (solver seed + k - 1), i.e. common random numbers
% within a pair and independence across pairs. The step chosen for each
% (station,class) is reported in SENSTABLE.Properties.UserData.step.
%
% SENS is the pfqn_sens struct on the closed exact branch (on the mixed one,
% that of the closed chains on their inflated demands), and empty on the
% open exact branch and on the finite-difference branch. The branch actually
% taken is reported in SENSTABLE.Properties.UserData.method.
%
% Simulation solvers must be run with common random numbers for the difference
% quotient to be meaningful: the same options, and hence the same seed, are
% reused for the base and the perturbed runs. An unset seed is pinned before
% the sweep so that the runs remain paired.

options = struct('method', 'auto', 'step', [], 'scheme', 'forward');
if mod(numel(varargin), 2) ~= 0
    line_error('LINE:input:Argument', mfilename, 'Options must be given as name-value pairs.');
end
for a = 1:2:numel(varargin)
    name = lower(varargin{a});
    if ~isfield(options, name)
        line_error('LINE:input:Option', mfilename, sprintf('Unknown option ''%s''.', varargin{a}));
    end
    options.(name) = varargin{a+1};
end
if ischar(options.method), options.method = lower(options.method); end
if ischar(options.scheme), options.scheme = lower(options.scheme); end
if ~ismember(options.method, {'auto', 'exact', 'fd'})
    line_error('LINE:input:Argument', mfilename, 'The method must be one of ''auto'', ''exact'', ''fd''.');
end
if ~ismember(options.scheme, {'forward', 'central'})
    line_error('LINE:input:Argument', mfilename, 'The scheme must be ''forward'' or ''central''.');
end

sn = self.model.getStruct();
R = sn.nclasses;
queueIndices = find(sn.nodetype == NodeType.Queue);
Mq = numel(queueIndices);

exactAvailable = self.supportsExactSensitivity();
[inScope, scopeMsg] = i_exactScope(sn);
switch options.method
    case 'exact'
        if ~exactAvailable
            line_error('LINE:unsupported:Analysis', mfilename, sprintf(['Exact analytic sensitivities differentiate a ', ...
                'product-form recursion and are available on SolverMVA and SolverNC only; ', ...
                '%s must use ''fd''.'], class(self)));
        end
        if ~inScope
            line_error('LINE:unsupported:Analysis', mfilename, scopeMsg);
        end
        useExact = true;
    case 'fd'
        useExact = false;
    otherwise
        useExact = exactAvailable && inScope;
end

sens = [];
fdStep = [];
if useExact
    [dTput_self, dRespT_self, dQLen_self, dUtil_self, mask, sens] = ...
        i_sensitivityExact(sn, queueIndices, R);
    methodUsed = 'exact';
else
    [dTput_self, dRespT_self, dQLen_self, dUtil_self, mask, stepUsed] = ...
        i_sensitivityFD(self, sn, queueIndices, R, options);
    methodUsed = 'fd';
end

Station = {}; JobClass = {};
dTput = []; dRespT = []; dQLen = []; dUtil = [];
for ist = 1:Mq
    node = queueIndices(ist);
    for r = 1:R
        if ~mask(ist, r), continue; end
        Station{end+1, 1} = sn.nodenames{node}; %#ok<AGROW>
        JobClass{end+1, 1} = sn.classnames{r};   %#ok<AGROW>
        dTput(end+1, 1)  = dTput_self(ist, r);   %#ok<AGROW>
        dRespT(end+1, 1) = dRespT_self(ist, r);  %#ok<AGROW>
        dQLen(end+1, 1)  = dQLen_self(ist, r);   %#ok<AGROW>
        dUtil(end+1, 1)  = dUtil_self(ist, r);   %#ok<AGROW>
        if ~useExact
            fdStep(end+1, 1) = stepUsed(ist, r); %#ok<AGROW>
        end
    end
end

SensTable = table(Station, JobClass, dTput, dRespT, dQLen, dUtil, ...
    'VariableNames', {'Station', 'JobClass', 'dTput_dRate', ...
    'dRespT_dRate', 'dQLen_dRate', 'dUtil_dRate'});
SensTable.Properties.UserData = struct('method', methodUsed, 'step', fdStep);
end

function [inScope, msg] = i_exactScope(sn)
% Scope of the analytic branch: single-server stations (a delay, with infinite
% servers, is allowed), in an open, closed or mixed model. Class switching is
% supported: the branch aggregates classes into chains before differentiating.
inScope = false;
msg = '';
try
    [~, ~, ~, ~, ~, S, ~] = sn_get_product_form_params(sn);
catch
    msg = 'getSensitivityTable could not extract the product-form parameters of this model.';
    return;
end
if any(S(isfinite(S)) > 1)
    msg = 'getSensitivityTable supports single-server stations only.';
    return;
end
inScope = true;
end

function [dTput_self, dRespT_self, dQLen_self, dUtil_self, mask, sens] = ...
    i_sensitivityExact(sn, queueIndices, R)
% Analytic branch: differentiated MVA (closed) or closed-form BCMP (open), both
% evaluated at CHAIN level and then disaggregated back to the classes.
%
% A product-form model is solved per chain, not per class: a chain carries the
% population and the arrival rate, and a class is a share of it. With class
% switching the two differ, the whole chain population sitting on the reference
% class, so the recursion must see the chain demands
%   Dc(i,c) = sum_{r in c} D(i,r),  Nc(c) = sum_{r in c} N(r),  Zc likewise.
% The parameter of the table is still the per-class rate mu(i,r), which enters
% exactly one chain demand, giving the chain rule
%   d(.)/dmu(i,r) = -(D(i,r)/mu(i,r)) d(.)/dDc(i,c).
% The per-class measures are then composed from the chain ones, which is also
% what fixes the visit ratios: a class throughput at a station is X_c*v(i,r) and
% a per-visit response time is Q(i,r)/T(i,r), whereas the chain quantities are
% per chain and per visit-chain respectively.
[lambda, D, Np, Z, ~, ~, ~] = sn_get_product_form_params(sn);
N = sn.njobs;
isOpen = any(isinf(N));
Mq = numel(queueIndices);
C = sn.nchains;

sens = [];
dRespT_self = zeros(Mq, R);
dQLen_self = zeros(Mq, R);
dUtil_self = zeros(Mq, R);
dTput_self = zeros(Mq, R);
mask = false(Mq, R);
rates = zeros(Mq, R);
for ist = 1:Mq
    sIdx = sn.nodeToStation(queueIndices(ist));
    for r = 1:R
        rates(ist, r) = sn.rates(sIdx, r);
        mask(ist, r) = isfinite(rates(ist, r)) && rates(ist, r) > 0 && D(ist, r) > 0;
    end
end

% chainOf(r) is the chain class r belongs to; Dc, Zc, Nc and lambdac aggregate
% the per-class quantities over the classes of each chain.
chainOf = zeros(1, R);
Dc = zeros(Mq, C);
Zc = zeros(1, C);
Nc = zeros(1, C);
lambdac = zeros(1, C);
Zrow = sum(Z, 1);
for c = 1:C
    cls = find(sn.chains(c, :));
    chainOf(cls) = c;
    Dc(:, c) = sum(D(:, cls), 2);
    Zc(c) = sum(Zrow(cls));
    Nc(c) = sum(Np(cls(isfinite(Np(cls)))));
    % a class reached only by class switching has no source rate (NaN): it adds no external arrivals
    lambdac(c) = sum(lambda(cls(~isnan(lambda(cls)))));
end

isMixed = isOpen && any(isfinite(N));
if isMixed
    % ---- mixed branch: differentiated mixed MVA (pfqn_mvamx) ----------
    % The open chains load station i with Uo(i) = sum of their
    % rho(i,r) = lambdac(c)*D(i,r). The closed chains are then solved by MVA
    % on the inflated demands Dt(i,k) = Dc(i,k)/(1-Uo(i)), and an open class
    % sees the closed queue at its arrival instants:
    %   Q(i,r) = rho(i,r)*(1+Qct(i))/(1-Uo(i)),  Qct(i) = sum_k Q(i,k).
    % A closed rate mu(i,r) enters only Dt(i,k) of its own chain, so its chain
    % factor is -D(i,r)/mu(i,r)/(1-Uo(i)); an open rate moves Uo(i), and
    % through it every Dt(i,k) at that station.
    isOpenClass = isinf(N(:)');
    closedChains = [];
    for c = 1:C
        if ~any(isOpenClass(sn.chains(c, :) > 0))
            closedChains(end+1) = c; %#ok<AGROW>
        end
    end
    Ck = numel(closedChains);
    kOf = zeros(1, C);
    kOf(closedChains) = 1:Ck;
    rho = zeros(Mq, R);
    for ist = 1:Mq
        for r = 1:R
            if isOpenClass(r) && D(ist, r) > 0
                rho(ist, r) = lambdac(chainOf(r)) * D(ist, r);
            end
        end
    end
    Uo = sum(rho, 2);
    % An open load at or above 1 leaves the mixed model without a steady
    % state; the inflated demands Dc/(1-Uo) would then be negative or Inf.
    for ist = 1:Mq
        if ~(Uo(ist) < 1)
            line_error('LINE:input:Unstable', mfilename, sprintf(['getSensitivityTable: the open classes ', ...
                'load station %d to %g >= 1; the mixed model is unstable and has no exact sensitivities.'], ist, Uo(ist)));
        end
    end
    Dt = Dc(:, closedChains) ./ repmat(1 - Uo, 1, Ck);
    sens = pfqn_sens(Dt, Nc(closedChains), Zc(closedChains));
    Qct = sum(sens.Q, 2);
    for ist = 1:Mq
        den = 1 - Uo(ist);
        for r = 1:R
            if ~mask(ist, r), continue; end
            c = chainOf(r);
            rate = rates(ist, r);
            Dir = D(ist, r);
            if kOf(c) > 0
                k = kOf(c);
                visits = Dir * rate;
                p = (ist-1)*Ck + k;
                chain = -Dir / rate;          % dDc(i,c)/dmu(i,r)
                chainT = chain / den;         % dDt(i,k)/dmu(i,r)
                Xc = sens.X(k);
                Qc = sens.Q(ist, k);
                dXc = sens.dX(k, p) * chainT;
                dQc = sens.dQ(ist, k, p) * chainT;
                alpha = Dir / Dc(ist, c);
                dalpha = chain * (Dc(ist, c) - Dir) / Dc(ist, c)^2;
                Qir = alpha * Qc;
                dQir = dalpha * Qc + alpha * dQc;
                Tir = Xc * visits;
                dTir = dXc * visits;
                dTput_self(ist, r) = dTir;
                dQLen_self(ist, r) = dQir;
                dUtil_self(ist, r) = dXc * Dir + Xc * chain;
                if Tir > 0
                    dRespT_self(ist, r) = (dQir * Tir - Qir * dTir) / Tir^2;
                end
            else
                drho = -rho(ist, r) / rate;
                dUo = drho;                   % own class only
                % dQct(i)/dmu(i,r), through every inflated demand at station i
                dQct = 0;
                for k2 = 1:Ck
                    c2 = closedChains(k2);
                    if Dc(ist, c2) <= 0, continue; end
                    dDt = Dc(ist, c2) * dUo / den^2;
                    p2 = (ist-1)*Ck + k2;
                    dQct = dQct + sum(sens.dQ(ist, :, p2)) * dDt;
                end
                G = 1 + Qct(ist);
                svct = 1 / rate;
                dsvct = -svct / rate;
                dQLen_self(ist, r)  = drho * G / den + rho(ist, r) * dQct / den ...
                    + rho(ist, r) * G * dUo / den^2;
                dRespT_self(ist, r) = dsvct * G / den + svct * dQct / den ...
                    + svct * G * dUo / den^2;
                dUtil_self(ist, r)  = drho;
                dTput_self(ist, r)  = 0;      % open throughput = lambda*visits (fixed)
            end
        end
    end
elseif ~isOpen
    % ---- closed branch: differentiated MVA at chain level -------------
    sens = pfqn_sens(Dc, Nc, Zc);
    for ist = 1:Mq
        for r = 1:R
            if ~mask(ist, r), continue; end
            c = chainOf(r);
            if Dc(ist, c) <= 0, continue; end
            rate = rates(ist, r);
            Dir = D(ist, r);
            visits = Dir * rate;              % chain-normalized visit ratio
            p = (ist-1)*C + c;
            chain = -Dir / rate;              % dDc(i,c)/dmu(i,r)
            Xc = sens.X(c);
            Qc = sens.Q(ist, c);
            dXc = sens.dX(c, p) * chain;
            dQc = sens.dQ(ist, c, p) * chain;
            % Class share of the chain queue at this station, and its own
            % dependence on the rate.
            alpha = Dir / Dc(ist, c);
            dalpha = chain * (Dc(ist, c) - Dir) / Dc(ist, c)^2;
            Qir = alpha * Qc;
            dQir = dalpha * Qc + alpha * dQc;
            Tir = Xc * visits;
            dTir = dXc * visits;
            dTput_self(ist, r) = dTir;
            dQLen_self(ist, r) = dQir;
            dUtil_self(ist, r) = dXc * Dir + Xc * chain;
            if Tir > 0
                % Per-visit response time by Little's law, R = Q/T.
                dRespT_self(ist, r) = (dQir * Tir - Qir * dTir) / Tir^2;
            end
        end
    end
else
    % ---- open branch: exact closed-form BCMP --------------------------
    % rho(i,r) = lambdac(c)*D(i,r) with c the chain of r; U(i) = sum_r rho(i,r).
    % The stations decouple, so only the own service rate mu(i,r) moves the
    % measures at (i,r). The throughput T(i,r) = lambdac(c)*v(i,r) is fixed by
    % the arrival rate, hence its rate derivative is exactly zero.
    rho = zeros(Mq, R);
    for ist = 1:Mq
        for r = 1:R
            if D(ist, r) > 0
                rho(ist, r) = lambdac(chainOf(r)) * D(ist, r);
            end
        end
    end
    Ui = sum(rho, 2);
    for ist = 1:Mq
        denom = 1 - Ui(ist);
        for r = 1:R
            if ~mask(ist, r), continue; end
            rate = rates(ist, r);
            svct = 1 / rate;                  % per-visit service time
            drho = -rho(ist, r) / rate;
            dU = drho;                        % own class only
            dsvct = -svct / rate;
            dRespT_self(ist, r) = (dsvct * denom + svct * dU) / denom^2;
            dQLen_self(ist, r)  = (drho * denom + rho(ist, r) * dU) / denom^2;
            dUtil_self(ist, r)  = drho;
            dTput_self(ist, r)  = 0;   % open throughput = lambda*visits (fixed)
        end
    end
end
end

function [dTput_self, dRespT_self, dQLen_self, dUtil_self, mask, stepUsed] = ...
    i_sensitivityFD(self, sn, queueIndices, R, options)
% Finite-difference branch: re-run the calling solver on rate-perturbed copies
% of the model. The perturbation is a pure time scaling of the service process,
% so the shape of the distribution, and in particular its SCV, is preserved and
% only the rate moves.
Mq = numel(queueIndices);
central = strcmp(options.scheme, 'central');
% A simulator differenced centrally with no step given takes the tuned step.
tuned = central && isempty(options.step) && i_isSimulation(self);

h = options.step;
if isempty(h)
    if i_isSimulation(self)
        h = 1e-2;
    else
        h = 1e-4;
    end
end
if ~isnumeric(h) || ~isscalar(h) || ~isfinite(h) || h <= 0 || h >= 1
    line_error('LINE:input:Argument', mfilename, 'The finite-difference step must be a scalar in (0,1).');
end
if i_isSimulation(self)
    % Common random numbers: the base and perturbed runs must share a seed,
    % otherwise the difference quotient measures Monte Carlo noise.
    if ~isfield(self.options, 'seed') || isempty(self.options.seed) || ...
            ~isfinite(self.options.seed)
        self.options.seed = 23000;
    end
end

mask = false(Mq, R);
visited = i_visitMask(sn);
for ist = 1:Mq
    sIdx = sn.nodeToStation(queueIndices(ist));
    for r = 1:R
        rate = sn.rates(sIdx, r);
        mask(ist, r) = isfinite(rate) && rate > 0 && visited(sIdx, r);
    end
end

dRespT_self = zeros(Mq, R);
dQLen_self = zeros(Mq, R);
dUtil_self = zeros(Mq, R);
dTput_self = zeros(Mq, R);
stepUsed = h * ones(Mq, R);

if tuned
    [dTput_self, dRespT_self, dQLen_self, dUtil_self, stepUsed] = ...
        i_sensitivityTuned(self, sn, queueIndices, R, mask);
    return;
end

[Q0, U0, R0, T0] = i_solveOnce(self);

for ist = 1:Mq
    sIdx = sn.nodeToStation(queueIndices(ist));
    station = self.model.stations{sIdx};
    for r = 1:R
        if ~mask(ist, r), continue; end
        jobclass = self.model.classes{r};
        rate = sn.rates(sIdx, r);
        base = station.getService(jobclass);
        restore = onCleanup(@() i_restoreService(self.model, station, jobclass, base));

        i_setService(self.model, station, jobclass, dist_scale_rate(base, 1 + h));
        [Qp, Up, Rp, Tp] = i_solveOnce(self);

        if central
            i_setService(self.model, station, jobclass, dist_scale_rate(base, 1 - h));
            [Qm, Um, Rm, Tm] = i_solveOnce(self);
            denom = 2 * rate * h;
        else
            Qm = Q0; Um = U0; Rm = R0; Tm = T0;
            denom = rate * h;
        end

        dTput_self(ist, r)  = (Tp(sIdx, r) - Tm(sIdx, r)) / denom;
        dRespT_self(ist, r) = (Rp(sIdx, r) - Rm(sIdx, r)) / denom;
        dQLen_self(ist, r)  = (Qp(sIdx, r) - Qm(sIdx, r)) / denom;
        dUtil_self(ist, r)  = (Up(sIdx, r) - Um(sIdx, r)) / denom;

        clear restore;   % restores the unperturbed service process
    end
end
end

function [dTput_self, dRespT_self, dQLen_self, dUtil_self, stepUsed] = ...
    i_sensitivityTuned(self, sn, queueIndices, R, mask)
% Central differences of a simulator at the EM-CFD step of Li and Lam (2020),
% see sim_fd_emcfd. The differentiation variable is the relative rate
% perturbation x, mu -> mu*(1+x), so d(.)/dmu = f'(0)/mu; the pilot law and the
% step bounds are therefore unit-free. The sample budget of the fixed-step
% central sweep (two solves of options.samples each) is split evenly over the
% FD_EMCFD_PAIRS pairs.
FD_EMCFD_PAIRS = 32;
FD_EMCFD_LAMBDA = 0.25;
Mq = numel(queueIndices);
dRespT_self = zeros(Mq, R);
dQLen_self = zeros(Mq, R);
dUtil_self = zeros(Mq, R);
dTput_self = zeros(Mq, R);
stepUsed = zeros(Mq, R);
baseOptions = self.options;
seed0 = baseOptions.seed;
repSamples = max(1, ceil(baseOptions.samples / FD_EMCFD_PAIRS));
for ist = 1:Mq
    sIdx = sn.nodeToStation(queueIndices(ist));
    station = self.model.stations{sIdx};
    for r = 1:R
        if ~mask(ist, r), continue; end
        jobclass = self.model.classes{r};
        rate = sn.rates(sIdx, r);
        base = station.getService(jobclass);
        restore = onCleanup(@() i_restoreService(self.model, station, jobclass, base));
        fhat = @(x, k) i_solveScaled(self, station, jobclass, base, x, ...
            sIdx, r, baseOptions, seed0 + k - 1, repSamples);
        [g, info] = sim_fd_emcfd(fhat, 0, FD_EMCFD_PAIRS, 'lambda', FD_EMCFD_LAMBDA, ...
            'pilotScale', 0.1, 'minStep', 1e-4, 'maxStep', 0.5);
        dTput_self(ist, r)  = g(1) / rate;
        dRespT_self(ist, r) = g(2) / rate;
        dQLen_self(ist, r)  = g(3) / rate;
        dUtil_self(ist, r)  = g(4) / rate;
        stepUsed(ist, r) = info.delta;
        clear restore;   % restores the unperturbed service process
    end
end
end

function v = i_solveScaled(self, station, jobclass, base, x, sIdx, r, baseOptions, seed, samples)
% One replication of the (station,class) metrics with the service rate scaled
% by (1+x), under the given seed and sample count.
i_setService(self.model, station, jobclass, dist_scale_rate(base, 1 + x));
opts = baseOptions;
opts.seed = seed;
opts.samples = samples;
solver = feval(class(self), self.model, opts);
[QN, UN, RN, TN] = solver.getAvg();
v = [TN(sIdx, r), RN(sIdx, r), QN(sIdx, r), UN(sIdx, r)];
end

function [QN, UN, RN, TN] = i_solveOnce(self)
% Solve with a fresh instance of the calling solver class, carrying its options
% over so that seeds, tolerances and method selection are those of the caller.
% A fresh instance is used because a solver caches its results, and reset()
% alone would not discard a warm start.
solver = feval(class(self), self.model, self.options);
[QN, UN, RN, TN] = solver.getAvg();
end

function i_setService(model, station, jobclass, distrib)
station.setService(jobclass, distrib);
model.refreshProcesses();
end

function i_restoreService(model, station, jobclass, distrib)
station.setService(jobclass, distrib);
model.refreshProcesses();
end

function tf = i_isSimulation(self)
tf = ismember(class(self), {'SolverSSA', 'SolverJMT', 'SolverLDES'});
end

function visited = i_visitMask(sn)
% A (nstations x nclasses) mask of the station-class pairs that carry visits,
% used in place of the demand matrix, which a non-product-form model may not
% admit.
visited = false(sn.nstations, sn.nclasses);
for c = 1:sn.nchains
    V = sn.visits{c};
    if isempty(V), continue; end
    visited = visited | (V > GlobalConstants.Zero);
end
end
