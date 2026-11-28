function varargout = solver_env_statevec_analyzer(self, phase, it, e)
% SOLVER_ENV_STATEVEC_ANALYZER  Full state-vector coupling for SolverENV.
%
% Alternative to the mean-field analyzer (solver_env_meanfield_analyzer). Instead
% of collapsing each stage to marginal mean queue lengths and re-seeding the
% next stage with initFromMarginal, this analyzer carries the entire state
% probability vector across environment switches and propagates it with the
% CTMC transient (matrix-exponential action) on the per-stage generator.
%
% For each stage e with infinitesimal generator Q_e (supplied by a SolverCTMC
% inner solver) and entry distribution pi_enter{e}, one iteration solves the
% sojourn in closed form on the joint chain of the stage state and the phase of
% the holding-time MMAP holdTime{e} (resolvent for an exponential sojourn,
% Kronecker solve for a PH/Erlang one, ctmc_timeaverage for a deterministic
% one), giving:
%   - the exit distribution toward each destination h, pi_exit{e}{h}: the law
%     at the switch epoch, conditioned on the switch going to h;
%   - the sojourn time-average distribution pi_timeavg{e}, used in the
%     environment-averaged blend.
% No inner-solver timespan is read.
% Entry distributions are chained as
%   pi_enter{e} = sum_h probOrig(h,e) * resetStateFun{h,e}(pi_exit{h}{e}),
% renormalised, and iterated to an L1 fixed point. The blend reuses the
% discipline-aware CTMC marginal mapping (solver_ctmc_avg_from_pi).
%
% With a Markovian environment this coupling is exact: it is the stationary
% equation of the joint (stage, sojourn phase, state) chain. It is what
% options.method='default' resolves to when every stage is a flat Network
% solved by SolverCTMC (SolverENV.init, see _kb/06-solver-catalog.md), because
% the mean-field coupling has to round each entry marginal to an integer state
% for such a stage and loses mass between stages.
%
% Backend: a SolverCTMC inner solver (explicit enumerated generator and state
% space), or SolverMAM (level-dependent QBD blocks flattened to a generator).
%
% Phase dispatch (called by the SolverENV EnsembleSolver hooks):
%   'pre'       pre_(self,it)            -> []
%   'analyze'   analyze_(self,it,e)      -> [results_e, runtime]
%   'post'      post_(self,it)           -> []
%   'finish'    finish_(self)            -> []
%   'converged' converged_(self,it)      -> bool
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

switch phase
    case 'pre'
        pre_(self, it);
    case 'analyze'
        [varargout{1}, varargout{2}] = analyze_(self, it, e);
    case 'post'
        post_(self, it);
    case 'finish'
        finish_(self);
    case 'converged'
        varargout{1} = converged_(self, it);
    otherwise
        line_error('LINE:internal:Invariant', mfilename, sprintf('Unknown statevec-analyzer phase: %s', phase));
end
end

% -------------------------------------------------------------------------
function pre_(self, it)
% Build the per-stage generator, state space and metric-mapping data once,
% and initialise the per-stage entry distributions.
if it ~= 1
    return
end
E = self.getNumberOfModels;
self.Qgen        = cell(1, E);
self.SS          = cell(1, E);
self.SSaggr      = cell(1, E);
self.statevecData = cell(1, E);
self.piEnter     = cell(1, E);
self.piExitDest  = cell(1, E);
self.piTimeAvg   = cell(1, E);

for e = 1:E
    solver_e = self.solvers{e};
    opts_e = solver_e.getOptions;
    % No horizon is needed: every sojourn is solved in closed form in analyze_
    % (resolvent, Kronecker solve or fixed-time exponential), so the inner
    % solver's timespan is not read and [0,Inf] is as good as [0,T].
    if self.envObj.isSemiMarkovStage(e) || self.envObj.isAbsorbingStage(e)
        line_error('LINE:unsupported:SemiMarkov', mfilename, sprintf(['The statevec analyzer needs a ' ...
            'Markovian (MAP) holding time at stage %d; a semi-Markov stage is solved by method=''smp''.'], e));
    end
    if isa(solver_e, 'SolverCTMC')
        % CTMC backend: explicit enumerated generator + state space.
        [Q, SSp, SSaggr, ~, arvRates, depRates, sn_e] = solver_ctmc(self.sn{e}, opts_e);
        self.SS{e}     = SSp;
        self.SSaggr{e} = SSaggr;
        self.statevecData{e} = struct('backend', 'ctmc', 'arvRates', arvRates, ...
            'depRates', depRates, 'sn', sn_e, 'options', opts_e);
    elseif isa(solver_e, 'SolverMAM')
        % MAM backend: level-dependent QBD blocks flattened to a generator.
        % see _kb/06-solver-catalog.md for rationale
        [~, ~, ~, ~, ~, ~, ~, ld] = solver_mam_ldqbd(self.sn{e}, opts_e);
        [Q, levelOf] = solver_mam_ldqbd_flatten(ld);
        self.SS{e}     = [];
        self.SSaggr{e} = [];
        self.statevecData{e} = struct('backend', 'mam', 'ld', ld, ...
            'levelOf', levelOf, 'options', opts_e);
    else
        line_error('LINE:unsupported:Structure', mfilename, sprintf(['The statevec analyzer requires a SolverCTMC or SolverMAM ' ...
            'inner solver, but environment stage %d uses %s.'], e, class(solver_e)));
    end
    self.Qgen{e} = Q;
end

% Warm start. A stage's OWN stationary distribution is not a usable seed here:
% a stage that is individually unstable or critical (arrival rate >= its own
% service rate) has no stationary law at all, and ctmc_solve_reducible then
% returns the stationary law of the TRUNCATED generator, which piles mass
% against the truncation wall and whose mean grows linearly with the cutoff
% (for a critical M/M/1 truncated at N it is uniform, with mean N/2).
%
% The fixed point chained in post_ is exact -- it is the stationary equation of
% the joint (queue,stage) chain, phi_e = (sum_h phi_h q_{he}) (s_e I - Q_e)^-1 --
% and it does contract to the right answer from that seed, but the number of
% sweeps needed grows with the cutoff. At a finite iter_max the reported result
% therefore drifts further from the truth as the cutoff is RAISED, i.e. the
% natural user response to a suspect number makes it worse.
%
% Seed instead from the environment-averaged generator sum_e probEnv(e)*Q_e.
% That generator is positive recurrent exactly when the model is stable on
% average, which is the regime in which the answer exists, so its stationary
% law is cutoff-independent and the sweep count no longer tracks the cutoff.
% Averaging needs one common state space; when the stages differ in size
% (resetStateFun is what bridges them) fall back to the per-stage law, which
% remains the best available seed and is no worse than before.
dims = zeros(1, E);
for e = 1:E
    dims(e) = size(self.Qgen{e}, 1);
end
piShared = [];
if E > 1 && all(dims == dims(1))
    w = self.envObj.probEnv;
    w = w(:)';
    if numel(w) ~= E || any(~isfinite(w)) || sum(w) <= 0
        w = ones(1, E) / E; % stage probabilities unavailable: weight stages equally
    else
        w = w / sum(w);
    end
    Qbar = sparse(dims(1), dims(1));
    for e = 1:E
        Qbar = Qbar + w(e) * sparse(self.Qgen{e});
    end
    piShared = normalizePi_(ctmc_solve_reducible(Qbar));
end
for e = 1:E
    if isempty(piShared)
        self.piEnter{e} = normalizePi_(ctmc_solve_reducible(self.Qgen{e}));
    else
        self.piEnter{e} = piShared;
    end
end
self.piEnterPrev = self.piEnter;
end

% -------------------------------------------------------------------------
function pi0 = normalizePi_(pi0)
% Coerce a solver output into a probability row vector.
pi0 = pi0(:)';
pi0(pi0 < 0) = 0;
if sum(pi0) > 0
    pi0 = pi0 / sum(pi0);
end
end

% -------------------------------------------------------------------------
function [results_e, runtime] = analyze_(self, it, e)
% Propagate the entry distribution of stage e through its sojourn and store
% the per-destination exit distributions and the sojourn-end distribution.
results_e = struct();
results_e.statevec = struct('ok', false);
T0 = tic;

E = self.getNumberOfModels;
Q  = self.Qgen{e};
data = self.statevecData{e};

pi0 = self.piEnter{e}(:)';

% Deterministic sojourn option (off by default): exit is pi0*exp(Q*d_e), same
% toward every destination. see _kb/06-solver-catalog.md for rationale
if isfield(self.options,'sojourn') && strcmpi(self.options.sojourn,'deterministic')
    d_e = max(map_mean(self.envObj.holdTime{e}), eps);
    % Exact deterministic sojourn via uniformization: the exit is pi0*exp(Q*d_e)
    % and the blend uses the time-average (1/d_e) * \int_0^{d_e} exp(Q t) dt.
    [piAvg, piEx] = ctmc_timeaverage(pi0, Q, d_e);
    piExit_e = cell(1, E);
    for h = 1:E
        if self.E0(e, h) > 0
            piExit_e{h} = piEx;
        else
            piExit_e{h} = [];
        end
    end
    self.piExitDest{e} = piExit_e;
    self.piTimeAvg{e}  = piAvg;
    results_e.statevec.ok = true;
    runtime = toc(T0);
    return
end

% Exponential environment sojourn: exit equals the time-average via the
% resolvent s*pi*(sI-Q)^{-1}. see _kb/06-solver-catalog.md for rationale
expSojourn = true;
for h = 1:E
    if self.E0(e, h) > 0 && ~isa(self.envObj.env{e, h}, 'Exp')
        expSojourn = false;
        break
    end
end
if expSojourn
    s_e = sum(self.E0(e, :));            % sojourn ~ Exp(s_e)
    d = size(Q, 1);
    piRes = s_e * (pi0 / (s_e * speye(d) - sparse(Q)));
    piExit_e = cell(1, E);
    for h = 1:E
        if self.E0(e, h) > 0
            piExit_e{h} = piRes;
        else
            piExit_e{h} = [];
        end
    end
    self.piExitDest{e} = piExit_e;
    self.piTimeAvg{e}  = piRes;
    results_e.statevec.ok = true;
    runtime = toc(T0);
    return
end

% General Markovian (PH/Erlang) sojourn, solved EXACTLY on the joint chain of
% the stage state and the phase of the holding-time MMAP
% holdTime{e} = {D0h, D1h, D1h_1, ..., D1h_E} (mark h = switch to stage h).
% While in stage e the joint generator is Q (+) D0h, entered at pi0 (x) alpha,
% alpha the phase law a fresh sojourn starts in. Then
%   x = (pi0 (x) alpha) * (-(Q (+) D0h))^-1
% is the expected time spent in each joint state over one sojourn, so
%   time average   = x (I (x) 1)         / E[sojourn]
%   exit toward h  = x (I (x) D1h_h 1)   / P(next stage is h).
% The time average is the law the stage REPORTS: a sojourn-weighted mean, not
% the law at the exit epoch, which an exit-CDF weight gives (the two agree only
% for an exponential sojourn). The exit law per destination is what post_
% hands on, conditioned on the mark, so competing non-exponential clocks are
% exact as well. see _kb/06-solver-catalog.md for rationale
H = self.envObj.holdTime{e};
D0h = full(H{1});
D1h = full(H{2});
p = size(D0h, 1);
alpha = map_pie({D0h, D1h});
alpha = alpha(:)';
d = size(Q, 1);
A = -(kron(sparse(Q), speye(p)) + kron(speye(d), sparse(D0h)));
x = kron(pi0, alpha) / A;
X = reshape(x, p, d)';                   % X(i,j): state i, phase j
self.piTimeAvg{e} = normalizePi_(sum(X, 2)');
piExit_e = cell(1, E);
for h = 1:E
    if self.E0(e, h) > 0
        exit_h = (X * (full(H{2+h}) * ones(p, 1)))';
        if sum(exit_h) > 0
            piExit_e{h} = normalizePi_(exit_h);
        else
            piExit_e{h} = [];
        end
    else
        piExit_e{h} = [];
    end
end
self.piExitDest{e} = piExit_e;

results_e.statevec.ok = true;
runtime = toc(T0);
end

% -------------------------------------------------------------------------
function post_(self, it)
% Chain the entry distributions: carry each stage's exit distributions into
% the stages they feed, weighted by the origin probabilities probOrig.
E = self.getNumberOfModels;
self.piEnterPrev = self.piEnter;
piEnterNew = cell(1, E);

for e = 1:E
    nstates_e = size(self.Qgen{e}, 1);
    acc = zeros(1, nstates_e);
    wsum = 0;
    for h = 1:E
        po = self.envObj.probOrig(h, e);
        if po > 0 && ~isempty(self.piExitDest{h}) && ~isempty(self.piExitDest{h}{e})
            pex = self.resetStateFun{h, e}(self.piExitDest{h}{e});
            pex = pex(:)';
            if numel(pex) ~= nstates_e
                line_error('LINE:input:Model', mfilename, sprintf(['resetStateFun{%d,%d} returned a %d-element vector but ' ...
                    'stage %d has %d states. Supply a resetStateFun{%d,%d} that maps the state space of ' ...
                    'stage %d onto that of stage %d.'], h, e, numel(pex), e, nstates_e, h, e, h, e));
            end
            acc = acc + po * pex;
            wsum = wsum + po;
        end
    end
    if wsum > 0
        acc = acc / wsum;
    else
        acc = self.piEnter{e}; % no inflow this cycle: retain the current estimate
    end
    acc(acc < 0) = 0;
    s = sum(acc);
    if s > 0
        acc = acc / s;
    end
    piEnterNew{e} = acc;
end
self.piEnter = piEnterNew;
end

% -------------------------------------------------------------------------
function bool = converged_(self, it)
% Converged when the max L1 change across all entry distributions over a full
% cycle falls below iter_tol.
bool = false;
if it < 1 || isempty(self.piEnterPrev) || isempty(self.piEnter)
    return
end
E = self.getNumberOfModels;
l1 = 0;
for e = 1:E
    a = self.piEnter{e};
    b = self.piEnterPrev{e};
    if isempty(a) || isempty(b) || numel(a) ~= numel(b)
        return
    end
    l1 = max(l1, sum(abs(a(:) - b(:))));
end
if isnan(l1) || isinf(l1)
    return
end
if l1 < self.options.iter_tol
    bool = true;
    line_debug('ENV statevec converged: iteration %d, max L1 entry change %e < iter_tol %e', ...
        it, l1, self.options.iter_tol);
end
end

% -------------------------------------------------------------------------
function finish_(self)
% Environment-averaged blend: map each stage's sojourn-end distribution to
% marginal metrics and weight by the stage probability probEnv.
E = self.getNumberOfModels;
M = self.ensemble{1}.getNumberOfStations;
K = self.ensemble{1}.getNumberOfClasses;

Qval = zeros(M, K);
Uval = zeros(M, K);
Tval = zeros(M, K);

for e = 1:E
    piF = self.piTimeAvg{e};
    if isempty(piF)
        continue
    end
    data = self.statevecData{e};
    if strcmp(data.backend, 'mam')
        [QN, UN, ~, TN] = solver_mam_ldqbd_avg(data.ld, piF, data.levelOf);
    else
        [QN, UN, ~, TN] = solver_ctmc_avg_from_pi(data.sn, piF, self.SS{e}, ...
            self.SSaggr{e}, data.arvRates, data.depRates);
    end
    Qval = Qval + self.envObj.probEnv(e) * QN;
    Uval = Uval + self.envObj.probEnv(e) * UN;
    Tval = Tval + self.envObj.probEnv(e) * TN;
end

self.result.Avg.Q = Qval;
self.result.Avg.U = Uval;
self.result.Avg.T = Tval;

% Environment-blended cache hit/miss ratios written onto the stage-1 reference
% model. see _kb/06-solver-catalog.md for rationale
aggregateCacheBlend_(self, E, K);
end

% -------------------------------------------------------------------------
function aggregateCacheBlend_(self, E, K)
if strcmp(self.statevecData{1}.backend, 'mam')
    return % MAM backend has no enumerated cache state
end
sn1 = self.statevecData{1}.sn;
if ~isfield(sn1, 'nstateful')
    return
end
cacheStateful = [];
for isf = 1:sn1.nstateful
    ind = sn1.statefulToNode(isf);
    if sn1.nodetype(ind) == NodeType.Cache
        cacheStateful(end+1) = isf; %#ok<AGROW>
    end
end
if isempty(cacheStateful)
    return
end
for isf = cacheStateful
    hitT = zeros(1, K); missT = zeros(1, K); dhitT = zeros(1, K);
    anyDelayed = false;
    for e = 1:E
        piF = self.piTimeAvg{e};
        if isempty(piF); continue; end
        pv = piF(:); pv(pv < 0) = 0;
        if sum(pv) > 0; pv = pv / sum(pv); end
        dr = self.statevecData{e}.depRates;
        sne = self.statevecData{e}.sn;
        np = sne.nodeparam{sne.statefulToNode(isf)};
        w = self.envObj.probEnv(e);
        % Delayed hits depart in the HIT class, so the hit-class departure rate
        % is (true hits + delayed hits) and the exact transition reward splits
        % it. Only the CTMC backend enumerates the generator this needs.
        dRate = [];
        if strcmp(self.statevecData{e}.backend, 'ctmc') && ~isempty(self.SS{e})
            dRate = cache_delayed_hit_rate(sne, isf, self.Qgen{e}, self.SS{e}, pv);
        end
        for k = 1:K
            if length(np.hitclass) >= k
                h = np.hitclass(k); mcl = np.missclass(k);
                if h > 0 && mcl > 0
                    hitRate = pv' * dr(:, isf, h);
                    dk = 0;
                    if ~isempty(dRate) && numel(dRate) >= k
                        dk = min(dRate(k), hitRate);
                    end
                    if dk > 0; anyDelayed = true; end
                    hitT(k)  = hitT(k)  + w * (hitRate - dk);
                    dhitT(k) = dhitT(k) + w * dk;
                    missT(k) = missT(k) + w * (pv' * dr(:, isf, mcl));
                end
            end
        end
    end
    hitprob = NaN(1, K); missprob = NaN(1, K); dhitprob = NaN(1, K);
    for k = 1:K
        tot = hitT(k) + missT(k) + dhitT(k);
        if tot > 0
            hitprob(k)  = hitT(k) / tot;
            missprob(k) = missT(k) / tot;
            dhitprob(k) = dhitT(k) / tot;
        end
    end
    node = self.ensemble{1}.getNodeByIndex(sn1.statefulToNode(isf));
    node.setResultHitProb(hitprob);
    node.setResultMissProb(missprob);
    if anyDelayed
        node.setResultDelayedHitProb(dhitprob);
    end
end
end
