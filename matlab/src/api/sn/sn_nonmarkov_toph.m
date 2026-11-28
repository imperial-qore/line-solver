function sn = sn_nonmarkov_toph(sn, options)
% SN = SN_NONMARKOV_TOPH(SN, OPTIONS)
% Convert non-Markovian distributions to PH using specified approximation method
%
% Scans all service and arrival processes in the network
% structure and converts non-Markovian distributions to Markovian Arrival
% Processes (MAPs) using the specified approximation method.
%
% Input:
%   sn: Network structure from getStruct()
%   options: Solver options structure with fields:
%       - config.nonmkv: Method for conversion ('none', 'bernstein')
%       - config.nonmkvorder: Number of phases for approximation (default 20)
%
% Output:
%   sn: Updated network structure with converted processes
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

% Get non-Markovian conversion method from options (default 'bernstein')
if isfield(options, 'config') && isfield(options.config, 'nonmkv')
    nonmkvMethod = options.config.nonmkv;
else
    nonmkvMethod = 'bernstein';
end

% If method is 'none', return without any conversion
if strcmpi(nonmkvMethod, 'none')
    return;
end

% Get number of phases from options (default 20)
if isfield(options, 'config') && isfield(options.config, 'nonmkvorder')
    nPhases = options.config.nonmkvorder;
else
    nPhases = 20;
end

% Family used when a concrete distribution has to be replaced by a Markovian
% surrogate: 'cme' fits a concentrated matrix exponential plus an exponential
% tail, 'ph' keeps the Erlang/Bernstein phase-type, 'hyperexp' fits a mixture of
% exponentials to the ccdf ITSELF across decades of time scale
% (HYPEREXP_FIT_LONGTAIL, Feldmann and Whitt 1998), which is the only one of the
% three that says anything about a LONG TAIL: a Pareto with tail index below 2
% has no finite variance, so a two-moment fit does not exist at all, and even
% where the moments are finite they say nothing about the several orders of
% magnitude over which such a law acts. At a budget of nPhases the ME
% reaches an SCV of O(1/nPhases^2) where the Erlang stops at 1/nPhases, and it
% matches the first two moments EXACTLY, which is what makes an M/G/1 mean come
% out right. 'cme' is the default; SSA, Fluid and JMT pass 'ph' because they
% cannot consume a matrix exponential.
if isfield(options, 'config') && isfield(options.config, 'phfit')
    phfit = lower(options.config.phfit);
else
    phfit = 'cme';
end

% Check if we should preserve deterministic distributions for exact MAP/D/c analysis
if isfield(options, 'config') && isfield(options.config, 'preserveDet')
    preserveDet = options.config.preserveDet;
else
    preserveDet = false;
end

% Markovian ProcessType IDs (no conversion needed)
markovianTypes = [ProcessType.EXP, ProcessType.ERLANG, ProcessType.HYPEREXP, ...
                  ProcessType.PH, ProcessType.APH, ProcessType.MAP, ...
                  ProcessType.DMAP, ProcessType.MMAP, ProcessType.MPH, ...
                  ... % a BMAP is Markovian (batch blocks over one modulating
                  ... % chain); refitting it to a PH collapsed every batch to one job
                  ProcessType.BMAP, ...
                  ProcessType.ME, ProcessType.RAP, ...
                  ProcessType.COXIAN, ProcessType.COX2, ProcessType.MMPP2, ...
                  ProcessType.IMMEDIATE, ProcessType.DISABLED];

M = sn.nstations;
K = sn.nclasses;

for ist = 1:M
    for r = 1:K
        procType = sn.procid(ist, r);

        % Skip if procType is NaN (e.g., for Transition nodes in SPNs)
        if isnan(procType)
            continue;
        end

        % Skip if already Markovian, disabled, or immediate
        if any(procType == markovianTypes)
            continue;
        end

        % see _kb/04-networkstruct.md (api/sn derived-field helpers) for rationale
        if procType == ProcessType.NHPP || procType == ProcessType.MAPT || procType == ProcessType.PHT ...
                || procType == ProcessType.NNPP || ProcessType.isMarkedSchedule(procType)
            continue;
        end

        % Non-Markovian: need conversion (unless preserveDet for Det)
        distName = ProcessType.toText(procType);
        targetMean = 1 / sn.rates(ist, r);

        % Check if we should skip Det conversion for exact MAP/D/c analysis
        if procType == ProcessType.DET && preserveDet
            % Skip Det - will be handled by exact MAP/D/c solver
            continue;
        end

        % Issue warning for distributions that will be converted
        line_warning(mfilename, ...
            'Distribution %s at station %d class %d is non-Markovian and will be converted to PH (%d phases).\n', ...
            distName, ist, r, nPhases);

        % Get PDF based on distribution type and stored parameters
        origProc = sn.proc{ist}{r};
        ccdf_func = [];   % set only by the families with a closed-form tail
        if iscell(origProc) && ~isempty(origProc)
            % refreshProcessRepresentations has already replaced the raw
            % parameters with the Erlang carrier of convertToMAP, so the shape
            % parameters are gone from sn.proc. Every two-parameter family below
            % is pinned down by its mean and SCV, which sn keeps, so the
            % parameters are rebuilt from them in the getProcess order the
            % switch reads. This is done WHATEVER the size of the carrier: at
            % SCV >= 1 convertToMAP returns ONE phase, {-lambda, lambda}, and a
            % test on ~isscalar let that pair through as shape and scale, so a
            % Weibull or Pareto of SCV 2 was fitted from a pdf of negative shape
            % and came back as a 20-phase surrogate of SCV 0.05.
            origProc = rawParamsFromMoments(procType, targetMean, sn.scv(ist,r), origProc);
        end

        switch procType
            case ProcessType.GAMMA
                shape = origProc{1};
                scale = origProc{2};
                pdf_func = @(x) gampdf(x, shape, scale);
                ccdf_func = @(x) 1 - gamcdf(x, shape, scale);

            case ProcessType.WEIBULL
                shape_param = origProc{1};  % r
                scale_param = origProc{2};  % alpha
                pdf_func = @(x) wblpdf(x, scale_param, shape_param);
                ccdf_func = @(x) exp(-(x/scale_param).^shape_param);

            case ProcessType.LOGNORMAL
                mu = origProc{1};
                sigma = origProc{2};
                pdf_func = @(x) lognpdf(x, mu, sigma);
                ccdf_func = @(x) 1 - logncdf(x, mu, sigma);

            case ProcessType.LOGLOGISTIC
                % Stored order matches LogLogistic.getProcess: {beta, alpha}
                betaLL = origProc{1};
                alphaLL = origProc{2};
                pdf_func = @(x) (betaLL/alphaLL) .* (x/alphaLL).^(betaLL-1) ./ (1 + (x/alphaLL).^betaLL).^2;
                ccdf_func = @(x) 1 ./ (1 + (max(x,0)/alphaLL).^betaLL);
                % A Bernstein fit of 20 phases cannot carry the power-law tail:
                % at beta 2.5 (SCV 1.45) it lost a quarter of the M/G/1 queue
                % (CTMC 0.533, SSA 0.523 against Pollaczek-Khinchine 0.715). With
                % a finite SCV >= 1 a two-moment APH (a genuine phase type, so
                % SSA can walk it) matches mean and SCV exactly and hence the
                % P-K mean; with an infinite SCV (beta <= 2) the long-tail
                % hyperexponential fit of the closed-form ccdf is used.
                scvLL = sn.scv(ist,r);
                if isfinite(targetMean) && targetMean > 0 && ~strcmp(phfit,'hyperexp')
                    if isfinite(scvLL) && scvLL >= 1
                        fitted = APH.fitMeanAndSCV(targetMean, scvLL);
                        MAP = fitted.getProcess();
                        sn = updateSnForMAP(sn, ist, r, MAP, size(MAP{1},1));
                        continue;
                    elseif ~isfinite(scvLL)
                        [MAP, actualPh] = fitLongTailSurrogate(ccdf_func, targetMean);
                        if ~isempty(MAP)
                            sn = updateSnForMAP(sn, ist, r, MAP, actualPh);
                            continue;
                        end
                    end
                end

            case ProcessType.PARETO
                shape_param = origProc{1};  % alpha
                scale_param = origProc{2};  % k (minimum value)
                % Pareto PDF: alpha * k^alpha / x^(alpha+1) for x >= k
                pdf_func = @(x) (x >= scale_param) .* shape_param .* scale_param.^shape_param ./ x.^(shape_param + 1);
                ccdf_func = @(x) min(1, (scale_param./max(x, scale_param)).^shape_param);

            case ProcessType.UNIFORM
                minVal = origProc{1};
                maxVal = origProc{2};
                pdf_func = @(x) (x >= minVal & x <= maxVal) / (maxVal - minVal);

            case ProcessType.DET
                % Deterministic: ERLANG ONLY, never the CME fitter, whatever
                % phfit asks for. A concentrated ME matches the first two
                % moments far better (SCV 5.7e-3 against Erlang-20's 0.05) but
                % is not a Markovian generator: its off-diagonal entries are not
                % rates, so a CTMC built from it does not describe the model.
                % Measured on test_OQN_DM1 (Det(1) arrivals, Exp(2) service, so
                % rho = 0.5): the CME surrogate reported U = 0.993 and a
                % departure rate of 2.0 against a mean interarrival of 1.0,
                % where JMT gives 0.497, LDES 0.502 and the golden 0.500.
                % Moment fidelity is worthless if the process is not legal.
                [MAP, actualPh] = deal(map_erlang(targetMean, nPhases), nPhases);
                sn = updateSnForMAP(sn, ist, r, MAP, actualPh);
                continue;

            case ProcessType.MASSATORIGIN
                % An atom at zero has no density for the Bernstein fit to read,
                % and its SCV is above one whenever the inner law is not too
                % concentrated, where the Erlang of the generic fallback cannot
                % follow. A two-moment APH matches mean and SCV exactly, so it
                % reproduces the Pollaczek-Khinchine mean that MVA and MAM use.
                fitted = APH.fitMeanAndSCV(targetMean, sn.scv(ist,r));
                MAP = fitted.getProcess();
                sn = updateSnForMAP(sn, ist, r, MAP, size(MAP{1},1));
                continue;

            otherwise
                % Generic fallback: same concentrated surrogate as the Det branch.
                [MAP, actualPh] = fitConcentratedSurrogate(targetMean, sn.scv(ist,r), nPhases, phfit);
                sn = updateSnForMAP(sn, ist, r, MAP, actualPh);
                continue;
        end

        % A concentrated ME matching the first two moments EXACTLY reproduces the
        % Pollaczek-Khinchine mean, which the Bernstein fit does not: on
        % M/Gamma/1 at rho 0.5 the shape fit lands 2.7e-2 away from the exact mean
        % queue length while the two-moment ME lands on it. The Bernstein path is
        % kept for phfit='ph', where it carries shape information a two-moment fit
        % cannot, and for the solvers that need a genuine phase-type.
        % The long-tail fit, when it was asked for and the law has a tail to
        % fit. It matches the ccdf at points spread over decades rather than
        % matching two moments, so it is the route for a Pareto, a Weibull with
        % shape below one or a Lognormal with a large sigma; a light-tailed law
        % has nothing for it to do and falls through to the fits below.
        if strcmp(phfit,'hyperexp') && ~isempty(ccdf_func)
            [MAP, actualPh] = fitLongTailSurrogate(ccdf_func, targetMean);
            if ~isempty(MAP)
                sn = updateSnForMAP(sn, ist, r, MAP, actualPh);
                continue;
            end
        end

        if strcmp(phfit,'cme') && sn.scv(ist,r) >= 0 && sn.scv(ist,r) < 1
            [MAP, actualPh] = fitConcentratedSurrogate(targetMean, sn.scv(ist,r), nPhases, phfit);
            sn = updateSnForMAP(sn, ist, r, MAP, actualPh);
            continue;
        end

        % Apply Bernstein approximation and rescale to target mean
        MAP = map_bernstein(pdf_func, nPhases);
        MAP = map_scale(MAP, targetMean);

        % Update the network structure for the converted MAP
        actualPhases = size(MAP{1}, 1);
        sn = updateSnForMAP(sn, ist, r, MAP, actualPhases);
    end
end

% ---------------------------------------------------------------------
% SPN Transition firing distributions
% ---------------------------------------------------------------------
% see _kb/04-networkstruct.md (api/sn derived-field helpers) for rationale
if isfield(sn, 'nodeparam') && ~isempty(sn.nodeparam)
    for ind = 1:sn.nnodes
        if ind > length(sn.nodeparam) || isempty(sn.nodeparam{ind})
            continue;
        end
        if sn.nodetype(ind) ~= NodeType.Transition
            continue;
        end
        nparam = sn.nodeparam{ind};
        nmodes_t = nparam.nmodes;
        for m = 1:nmodes_t
            % Markovian distributions (Exp/Erlang/HyperExp/PH/APH/...) are
            % populated with a valid (D0,D1) PH and a finite firingphases by
            % refreshPetriNetNodes. Skip them here.
            phases_m = NaN;
            if length(nparam.firingphases) >= m
                phases_m = nparam.firingphases(m);
            end
            if ~isnan(phases_m) && phases_m > 0
                continue;
            end

            % Resolve the original distribution's process-type id and target mean.
            procidT = nparam.firingprocid(m);
            if isnan(procidT)
                continue;
            end
            if any(procidT == markovianTypes)
                continue;
            end

            % Pull the user-supplied parameters from firingproc{m}.
            origProc = nparam.firingproc{m};
            if ~iscell(origProc) || isempty(origProc)
                continue;
            end

            distName = ProcessType.toText(procidT);
            line_warning(mfilename, ...
                'Firing distribution %s at Transition node %d mode %d is non-Markovian and will be converted to PH (%d phases).\n', ...
                distName, ind, m, nPhases);

            switch procidT
                case ProcessType.GAMMA
                    shape = origProc{1}; scale = origProc{2};
                    targetMean_t = shape * scale;
                    pdf_func = @(x) gampdf(x, shape, scale);
                case ProcessType.WEIBULL
                    % Stored order matches MATLAB Weibull.getProcess: {r, alpha}
                    rWb = origProc{1}; alphaWb = origProc{2};
                    targetMean_t = alphaWb * gamma(1 + 1/rWb);
                    pdf_func = @(x) wblpdf(x, alphaWb, rWb);
                case ProcessType.LOGNORMAL
                    muL = origProc{1}; sigmaL = origProc{2};
                    targetMean_t = exp(muL + sigmaL^2/2);
                    pdf_func = @(x) lognpdf(x, muL, sigmaL);
                case ProcessType.LOGLOGISTIC
                    % Stored order matches LogLogistic.getProcess: {beta, alpha}
                    betaLL = origProc{1}; alphaLL = origProc{2};
                    if betaLL > 1
                        targetMean_t = alphaLL * (pi/betaLL) / sin(pi/betaLL);
                    else
                        targetMean_t = NaN;
                    end
                    pdf_func = @(x) (betaLL/alphaLL) .* (x/alphaLL).^(betaLL-1) ./ (1 + (x/alphaLL).^betaLL).^2;
                case ProcessType.PARETO
                    alphaP = origProc{1}; kP = origProc{2};
                    if alphaP > 1
                        targetMean_t = alphaP * kP / (alphaP - 1);
                    else
                        targetMean_t = NaN;
                    end
                    pdf_func = @(x) (x >= kP) .* alphaP .* kP.^alphaP ./ x.^(alphaP + 1);
                case ProcessType.UNIFORM
                    minV = origProc{1}; maxV = origProc{2};
                    targetMean_t = (minV + maxV) / 2;
                    pdf_func = @(x) (x >= minV & x <= maxV) / (maxV - minV);
                case ProcessType.DET
                    targetMean_t = origProc{1};
                    if preserveDet
                        continue;
                    end
                    MAP = map_erlang(targetMean_t, nPhases);
                    sn = updateNodeparamForMAP(sn, ind, m, MAP);
                    continue;
                otherwise
                    continue;
            end

            if ~isfinite(targetMean_t) || targetMean_t <= 0
                MAP = map_erlang(1.0, nPhases);
            else
                try
                    MAP = map_bernstein(pdf_func, nPhases);
                    MAP = map_scale(MAP, targetMean_t);
                catch
                    MAP = map_erlang(targetMean_t, nPhases);
                end
            end

            sn = updateNodeparamForMAP(sn, ind, m, MAP);
        end
    end
end

end


function sn = updateNodeparamForMAP(sn, ind, m, MAP)
% UPDATENODEPARAMFORMAP Update Transition mode firing process to a
% phase-type representation. Mirrors updateSnForMAP for stations.
nparam = sn.nodeparam{ind};
actualPhases = size(MAP{1}, 1);

nparam.firingproc{m} = MAP;
nparam.firingphases(m) = actualPhases;
nparam.firingpie{m} = map_pie(MAP);
nparam.firingprocid(m) = ProcessType.MAP;

sn.nodeparam{ind} = nparam;
end

function sn = updateSnForMAP(sn, ist, r, MAP, nPhases)
% UPDATESNFORMAP Update all network structure fields for converted MAP
%
% Updates proc, procid, phases, phasessz, phaseshift, mu, phi, pie, nvars, state

% Save old phasessz before updating (needed for state expansion)
oldPhases = sn.phasessz(ist, r);

% Update process representation
sn.proc{ist}{r} = MAP;
% The conversion methods (map_bernstein, map_erlang) always produce a renewal
% PH (D1 = exit_rates * pie), so tag as PH at every station: renewal processes
% need no MAP phase-restart local variable, and PH service is supported by all
% scheduling policies (MAP service is FCFS-only, see State.fromMarginal).
% A concentrated-ME surrogate is NOT a phase-type, so it is tagged ME and
% sn.isph records it: the CTMC then assembles a rational generator and the
% PH-only consumers refuse it. sn_is_phasetype is the single test.
if sn_is_phasetype(MAP)
    sn.procid(ist, r) = ProcessType.PH;
else
    sn.procid(ist, r) = ProcessType.ME;
end
if isfield(sn,'isph') && ~isempty(sn.isph)
    sn.isph(ist, r) = sn_is_phasetype(MAP);
end
sn.phases(ist, r) = nPhases;

% Update phasessz and phaseshift (derived from phases)
sn.phasessz(ist, r) = max(nPhases, 1);
% Recompute phaseshift for this station (cumulative sum across classes)
sn.phaseshift(ist, :) = [0, cumsum(sn.phasessz(ist, :))];

% Update mu (rates from -diag(D0))
sn.mu{ist}{r} = -diag(MAP{1});

% Update phi (completion probabilities: sum(D1,2) / -diag(D0))
D0_diag = -diag(MAP{1});
D1_rowsum = sum(MAP{2}, 2);
sn.phi{ist}{r} = D1_rowsum ./ D0_diag;

% Update pie (initial phase distribution)
sn.pie{ist}{r} = map_pie(MAP);

% Expand the server-phase columns of any pre-initialized state (renewal PH:
% no local-variable column is added). A SOURCE IS EXPANDED TOO: its state is
% [Inf | one phase column per class phase], and the skip it used to get dated
% from when the conversion added a local-variable column, which a Source does
% not have. With the skip the Source kept a 1-phase state under a 20-phase
% process, and State.toMarginal indexed before column 1 for any solver that
% reads the pre-initialized state (SolverFLD: MATLAB:badsubscript on every
% model with a Weibull, Pareto, Lognormal, ... arrival process).
ind = sn.stationToNode(ist);
sn = expandStateForMAP(sn, ind, r, oldPhases, nPhases);

% Add PHASE sync event if phases > 1 and not already present
if nPhases > 1
    sn = addPhaseSyncIfNeeded(sn, ind, r);
end
end

function sn = expandStateForMAP(sn, ind, r, oldPhases, newPhases)
% EXPANDSTATEFORMAP Expand state vector for renewal-PH conversion
%
% When converting a non-Markovian distribution to a renewal PH, the server
% portion (space_srv) of any pre-initialized state needs additional columns
% for the extra phases. No local-variable column is needed (renewal PH has
% no phase memory across jobs).
%
% State format: [space_buf | space_srv | space_var]
% - space_srv has sum(phasessz) columns total
% - space_var has sum(nvars) columns total

isf = sn.nodeToStateful(ind);
if isf <= 0 || isempty(sn.state) || isempty(sn.state{isf})
    return;
end

ist = sn.nodeToStation(ind);
nRows = size(sn.state{isf}, 1);

% Calculate state vector structure (nvars is unchanged by the conversion)
V_old = sum(sn.nvars(ind, :));

% K = phases array for this station (already updated for this class)
K = sn.phasessz(ist, :);
sumK_new = sum(K);
K_old = K;
K_old(r) = oldPhases;  % What it was before
sumK_old = sum(K_old);

% Phaseshift tells us where each class's phases start
% For class r, server phases are at positions phaseshift(r)+1 to phaseshift(r)+K(r)
% But phaseshift has already been updated, so compute old positions
Ks_old = [0, cumsum(K_old)];

% Current state dimensions
currentCols = size(sn.state{isf}, 2);

% Calculate buffer size (state columns before space_srv)
% Expected: currentCols = bufSize + sumK_old + V_old
bufSize = currentCols - sumK_old - V_old;
if bufSize < 0
    bufSize = 0;
end

% Extract state portions
if bufSize > 0
    space_buf = sn.state{isf}(:, 1:bufSize);
else
    space_buf = zeros(nRows, 0);
end

if sumK_old > 0
    space_srv = sn.state{isf}(:, bufSize+1:bufSize+sumK_old);
else
    space_srv = zeros(nRows, 0);
end

if V_old > 0
    space_var = sn.state{isf}(:, bufSize+sumK_old+1:end);
else
    space_var = zeros(nRows, 0);
end

% Expand space_srv: insert (newPhases - oldPhases) zeros after class r's position
phasesToAdd = newPhases - oldPhases;
if phasesToAdd > 0
    % Position where class r's phases end (in space_srv)
    insertPos = Ks_old(r) + oldPhases;

    % Insert zeros for the new phases
    space_srv_new = [space_srv(:, 1:insertPos), ...
                     zeros(nRows, phasesToAdd), ...
                     space_srv(:, insertPos+1:end)];
else
    space_srv_new = space_srv;
end

% Reconstruct state (space_var unchanged: renewal PH adds no local variable)
sn.state{isf} = [space_buf, space_srv_new, space_var];

% Also update space if it exists
if isfield(sn, 'space') && ~isempty(sn.space) && ~isempty(sn.space{isf})
    nRowsSpace = size(sn.space{isf}, 1);
    currentColsSpace = size(sn.space{isf}, 2);

    % Same calculation for space
    bufSizeSpace = currentColsSpace - sumK_old - V_old;
    if bufSizeSpace < 0
        bufSizeSpace = 0;
    end

    if bufSizeSpace > 0
        space_buf_s = sn.space{isf}(:, 1:bufSizeSpace);
    else
        space_buf_s = zeros(nRowsSpace, 0);
    end

    if sumK_old > 0
        space_srv_s = sn.space{isf}(:, bufSizeSpace+1:bufSizeSpace+sumK_old);
    else
        space_srv_s = zeros(nRowsSpace, 0);
    end

    if V_old > 0
        space_var_s = sn.space{isf}(:, bufSizeSpace+sumK_old+1:end);
    else
        space_var_s = zeros(nRowsSpace, 0);
    end

    if phasesToAdd > 0
        space_srv_s_new = [space_srv_s(:, 1:insertPos), ...
                          zeros(nRowsSpace, phasesToAdd), ...
                          space_srv_s(:, insertPos+1:end)];
    else
        space_srv_s_new = space_srv_s;
    end

    sn.space{isf} = [space_buf_s, space_srv_s_new, space_var_s];
end
end

function sn = addPhaseSyncIfNeeded(sn, ind, r)
% ADDPHASESYNCIFNEEDED Add a PHASE sync event for converted MAP
%
% When a non-Markovian distribution is converted to a MAP with multiple phases,
% we need to add a PHASE sync event so that phase transitions can occur
% during simulation.

% Check if PHASE sync already exists for this node/class
phaseSyncExists = false;
local = sn.nnodes + 1;

if ~isempty(sn.sync)
    for s = 1:length(sn.sync)
        if ~isempty(sn.sync{s}) && ~isempty(sn.sync{s}.active) && ~isempty(sn.sync{s}.active{1})
            activeEvent = sn.sync{s}.active{1};
            if activeEvent.event == EventType.PHASE && activeEvent.node == ind && activeEvent.class == r
                phaseSyncExists = true;
                break;
            end
        end
    end
end

% Add PHASE sync if not present
if ~phaseSyncExists
    newSync = struct('active', cell(1), 'passive', cell(1));
    newSync.active{1} = Event(EventType.PHASE, ind, r);
    newSync.passive{1} = Event(EventType.LOCAL, local, r, 1.0);
    sn.sync{end+1, 1} = newSync;
end
end


function [MAP, nPh] = fitLongTailSurrogate(ccdf_func, targetMean)
% A hyperexponential fitted to the ccdf across decades (Feldmann and Whitt
% 1998), returned as its MAP pair and rescaled to the mean the struct carries.
%
% Empty when the recursion declines the law: the components have to dominate
% one another at their own time scales, which a light-tailed law does not
% provide, and answering with a fit that does not hold is worse than falling
% through to the two-moment surrogate.
MAP = []; nPh = 0;
try
    fit = hyperexp_fit_longtail(ccdf_func);
catch ME
    % the recursion declines through line_error (LINE:*); anything else is a fault
    if ~startsWith(ME.identifier, 'LINE:')
        rethrow(ME);
    end
    return
end
p = fit.p(:).';
lambda = fit.lambda(:).';
if isempty(p) || any(~isfinite(lambda)) || any(lambda <= 0)
    return
end
n = numel(p);
D0 = -diag(lambda);
D1 = diag(lambda) * repmat(p, n, 1);
MAP = map_scale({D0, D1}, targetMean);
nPh = n;
end

function proc = rawParamsFromMoments(procType, m, scv, proc)
% PROC = RAWPARAMSFROMMOMENTS(PROCTYPE, M, SCV, PROC) raw getProcess
% parameters of a two-parameter family with mean M and SCV, or PROC unchanged
% when the family is not one of them or the moments do not fix it.
if ~(m > 0) || ~isfinite(m) || ~(scv > 0) || ~isfinite(scv)
    return
end
try
    switch procType
        case ProcessType.GAMMA
            proc = Gamma.fitMeanAndSCV(m, scv).getProcess();
        case ProcessType.WEIBULL
            % Weibull.fitMeanAndSCV inverts the SCV by the Justus power law,
            % which is good to a few percent in the shape. That is a fitting
            % rule, not the parameters the user declared: at SCV 2.24 it turned
            % a G/M/1 queue length of 2.466 into 2.523. The SCV is monotone in
            % the shape, so the declared shape is recovered exactly by solving
            % gamma(1+2/r)/gamma(1+1/r)^2 - 1 = SCV from the Justus start.
            r0 = sqrt(scv)^(-1.086);
            g = @(lr) gammaln(1+2*exp(-lr)) - 2*gammaln(1+exp(-lr)) - log1p(scv);
            rr = exp(fzero(g, log(r0), optimset('TolX', 1e-14)));
            if ~(rr > 0) || ~isfinite(rr)
                rr = r0;
            end
            proc = {rr, m / gamma(1+1/rr)};
        case ProcessType.LOGNORMAL
            proc = Lognormal.fitMeanAndSCV(m, scv).getProcess();
        case ProcessType.PARETO
            proc = Pareto.fitMeanAndSCV(m, scv).getProcess();
        case ProcessType.LOGLOGISTIC
            proc = LogLogistic.fitMeanAndSCV(m, scv).getProcess();
        case ProcessType.UNIFORM
            h = m * sqrt(3 * scv);
            if h <= m
                proc = {m - h, m + h};
            end
    end
catch
    % leave PROC as it was; the switch then falls back on its own terms
end
end

function [MAP, nPh] = fitConcentratedSurrogate(targetMean, targetSCV, nPhases, phfit)
% [MAP, NPH] = FITCONCENTRATEDSURROGATE(TARGETMEAN, TARGETSCV, NPHASES, PHFIT)
% Build the Markovian surrogate of a concrete distribution.
%
% With PHFIT='cme' the surrogate is a concentrated matrix exponential convolved
% with an exponential (see dist_fit_me): under a budget of NPHASES it reaches an
% SCV of O(1/NPHASES^2), where an Erlang of the same order stops at 1/NPHASES.
% With PHFIT='ph' the Erlang is kept, which is what SSA, Fluid and JMT need since
% they cannot consume a matrix exponential.

if strcmp(phfit, 'cme')
    % A Det has SCV 0, which no ME attains; the budget-limited branch of the
    % fitter then returns the most concentrated member that fits.
    scv = max(targetSCV, 1e-12);
    if scv < 1
        fitted = dist_fit_me(targetMean, min(scv, 1-1e-12), nPhases);
        MAP = fitted.getProcess();
        nPh = fitted.getNumberOfPhases();
        return;
    end
end

MAP = map_erlang(targetMean, nPhases);
nPh = nPhases;
end
