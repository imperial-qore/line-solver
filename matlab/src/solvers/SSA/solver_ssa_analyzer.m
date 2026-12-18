function [QN,UN,RN,TN,CN,XN,runtime,method,tranSysState,tranSync,sn,QNCI,UNCI,RNCI,TNCI,ANCI,WNCI,StartN,PreemptN,tranStartTag,tranPreemptTag] = solver_ssa_analyzer(sn, options)
% [QN,UN,RN,TN,CN,XN,RUNTIME,...,STARTN,PREEMPTN,TRANSTARTTAG,TRANPREEMPTTAG] = SOLVER_SSA_ANALYZER(SN, OPTIONS)
%
% STARTN/PREEMPTN are the derived (station x class) service-start and
% preemption rates, and TRANSTARTTAG/TRANPREEMPTTAG the per-step tags of the
% sampled path. Both back-ends fill them, so the counters do not depend on
% which one the dispatch picks.
% Wrapper that selects the most suitable SSA performance-analysis back-end.
%
% If every station uses scheduling policy INF, EXT, or PS (and the network
% has no cache nodes), the faster Next-Reaction-Method analyser
%   -> solver_ssa_analyzer_nrm
% is invoked. Otherwise the original serial / parallel analysers are used.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

Tstart      = tic;

line_debug('SSA analyzer starting: method=%s, nstations=%d, nclasses=%d', options.method, sn.nstations, sn.nclasses);

% Convert non-Markovian distributions to PH
% SSA draws a sample path and the fluid ODEs read mu*phi as a flow, so their
% surrogate must be a genuine phase-type: a matrix exponential has neither.
options.config.phfit = 'ph';
sn = sn_nonmarkov_toph(sn, options);
% nonmkv='none' leaves a Gamma, Uniform, ... with no phases for the sample path to walk; it used to
% fail with "Index exceeds the number of array elements", so refuse it by name as SolverCTMC does
if isfield(options,'config') && isfield(options.config,'nonmkv') && strcmpi(options.config.nonmkv,'none')
    ctmc_refuse_nonmarkov(sn);
end
% Multiserver MAP service: the pair form SolverCTMC applies, so both follow the
% one chained sampler per (station, class) of JMT and LDES; see solver_ctmc_mapc
sn = solver_ctmc_mapc(sn);

% Capture initial state after conversion (state may have been expanded for MAPs)
init_state  = sn.state;

% Initialize CI outputs
M = sn.nstations;
K = sn.nclasses;
QNCI = [];
UNCI = [];
RNCI = [];
TNCI = [];
ANCI = [];
WNCI = [];
batchStats = []; % per-batch estimates of the engine that runs, for ssa_batch_ci
StartN = zeros(M,K);
PreemptN = zeros(M,K);
tranStartTag = {};
tranPreemptTag = {};

% Check if confidence intervals are requested
[confintEnabled, confintLevel] = Solver.parseConfInt(options.confint);

LineConsole.loop('drawing the sample path: %g samples requested', options.samples);

% The per-feature NRM tests, read individually below because the explicit 'nrm'
% arm falls back to the serial engine with a warning that names the offending
% construct. SSA_NRM_ELIGIBLE and SSA_NRM_REFUSAL read the same body.
nrmGuards = ssa_nrm_guards(sn);

% A FLUID PETRI NET HAS ONE ENGINE, the NRM Petri runner (SSA_FLUID_REFUSAL), so
% it is sent there under every method that can reach it and refused by name
% under the rest, before any arm below can pick the serial engine.
if sn_has_fluid_places(sn)
    [flOk, flWhy] = ssa_fluid_refusal(sn, options.method);
    if ~flOk
        line_error('LINE:unsupported:Structure', mfilename, flWhy);
    end
    options.method = 'nrm';
    sn.method = 'default/nrm';
end

% Resolve the warmup discard once, so every engine below (NRM, serial, parallel
% replications, batch-means CI) reads the same fraction; see ssa_warmupfrac.
options.config.warmupfrac = ssa_warmupfrac(sn, options);

% -------------------------------------------------------------------------
% Pick analysis back-end
% -------------------------------------------------------------------------
switch options.method
    case {'default'}          % "default" prefers NRM for closed QNs with INF/PS
        % see _kb/06-solver-catalog.md for rationale (SSA NRM dispatch)
        % A net the NRM's reaction builder cannot read (ssa_nrm_guards.spn)
        % falls through to the eligibility test below, which sends it to the
        % serial engine instead of letting the builder raise.
        % A marking-dependent firing rate (nrmGuards.firingdep) goes the same way:
        % only the serial engine applies the multiplier.
        if any(sn.nodetype == NodeType.Transition) && nrmGuards.gd && nrmGuards.spn && nrmGuards.firingdep && nrmGuards.immfeed && nrmGuards.reply && nrmGuards.sdr
            line_debug('Default method: SPN detected, using NRM');
            [XN,UN,QN,RN,TN,CN,tranSysState,tranSync,sn,StartN,PreemptN,batchStats] = ...
                solver_ssa_analyzer_nrm(sn, options);
            method = 'nrm';
            [QNCI, UNCI, RNCI, TNCI, ANCI, WNCI] = ssa_confint(confintEnabled, batchStats, confintLevel, sn, method);
            runtime = toc(Tstart);
            return
        end
        % see _kb/06-solver-catalog.md for rationale (SSA NRM dispatch)
        nrmSupported = ssa_nrm_eligible(sn);

        if nrmSupported
            line_debug('Default method: using NRM (Next Reaction Method)\n');
            line_debug('Using NRM method (fast path), calling solver_ssa_analyzer_nrm');
            [XN,UN,QN,RN,TN,CN,tranSysState,tranSync,sn,StartN,PreemptN,batchStats] = ...
                solver_ssa_analyzer_nrm(sn, options);
            method = 'nrm';
            % Compute CI using batch means if enabled
            [QNCI, UNCI, RNCI, TNCI, ANCI, WNCI] = ssa_confint(confintEnabled, batchStats, confintLevel, sn, method);
            runtime = toc(Tstart);
            return
        else
            % otherwise fall through to serial selection
            line_debug('Default method: using serial SSA\n');
            line_debug('NRM not supported, falling back to serial method');
            options.method = 'serial';
        end

    case 'nrm'
        % A marking-dependent firing rate (nrmGuards.firingdep) runs in the NRM
        % SPN engine, which applies g(marking) at every propensity refresh
        % (solver_ssa_nrm spnPropG); 'default' keeps the serial engine for it.
        if ~nrmGuards.renege
            % Phase-type patience would need the remaining-patience phase of
            % each waiting job, which the reaction network does not carry
            line_warning(mfilename, 'NRM supports only exponential (memoryless) patience for reneging; falling back to the serial method.');
            options.method = 'serial';
            sn.method = 'default/serial';
        elseif ~nrmGuards.balk
            % EXPECTED_WAIT / COMBINED balking depend on the mean waiting time,
            % which is not a function of the state vector
            line_warning(mfilename, 'NRM only supports QUEUE_LENGTH balking; falling back to the serial method.');
            options.method = 'serial';
            sn.method = 'default/serial';
        elseif ~nrmGuards.phase
            % Phase-type service is expanded exactly only at the INF/PS and
            % non-preemptive buffered families; a preemptive (LCFSPR) or polling
            % station with phase-type service needs the serial engine.
            line_warning(mfilename, 'NRM expands phase-type service only at INF/PS and non-preemptive buffered stations; falling back to the serial method.');
            options.method = 'serial';
            sn.method = 'default/serial';
        elseif ~nrmGuards.gd
            % A global (Whittle) dependence reads the whole population matrix,
            % which the per-station propensity closures do not receive
            line_warning(mfilename, 'NRM does not support a global dependence (setGlobalDependence); falling back to the serial method.');
            options.method = 'serial';
            sn.method = 'default/serial';
        elseif ~nrmGuards.orbitext
            % Non-persistent retrial customers and orbital search have no
            % reaction form; State.afterEventStation carries them.
            line_warning(mfilename, 'NRM does not support non-persistent retrial customers or orbital search; falling back to the serial method.');
            options.method = 'serial';
            sn.method = 'default/serial';
        elseif ~nrmGuards.basnrm
            % True BAS runs in the NRM (held-job counters, basPrecompute in
            % solver_ssa_nrm) except at a PAS blocking station, whose buffer
            % holds the whole ordered list, so the class-r jobs in service that
            % the free share reads are not available there.
            line_warning(mfilename, 'NRM has no held-job counter for a true-BAS blocking station under PAS; falling back to the serial method.');
            options.method = 'serial';
            sn.method = 'default/serial';
        elseif ~nrmGuards.replynrm
            % Synchronous calls run in the NRM (held-server counters,
            % repPrecompute in solver_ssa_nrm) when every caller is a buffered
            % or INF station, whose service rate the held servers reach through
            % the buffer; a processor-sharing or polling caller would need the
            % held servers inside its rate law.
            line_warning(mfilename, 'NRM holds a server for a pending REPLY only at a buffered (FCFS family) or INF caller; falling back to the serial method.');
            options.method = 'serial';
            sn.method = 'default/serial';
        elseif ~nrmGuards.sdr
            % State-dependent routing reads sn.rtfun on every departure; the
            % reaction network draws destinations from the static sn.rtnodes.
            line_warning(mfilename, 'NRM does not support state-dependent routing (setStateDepRouting); falling back to the serial method.');
            options.method = 'serial';
            sn.method = 'default/serial';
        elseif ~nrmGuards.spn
            % A non-exponential firing, a non-exponential or Place-less Source
            % arrival, or an infinite marking: the reaction builder has no form
            % for them, State.afterGlobalEvent does.
            line_warning(mfilename, 'NRM supports exponential firings and exponential Source arrivals into a Place only; falling back to the serial method.');
            options.method = 'serial';
            sn.method = 'default/serial';
        else
            % Finite capacity regions run in the NRM under both rules (DROP
            % censors the refused transition, WAITQ parks it in a per-region
            % FIFO), so no region rule forces a serial fallback here.
            line_debug('Using explicit NRM method, calling solver_ssa_analyzer_nrm');

            [XN,UN,QN,RN,TN,CN,tranSysState,tranSync,sn,StartN,PreemptN,batchStats] = ...
                solver_ssa_analyzer_nrm(sn, options);
            method = 'nrm';
            sn.method = 'default/nrm';
            % Compute CI using batch means if enabled
            [QNCI, UNCI, RNCI, TNCI, ANCI, WNCI] = ssa_confint(confintEnabled, batchStats, confintLevel, sn, method);
            runtime = toc(Tstart);
            return
        end
    case 'tstep'
        % Fixed-increment time-stepped approximation (WanSH23): its own engine,
        % no sample path, so no batch-means CI; see solver_ssa_analyzer_tstep.
        line_debug('Using tstep method, calling solver_ssa_analyzer_tstep');
        [XN,UN,QN,RN,TN,CN] = solver_ssa_analyzer_tstep(sn, options);
        tranSysState = {};
        tranSync = [];
        method = 'tstep';
        [TN, RN, CN, XN] = ssa_imm_tput_balance(sn, QN, RN, TN, CN, XN);
        runtime = toc(Tstart);
        return
    case 'ssa'                      % alias for serial path below
        line_debug('Using ssa alias, redirecting to serial method');
        options.method = 'serial';
        sn.method = 'default/serial';
end

% SERIAL / PARALLEL ANALYSERS (legacy paths) ------------------------------
switch options.method
    case {'serial'}
        line_debug('Using serial method, calling solver_ssa_analyzer_serial');
        [XN,UN,QN,RN,TN,CN,tranSysState,tranSync,sn,StartN,PreemptN,tranStartTag,tranPreemptTag,batchStats] = ...
            solver_ssa_analyzer_serial(sn, init_state, options, false);
        method = 'serial';

    case {'para','pana','parallel'}
        % Prefer the NRM on the same eligibility gate as the default path: an
        % NRM-eligible model runs on the fast single-run NRM rather than
        % replicated serial simulation.
        if ssa_nrm_eligible(sn)
            line_debug('Parallel method: model is NRM-eligible, using NRM');
            [XN,UN,QN,RN,TN,CN,tranSysState,tranSync,sn,StartN,PreemptN,batchStats] = ...
                solver_ssa_analyzer_nrm(sn, options);
            method = 'nrm';
            [QNCI, UNCI, RNCI, TNCI, ANCI, WNCI] = ssa_confint(confintEnabled, batchStats, confintLevel, sn, method);
            runtime = toc(Tstart);
            return
        end
        line_debug('Using parallel method, calling solver_ssa_analyzer_parallel');
        try
            [XN,UN,QN,RN,TN,CN,tranSysState,tranSync,sn,StartN,PreemptN] = ...
                solver_ssa_analyzer_parallel(sn, init_state, options);
            method = 'parallel';
        catch ME
            if strcmp(ME.identifier,'MATLAB:spmd:NoPCT')
                line_printf(['Parallel Computing Toolbox unavailable – ',...
                    'falling back to serial SSA.\n']);
                [XN,UN,QN,RN,TN,CN,tranSysState,tranSync,sn,StartN,PreemptN,tranStartTag,tranPreemptTag,batchStats] = ...
                    solver_ssa_analyzer_serial(sn, init_state, options, true);
                method = 'serial';
            else
                rethrow(ME);
            end
        end

    otherwise
        error('solver_ssa_analyzer:UnknownMethod', ...
            'Unknown analysis method: %s', options.method);
end

% A Matching (FCFM) station fires no DEP: matched jobs leave inside the ARV
% transition. Its throughput is the time average, over the sampled path, of the
% per-state matching rates, as SolverCTMC computes it from pi.
fcfm = find(sn.sched(:)' == SchedStrategy.FCFM);
if ~isempty(fcfm) && iscell(tranSysState) && numel(tranSysState) > 1
    dt = diff([0; tranSysState{1}(:)]);
    pw = dt' / sum(dt);
    for ist = fcfm
        [TN(ist,:), accN] = solver_ctmc_matching_tput(sn, ist, tranSysState{1+sn.stationToStateful(ist)}, pw);
        RN(ist,:) = QN(ist,:) ./ accN;
        RN(ist, accN <= 0) = 0;
    end
end

% TN at Immediate stations from flow balance (solver_ssa_analyzer_nrm applies it itself)
[TN, RN, CN, XN] = ssa_imm_tput_balance(sn, QN, RN, TN, CN, XN);

% Batch-means confidence intervals, from the engine's own per-batch estimates
[QNCI, UNCI, RNCI, TNCI, ANCI, WNCI] = ssa_confint(confintEnabled, batchStats, confintLevel, sn, method);

runtime = toc(Tstart);
end

function [QNCI, UNCI, RNCI, TNCI, ANCI, WNCI] = ssa_confint(confintEnabled, batchStats, confintLevel, sn, method)
% Half-widths from the batches the engine returned (ssa_batch_ci). When an
% interval was asked for and the engine kept no batches (the parallel
% replications, the state-space NRM variant, a Petri net under NRM, or a path
% too short for 20 batches of 10 events), say so instead of reporting none
% silently or a width of zero.
QNCI = []; UNCI = []; RNCI = []; TNCI = []; ANCI = []; WNCI = [];
if ~confintEnabled
    return
end
[QNCI, UNCI, RNCI, TNCI, ANCI, WNCI] = ssa_batch_ci(batchStats, confintLevel, sn);
if isempty(QNCI)
    line_warning(mfilename, 'No confidence interval: the %s run kept no batch means (see ssa_batch_ci); rerun with method=''serial'' or ''nrm'' and more samples.', method);
end
end
