
function [runtime, tranSysState, tranSync] = runAnalyzer(self, options)
% [RUNTIME, TRANSYSSTATE] = RUN()

T0=tic;
if nargin<2 %~exist('options','var')
    options = self.getOptions;
end
if strcmp(options.method,'mlmc')
    error('LINE:unsupported:Analysis','SSA MLMC estimates finite-horizon rewards; use getTranReward.');
end
if strcmp(options.method,'tstep') && nargout > 1
    % tstep advances aggregate counts on a fixed grid and draws no event path
    line_error('LINE:unsupported:Method', mfilename, ...
        'SSA ''tstep'' returns steady-state averages only; it records no sample path (use another SSA method for sampleSysAggr/sample).');
end
% options.events (DES event budget) overrides options.samples when set;
% samples remains accepted as a deprecated alias for the event budget.
if isfield(options,'events') && ~isempty(options.events) && isfinite(options.events) && options.events > 0
    options.samples = round(options.events);
end

if isa(self.model, 'Composition')
    % A LAL composition: on-demand serial Gillespie or next-reaction run.
    if nargout > 1
        lal_ssa_refuse_path(self);
    end
    lal_ssa_run(self, options);
    runtime = toc(T0);
    self.result.runtime = runtime;
    return
end
[pyHandled, options, pyRuntime, timeoutGuard] = self.runAnalyzerPreamble(options, 'SSA'); %#ok<ASGLU> disarms options.timeout on return
if pyHandled
    % THE DELEGATED BACKENDS ANSWER AN AVGTABLE; the transient trajectory is on
    % neither bridge, and SAMPLESYSAGGR and SAMPLE ask for it as the second and
    % third outputs. Returning here with those unassigned makes MATLAB throw
    % "Output argument tranSysState ... not assigned a value", which reads as a
    % defect rather than as the limit it is, so the limit is NAMED. The
    % lang='java' arm below does carry the trajectory, and getAvg (nargout <= 1)
    % is served under every lang, so only the trajectory ask is refused.
    if nargout > 1
        if strcmp(options.lang,'cpp')
            CPPLINE.cppUnsupported(self.name, 'sampleSysAggr/sample (transient trajectory)', ...
                ['the transient trajectory is produced by the MATLAB reaction-network ' ...
                'engine and is not carried back over the bridge, which answers an AvgTable']);
        else
            % THE STATE PATH IS NOT THE MISSING PIECE, the EVENT cell is. The
            % native engine records the same per-step system state (see
            % PYLINE.stateProb, which the four getProb* getters take), but these
            % getters also report WHICH SYNCHRONIZATION fired at each step, and
            % native python builds no sn.sync: it enumerates candidate
            % transitions directly and names only the ones that move a job
            % between two stations, leaving a phase change, an SPN token move, a
            % BAS block and a fork firing with no identity to report. An event
            % cell missing those steps is not a shorter trace, it is a wrong one.
            PYLINE.pyUnsupported(self.name, 'sampleSysAggr/sample (event trace)', ...
                ['these getters report the synchronization that fired at each step and ' ...
                'native python has no sn.sync to name one with; the four getProb* getters, ' ...
                'which read only the state and its holding time, ARE served over the bridge']);
        end
    end
    runtime = pyRuntime;
    return
end

verboseGuard = self.runAnalyzerChecks(options); %#ok<NASGU> restores the caller verbosity on return
Solver.resetRandomGeneratorSeed(options.seed);


% Check if confidence intervals are requested
[confintEnabled, confintLevel] = Solver.parseConfInt(options.confint);

%options.lang = 'java';

sn = getStruct(self);
% see _kb/06-solver-catalog.md for rationale (SSA FCR)

% Native fork-join support: simulate the tag-augmented copy and fold the
% auxiliary sibling classes back into the original classes at the end
isFJ = any(sn.nodetype == NodeType.Fork) || any(sn.nodetype == NodeType.Join);
if isFJ
    if strcmp(options.lang,'java')
        line_warning(mfilename,'Fork-join models are not supported by the JLINE SSA backend, switching to lang=matlab.\n');
        options.lang = 'matlab';
    end
    if strcmp(options.method,'parallel')
        line_warning(mfilename,'The parallel method does not support fork-join models, switching to the serial method.\n');
    end
    options.method = 'serial';
    [sn, fjctx] = solver_tr_fjtag_analyzer(self, 'expand', sn, options);
end

switch options.lang
    case 'java'
        line_debug(options, 'SSA: using lang=java, delegating to JLINE');
        % see _kb/06-solver-catalog.md for rationale (SSA lang=java transient trajectory)
        if nargout > 1
            options.method = 'serial';
        end
        switch options.method
            case {'default','serial','parallel','tstep'}
                switch options.method
                    case 'default'
                        options.verbose = VerboseLevel.SILENT;
                        actualmethod = 'parallel';
                end
                % see _kb/06-solver-catalog.md for rationale (SSA lang=java transient trajectory)
                trajectory = nargout > 1;
                if trajectory
                    cacheMode = 'none';
                else
                    cacheMode = 'hitclass';
                end
                res = JavaBackend().getAvg(self, options, 'Cache', cacheMode, ...
                    'SysMetrics', ~trajectory, 'ConfInt', confintEnabled && ~trajectory);
                runtime = res.runtime;
                if trajectory
                    jres = res.jsolver.result;
                    if isempty(jres.tranSysState)
                        line_error('LINE:unsupported:Backend', mfilename,'SSA transient trajectory unavailable from JLINE (serial analyzer required).');
                    end
                    tranSysState = cell(1, sn.nstateful + 1);
                    tranSysState{1} = JLINE.from_jline_matrix(jres.tranSysState.get(java.lang.Integer(0)));
                    for isf = 1:sn.nstateful
                        tranSysState{1+isf} = JLINE.from_jline_matrix(jres.tranSysState.get(java.lang.Integer(isf)));
                    end
                    tranSync = JLINE.from_jline_matrix(jres.tranSync);
                    tranSync = tranSync(:)';
                    return;
                end
                LineBackend.store(self, res);
            otherwise
                line_error('LINE:unsupported:Method', mfilename, ['the ',options.method',' method is not available.']);
        end
    case 'matlab'
        line_debug(options, 'SSA: using lang=matlab');
        [QN,UN,RN,TN,CN,XN,~,actualmethod,tranSysState, tranSync, sn, QNCI, UNCI, RNCI, TNCI, ANCI, WNCI, StartN, PreemptN, tranStartTag, tranPreemptTag] = solver_ssa_analyzer(sn, options);

        for isf=1:sn.nstateful
            ind = sn.statefulToNode(isf);
            switch sn.nodetype(sn.statefulToNode(isf))
                case NodeType.Cache
                    self.model.nodes{sn.statefulToNode(isf)}.setResultHitProb(sn.nodeparam{ind}.actualhitprob);
                    self.model.nodes{sn.statefulToNode(isf)}.setResultMissProb(sn.nodeparam{ind}.actualmissprob);
                    if isfield(sn.nodeparam{ind}, 'actualdelayedhitprob')
                        self.model.nodes{sn.statefulToNode(isf)}.setResultDelayedHitProb(sn.nodeparam{ind}.actualdelayedhitprob);
                    end
                    if isfield(sn.nodeparam{ind}, 'actualresidt')
                        self.model.nodes{sn.statefulToNode(isf)}.setResultResidT(sn.nodeparam{ind}.actualresidt);
                    end
                    self.model.refreshChains();
            end
        end
        line_debug(options, 'SSA analysis complete: extracting results (nstations=%d, nclasses=%d)', sn.nstations, sn.nclasses);
        runtime = toc(T0);
        T = getAvgTputHandles(self);
        if isFJ
            [QN,UN,RN,TN,AN,CN,XN] = solver_tr_fjtag_analyzer(self, 'lift', fjctx, QN,UN,RN,TN,CN,XN, T);
        else
            [TN,~,RN] = sn_pn_avg_rates(sn, QN, TN, [], RN);
            AN = sn_get_arvr_from_tput(sn, TN, T);
        end
        if strcmp(options.method,'default') && exist('actualmethod','var')
            self.setAvgResults(QN,UN,RN,TN,AN,[],CN,XN,runtime,['default/' actualmethod]);
        else
            self.setAvgResults(QN,UN,RN,TN,AN,[],CN,XN,runtime,options.method);
        end
        self.result.space = sn.space;
        % Derived START/PREEMPT rates and the per-step tags of the sampled
        % path. Kept in their own fields: they are annotations on existing
        % transitions, not metrics, so they add no getAvgTable column.
        self.result.startRate = StartN;
        self.result.preemptRate = PreemptN;
        self.result.startTag = tranStartTag;
        self.result.preemptTag = tranPreemptTag;

        % Store CI data if computed
        if confintEnabled && ~isempty(QNCI)
            self.setAvgResultsCI(QNCI, UNCI, RNCI, TNCI, ANCI, WNCI, [], []);
            % HOW LONG THE RUN SHOULD HAVE BEEN, when the caller asked. The
            % batch-means half-width h at confidence 1-alpha over a run of n
            % samples pins the ASYMPTOTIC variance, sigma^2 = (h/z)^2 n, which is
            % the quantity a run length is planned from -- not the stationary
            % variance, which on M/M/1 differs from it by a factor blowing up
            % like (1-rho)^-2. SIM_RUNLENGTH then turns it into the sample count
            % that reaches the requested RELATIVE precision.
            self.result.runLengthPlan = ssa_plan_run_length(options, QN, QNCI, ...
                confintLevel, numel(tranSysState{1}));
        end
        self.flagTimeout(options);
end
end

function plan = ssa_plan_run_length(options, QN, QNCI, confintLevel, nSamples)
% PLAN = SSA_PLAN_RUN_LENGTH(OPTIONS, QN, QNCI, CONFINTLEVEL, NSAMPLES)
%
% The run length the caller would need for the precision they asked for.
% Returns [] unless options.config.runLengthPlan is set; it is either a scalar
% target RELATIVE precision or a struct with fields relprecision and confidence.
%
% See also SIM_RUNLENGTH_PLAN.
plan = [];
if ~isfield(options,'config') || ~isstruct(options.config) ...
        || ~isfield(options.config,'runLengthPlan') || isempty(options.config.runLengthPlan)
    return
end
spec = options.config.runLengthPlan;
relprecision = 0.05;
confidence = confintLevel;
if isstruct(spec)
    if isfield(spec,'relprecision') && ~isempty(spec.relprecision)
        relprecision = spec.relprecision;
    end
    if isfield(spec,'confidence') && ~isempty(spec.confidence)
        confidence = spec.confidence;
    end
elseif isnumeric(spec) && isscalar(spec) && spec > 0
    relprecision = spec;
end
plan = sim_runlength_plan(QN, QNCI, nSamples, 'relprecision', relprecision, ...
    'confidence', confidence);
end
