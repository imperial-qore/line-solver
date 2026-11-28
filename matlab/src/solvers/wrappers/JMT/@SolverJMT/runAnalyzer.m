function runtime = runAnalyzer(self, options)
% TSIM = RUN()

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

Tstart=tic;

if nargin<2 %%~exist('options','var')
    options = self.getOptions;
end

line_ack('JMT', options.verbose);

line_debug(options, 'JMT analyzer starting: lang=%s, samples=%d, seed=%d', options.lang, options.samples, options.seed);

verboseGuard = self.runAnalyzerChecks(options); %#ok<NASGU> restores the caller verbosity on return
% jmtRun hands JSIM the remaining budget as -maxtime and marks it tripped when
% the run reached it; flagTimeout after setAvgResults turns that into the flag.
timeoutGuard = lineTimeoutArm(options); %#ok<NASGU> disarms options.timeout on return

sn = self.getStruct();
% The structural rules of the gate, asked again for a caller running with
% enableChecks off. Immediate feedback used to WARN here and return no
% solution, so the run ended with an empty table under this solver's name.
structural = jmtMethodRefusal(sn, options.method, options);
if ~isempty(structural)
    line_error(jmtStructuralRefusalId(sn, structural), mfilename, structural);
end
% JMT 1.5.0 and later: refuse what that release simulates wrongly. Every
% release before 1.5.0 takes the legacy path unchanged (jmt150 false).
jmtVer = '';
if ~(isfield(options, 'rest_url') && ~isempty(options.rest_url)) && ~isempty(self.jmtPath)
    jmtVer = jmtVersion(fullfile(self.jmtPath, 'JMT.jar'));
end
jmt150 = jmtIsAtLeast150(jmtVer);
[v150, v150Id] = jmt150Refusal(sn, options.method, jmtVer);
if ~isempty(v150)
    line_error(v150Id, mfilename, v150);
end
self.xmlParser.jmt150 = jmt150;

Solver.resetRandomGeneratorSeed(options.seed);

switch options.lang
    case 'python'
        % Native Python carries a full SolverJMT
        % (line_solver.solvers.wrappers.solver_jmt), which writes the same JSIM
        % document and runs the same JMT.jar as this wrapper does. It used to be
        % refused here as "no native-Python JMT backend", which was true when
        % the branch was written and had stopped being true: the refusal cost 41
        % failures in one lang='python' suite run, every one of them an example
        % that merely names SolverJMT.
        line_debug(options, 'JMT: using lang=python, delegating to native line_solver');
        res = PythonBackend().getAvg(self, options);
        LineBackend.store(self, res);
       runtime = res.runtime;
        runtime = res.runtime;
        return
    case 'java'
        line_debug(options, 'JMT: using lang=java, delegating to JLINE SolverJMT');
        res = JavaBackend().getAvg(self, options, 'Tic', tic, 'LogNormConst', NaN);
        LineBackend.store(self, res);
        runtime = res.runtime;
        self.result.solverSpecific.sn = JLINE.from_jline_struct(res.jmodel);
        return
    case 'cpp'
        % line-cli -s jmt writes the JSIM document from model.json and runs the same JMT.jar; without this case the switch fell through with no results set.
        line_debug(options, 'JMT: using lang=cpp, delegating to the C++ line-cli');
        res = CppBackend().getAvg(self, options);
        LineBackend.store(self, res);
        runtime = res.runtime;
        return
    case 'matlab'
        line_debug(options, 'JMT: using lang=matlab');

        if ~isfield(options,'verbose')
            options.verbose = 0;
        end

        if ~isfield(options,'force')
            options.force = false;
        end

        if ~isfield(options,'keep')
            options.keep = false;
        end

        if self.enableChecks && ~self.supports(self.model)
            %    if options.verbose
            line_error(self.unsupportedRefusalId(options.method), mfilename,'This model contains features not supported by the solver.');
            %    end
            %    runtime = toc(T0);
            %    return
        end

        if ~isfield(options,'samples')
            options.samples = 1e4; % default: this is the samples / measure, not the total number of simulation events, which can be much larger.
        elseif options.samples < 5e3
            %if ~strcmpi(options.method,'jmva.ls')
                line_warning(mfilename,'JMT requires at least 5000 samples for each metric, the current value is %d. Starting the simulation with 5000 samples.\n', options.samples);
            %end
            options.samples = 5e3;
            line_debug(options, 'JMT: sample size adjusted to minimum 5000');
        end

        if ~isfield(options,'verbose')
            options.verbose = 0;
        end

        if ~isfield(options,'keep')
            options.verbose = false;
        end

        if ~isfield(options,'seed')
            options.seed = randi([1,1e6]);
        end
        self.seed = options.seed;

        if ~isfield(options,'timespan')
            options.timespan = [0,Inf];
        else
            self.maxSimulatedTime = options.timespan(2);
        end

        if ~self.model.hasInitState
            self.model.initDefault;
        end

        self.maxSamples = options.samples;
        % Sync xmlParser maxSamples with solver (ensures corrected sample count is used in XML)
        self.xmlParser.maxSamples = options.samples;
        % and maxEvents, which sampleAggr/sampleSysAggr set on the solver and JMTIO otherwise writes as -1
        self.xmlParser.maxEvents = self.maxEvents;
        sn = self.getStruct;

        % A finite timespan under 'default' runs the transient ensemble: config.replications
        % independent JSIM runs averaged on a common grid. An explicit 'jsim' stays one run,
        % which is what sampleSysAggr relies on for each replication.
        arm = options.method;
        if strcmpi(options.method, 'default') && isfield(options, 'timespan') && isfinite(options.timespan(2))
            arm = 'transient';
            line_debug(options, 'Finite timespan [%f,%f] detected, running the transient ensemble', options.timespan(1), options.timespan(2));
        end

        switch arm
            case {'jsim','default'}
                if strcmpi(options.method, 'default')
                    line_debug(options, 'JMT: default method resolved to JSIM');
                end
                line_debug(options, 'JMT: using JSIM method (discrete-event simulation), samples=%d, seed=%d', options.samples, options.seed);
                LineConsole.step('writing the JSIM model file');
                fname = self.writeJSIM(sn);
                if LineConsole.isActive()
                    LineConsole.substep('model written to %s', fname);
                elseif options.verbose
                    line_printf('JMT model: %s\n',fname);
                end
                LineConsole.step('running the JMT simulation engine as a subprocess');
                % Local JVM by default; a REST server if options.rest_url is set,
                % and Docker only when no JVM exists and the user consents.
                [status, cmdoutput] = self.jmtRun('sim', fname, options.seed, options);
                runtime = toc(Tstart);
                if status ~= 0 && options.verbose
                    line_printf('\nJMT command failed with status %d. Output:\n%s\n', status, cmdoutput);
                end
                LineConsole.step('parsing the JMT result files');
                self.getResults;
                if ~options.keep && isfolder(getFilePath(self))
                    rmdir(getFilePath(self),'s');
                end
                %if options.verbose
                %    line_printf('\nJMT analysis (seed: %d) completed. Runtime: %f seconds.\n',options.seed,runtime);
                %end
                if jmt150 && ~isempty(self.result.Avg.T)
                    % JMT 1.5.0 counts a job's arrival twice at a station inside a
                    % finite capacity region, so its Arrival Rate measure is not the
                    % station's: derive it by flow balance, as the jmva arm does.
                    ANst = sn_get_arvr_from_tput(sn, self.result.Avg.T(1:sn.nstations,:), getAvgTputHandles(self));
                    self.result.Avg.A(1:sn.nstations,:) = ANst(1:sn.nstations,:);
                end
                self.setAvgResults(self.result.Avg.Q,self.result.Avg.U,self.result.Avg.R,self.result.Avg.T,self.result.Avg.A,self.result.Avg.W,[],[],runtime,options.method,1);
                self.flagTimeout(options);

                % Set cache hit/miss ratios from JMT Cache Hit Rate metric
                for ind = 1:sn.nnodes
                    if sn.nodetype(ind) == NodeType.Cache
                        hitclass = sn.nodeparam{ind}.hitclass;
                        nclasses = length(hitclass);
                        actualhitprob = zeros(1, nclasses);
                        actualmissprob = zeros(1, nclasses);

                        % Check if JMT returned Cache Hit Rate metrics
                        fieldName = sprintf('node%d', ind);
                        if isfield(self.result, 'CacheHitRate') && isfield(self.result.CacheHitRate, fieldName)
                            actualhitprob = self.result.CacheHitRate.(fieldName);
                            actualmissprob = 1 - actualhitprob;
                        end

                        % Set the results on the Cache node
                        self.model.nodes{ind}.setResultHitProb(actualhitprob);
                        self.model.nodes{ind}.setResultMissProb(actualmissprob);

                        % Also update the cached sn struct directly
                        sn.nodeparam{ind}.actualhitprob = actualhitprob;
                        sn.nodeparam{ind}.actualmissprob = actualmissprob;
                        self.model.sn.nodeparam{ind}.actualhitprob = actualhitprob;
                        self.model.sn.nodeparam{ind}.actualmissprob = actualmissprob;
                    end
                end
            case {'transient'}
                options = self.getOptions;
                nreps = jmtReplications(options);
                line_debug(options, 'JMT: transient ensemble of %d JSIM replications', nreps);
                initSeed = self.options.seed;
                initTimeSpan = self.options.timespan;
                self.options.timespan(1) = self.options.timespan(2);
                if isfield(options,'timespan') && isfinite(options.timespan(2))
                    tu = [];
                    validReplications = 0;
                    for it=1:nreps
                        self.options.seed = initSeed + it -1;
                        TranSysStateAggr{it} = sampleSysAggr(self);
                        % Skip replications with empty or invalid time vectors
                        if isempty(TranSysStateAggr{it}.t) || ~isvector(TranSysStateAggr{it}.t)
                            line_warning(mfilename, 'Replication %d produced empty/invalid time series, skipping.', it);
                            continue;
                        end
                        validReplications = validReplications + 1;
                        if isempty(tu)
                            tu = TranSysStateAggr{it}.t;
                        else
                            % we need to limit the time series at the minimum
                            % as otherwise the predictor of the state cannot
                            % take into account constraints that exist on the
                            % state space
                            tumax = min(max(tu),max(TranSysStateAggr{it}.t));
                            tu = union(tu, TranSysStateAggr{it}.t);
                            tu = tu(tu<=tumax);
                        end
                    end
                    if validReplications == 0
                        line_error('LINE:external:JMT', mfilename, 'No valid replications produced. Cannot compute transient averages.');
                        return;
                    end
                    QNt = cellzeros(sn.nstations, sn.nclasses, length(tu), 2);
                    UNt = cellzeros(sn.nstations, sn.nclasses, length(tu), 2);
                    TNt = cellzeros(sn.nstations, sn.nclasses, length(tu), 2);
                    M = sn.nstations;
                    K = sn.nclasses;
                    for jst=1:M
                        for r=1:K
                            QNt{jst,r}(:,2) = tu;
                            UNt{jst,r}(:,2) = tu;
                            TNt{jst,r}(:,2) = tu;
                            if sn.nodetype(sn.stationToNode(jst)) == NodeType.Source
                                % sampleSysAggr logs no queue at a Source (its state is the Inf
                                % sentinel): it holds no jobs and emits at its arrival rate.
                                lambda = sn.rates(jst,r);
                                if isfinite(lambda) && lambda > 0
                                    TNt{jst,r}(:,1) = lambda;
                                end
                                continue
                            end
                            for it=1:nreps
                                % Skip invalid replications
                                if isempty(TranSysStateAggr{it}.t) || ~isvector(TranSysStateAggr{it}.t)
                                    continue;
                                end
                                qlenAt_t = interp1(TranSysStateAggr{it}.t, TranSysStateAggr{it}.state{jst}(:,r), tu,'previous');
                                avgQlenAt_t = qlenAt_t;
                                %avgQlenAt_t = cumsum(qlenAt_t .*[0;diff(tu)])./tu;
                                avgQlenAt_t(isnan(avgQlenAt_t))=0;
                                QNt{jst,r}(:,1) = QNt{jst,r}(:,1) + (1/validReplications) * avgQlenAt_t;
                            end
                            for it=1:nreps
                                % Skip invalid replications
                                if isempty(TranSysStateAggr{it}.t) || ~isvector(TranSysStateAggr{it}.t)
                                    continue;
                                end
                                if isfinite(sn.nservers(jst))
                                    occupancyAt_t = interp1(TranSysStateAggr{it}.t, min(TranSysStateAggr{it}.state{jst}(:,r),sn.nservers(jst)), tu,'previous')/sn.nservers(jst);
                                else % if delay we use queue-length
                                    occupancyAt_t = interp1(TranSysStateAggr{it}.t, TranSysStateAggr{it}.state{jst}(:,r), tu,'previous');
                                end
                                avgOccupancyAt_t = occupancyAt_t;
                                %avgOccupancyAt_t = cumsum(occupancyAt_t .*[0;diff(tu)])./tu;
                                avgOccupancyAt_t(isnan(avgOccupancyAt_t))=0;
                                UNt{jst,r}(:,1) = UNt{jst,r}(:,1) + (1/validReplications) * avgOccupancyAt_t;
                            end
                            %                         for it=1:options.iter_max
                            %                             departures = [0;diff(TranSysStateAggr{it}.state{j}(:,r))];
                            %                             departures(departures>0) = 0;
                            %                             departuresAt_t = abs(interp1(TranSysStateAggr{it}.t, cumsum(departures), tu, 'previous'));
                            %                             avgDeparturesAt_t = departuresAt_t./tu;
                            %                             avgDeparturesAt_t(isnan(avgDeparturesAt_t))=0;
                            %                             TNt{j,r}(:,1) = TNt{j,r}(:,1) + (1/options.iter_max) * avgDeparturesAt_t;
                            %                         end
                            if isfinite(sn.nservers(jst))
                                TNt{jst,r}(:,1) = UNt{jst,r}(:,1) * sn.nservers(jst) * sn.rates(jst,r);
                            else
                                TNt{jst,r}(:,1) = UNt{jst,r}(:,1) * sn.rates(jst,r);
                            end
                        end
                    end
                    runtime = toc(Tstart);
                    RNt = [];
                    CNt = [];
                    XNt = [];
                    self.setTranAvgResults(QNt,UNt,RNt,TNt,CNt,XNt,runtime);
                    self.result.Tran.Avg.U = UNt;
                    self.result.Tran.Avg.T = TNt;
                    self.result.Tran.Avg.Q = QNt;
                end
                self.options.seed = initSeed;
                self.options.timespan = initTimeSpan;
                self.result.('solver') = getName(self);
                self.result.runtime = runtime;
                %if options.verbose
                %   line_printf('\nJMT analysis (seed: %d) completed. Runtime: %f seconds.\n',options.seed,runtime);
                %end
            % 'jmva.ls'/'jmt.jmva.ls' are unreachable: listValidMethods dropped
            % them in b345d7d4e and the name gate refuses them here. Restoring
            % the pair means listValidMethods, the writeJMVA 'Logistic Sampling'
            % arm and jmtJmvaIsClosedOnly TOGETHER; listing alone runs exact MVA
            % under the ls label, since writeJMVA's otherwise emits 'MVA'.
            case {'jmva','jmva.amva','jmva.mva','jmva.recal','jmva.comom','jmva.chow','jmva.bs','jmva.aql','jmva.lin','jmva.dmlin','jmva.ls',...
                    'jmt.jmva','jmt.jmva.mva','jmt.jmva.amva','jmt.jmva.recal','jmt.jmva.comom','jmt.jmva.chow','jmt.jmva.bs','jmt.jmva.aql','jmt.jmva.lin','jmt.jmva.dmlin','jmt.jmva.ls'}
                line_debug(options, 'JMT: using JMVA method: %s', options.method);
                fname = self.writeJMVA(sn, getJMVATempPath(self), options); % the options this run was asked with
                if options.verbose
                    line_printf('JMT model: %s\n',fname);
                end
                % Same backend selection as the JSIM branch; see jmtRun.
                [status, cmdoutput] = self.jmtRun('mva', fname, options.seed, options);
                runtime = toc(Tstart);
                if status ~= 0 && options.verbose
                    line_printf('\nJMT command failed with status %d. Output:\n%s\n', status, cmdoutput);
                end
                self.getResults;
                if ~options.keep && isfolder(getFilePath(self))
                    rmdir(getFilePath(self),'s');
                end
                %if options.verbose
                %    line_printf('\nJMT analysis (method: %d) completed. Runtime: %f seconds.\n',options.method,runtime);
                %end
                 sn = self.model.getStruct();

                 % Compute average arrival rate at steady-state
                 TH = getAvgTputHandles(self);
                 AN = sn_get_arvr_from_tput(sn, self.result.Avg.T, TH);
                 self.setAvgResults(self.result.Avg.Q,self.result.Avg.U,self.result.Avg.R,self.result.Avg.T,AN,self.result.Avg.W,[],[],runtime,options.method,1);
            otherwise
                line_warning(mfilename,'This solver does not support the specified method. Setting to default.\n');
                self.options.method  = 'default';
                runAnalyzer(self);
        end
    otherwise
        % An unrecognised lang used to fall out with no results set, reported as "unable to return results for this model": a dispatch hole.
        line_error('LINE:input:Option', mfilename, sprintf(['SolverJMT does not know lang=''%s''. Use ' ...
            'lang=''matlab'', lang=''java'' or lang=''cpp''.'], char(options.lang)));
end
end
