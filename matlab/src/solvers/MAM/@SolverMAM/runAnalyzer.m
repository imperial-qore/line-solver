function runtime = runAnalyzer(self, options)
% RUNTIME = RUN()
% Run the solver

T0=tic;
if nargin<2
    options = self.getOptions;
end

% A LAL Composition: finite/infinite QBD or a network lowering, with state
% and action tables in place of station-class averages.
if isa(self.model, 'Composition')
    lal_mam_run(self, options);
    runtime = toc(T0);
    self.result.runtime = runtime;
    return
end
if any(strcmpi(char(options.method), {'finiteqbd', 'reachableqbd', 'infiniteqbd', 'jackson', 'parallelqbd', 'marked.thinning'}))
    line_error('LINE:unsupported:Method', mfilename, 'This MAM method requires a LAL Composition.');
end

[pyHandled, options, pyRuntime, timeoutGuard] = self.runAnalyzerPreamble(options, 'MAM'); %#ok<ASGLU> disarms options.timeout on return
if pyHandled
    runtime = pyRuntime;
    return
end

% runAnalyzerChecks subsumes the coarse supports() test; see _kb/06-solver-catalog.md for rationale
verboseGuard = self.runAnalyzerChecks(options); %#ok<NASGU> restores the caller verbosity on return

sn = self.getStruct();
% Finite Capacity Region: MAM does not enforce the aggregate per-region job
% limit and would silently return the unconstrained answer.
if isfield(sn,'nregions') && sn.nregions > 0
    line_error('LINE:unsupported:Region', mfilename,'This model uses a Finite Capacity Region (addRegion), which is not supported by SolverMAM. Use SolverCTMC, SolverJMT, SolverSSA or SolverLDES, or setCapacity for a single-station limit.');
end

Solver.resetRandomGeneratorSeed(options.seed);


%options.lang = 'java';

switch options.lang
    case 'java'
        line_debug(options, 'MAM: using lang=java, delegating to JLINE');
        res = JavaBackend().getAvg(self, options, 'Tic', T0, 'LogNormConst', NaN);
        LineBackend.store(self, res);
        runtime = res.runtime;
        return
    case 'matlab'
        line_debug(options, 'MAM: using lang=matlab');
        sn = getStruct(self);

        % Check if transient analysis is requested
        isTran = length(options.timespan) >= 2 && ~isinf(options.timespan(2));

        if isTran && strcmp(options.method, 'ldqbd')
            if mam_transient_qbd_applicable(sn)
                % Correlated MAP arrival/service or non-Poisson arrival: use the
                % Laplace-domain transient QBD solver on the true MAP blocks.
                line_debug(options, 'MAM: transient analysis via Laplace transient QBD');
                [Qt, Ut, Tt] = solver_mam_transient_qbd(sn, options);
            else
                line_debug(options, 'MAM: transient analysis via standard QBD');
                sn = sn_nonmarkov_toph(sn, options);
                [Qt, Ut, Tt] = solver_mam_ldqbd_transient(sn, options);
            end
            Rt = cell(size(Qt));
            Xt = cell(1, sn.nclasses);
            Ct = cell(1, sn.nclasses);
            runtime = toc(T0);
            self.setTranAvgResults(Qt, Ut, Rt, Tt, Ct, Xt, runtime);
        elseif true%~snHasMultipleClosedClasses(sn)
            line_debug(options, 'MAM: calling solver_mam_analyzer (method=%s)', options.method);
            % Call solver_mam_analyzer - percResults is optional 10th output
            [QN,UN,RN,TN,CN,XN,~,actualmethod,iter,percResults] = solver_mam_analyzer(sn, options);
            T = getAvgTputHandles(self);
            AN=sn_get_arvr_from_tput(sn, TN, T);

            runtime=toc(T0);
            if strcmp(options.method,'default')
                self.setAvgResults(QN,UN,RN,TN,AN,[],CN,XN,runtime,['default/' actualmethod],iter);
            else
                self.setAvgResults(QN,UN,RN,TN,AN,[],CN,XN,runtime,options.method,iter);
            end

            % Store percentile results if FJ_codes was used
            if ~isempty(percResults)
                self.result.Percentile = percResults;
            end
        else
            line_warning(mfilename,'SolverMAM supports at most a single closed class.\n');
            runtime=toc(T0);
            self.setAvgResults([],[],[],[],[],[],[],[],runtime,options.method,0);
        end
end
end
