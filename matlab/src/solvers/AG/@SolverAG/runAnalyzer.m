function runtime = runAnalyzer(self, options)
% RUNTIME = RUNANALYZER(OPTIONS)
% Run the agent-based (RCAT) solver

T0=tic;
if nargin<2
    options = self.getOptions;
end
if isa(self.model,'Composition')
    % Finite LAL composition: exact CTMC, RCAT, mean-field or grouped
    % analysis, stored in self.result.lal (see lal_ag_run).
    lal_ag_run(self, options);
    runtime = toc(T0);
    return
end

[pyHandled, options, pyRuntime, timeoutGuard] = self.runAnalyzerPreamble(options, 'AG'); %#ok<ASGLU> disarms options.timeout on return
if pyHandled
    runtime = pyRuntime;
    return
end

% runAnalyzerChecks subsumes the coarse supports() test; see _kb/06-solver-catalog.md for rationale
verboseGuard = self.runAnalyzerChecks(options); %#ok<NASGU> restores the caller verbosity on return

sn = self.getStruct();
% Finite Capacity Region: the RCAT decomposition has no aggregate per-region
% job limit and would silently return the unconstrained answer.
if isfield(sn,'nregions') && sn.nregions > 0
    line_error('LINE:unsupported:Region', mfilename,'This model uses a Finite Capacity Region (addRegion), which is not supported by SolverAG. Use SolverCTMC, SolverJMT, SolverSSA or SolverLDES, or setCapacity for a single-station limit.');
end

Solver.resetRandomGeneratorSeed(options.seed);

switch options.lang
    case 'java'
        line_debug(options, 'AG: using lang=java, delegating to JLINE');
        res = JavaBackend().getAvg(self, options, 'Tic', T0, 'LogNormConst', NaN);
        LineBackend.store(self, res);
        runtime = res.runtime;
        return
    case 'matlab'
        line_debug(options, 'AG: calling solver_ag_analyzer (method=%s)', options.method);
        [QN,UN,RN,TN,CN,XN,~,actualmethod,iter,percResults] = solver_ag_analyzer(sn, options);
        T = getAvgTputHandles(self);
        AN=sn_get_arvr_from_tput(sn, TN, T);

        runtime=toc(T0);
        if strcmp(options.method,'default')
            self.setAvgResults(QN,UN,RN,TN,AN,[],CN,XN,runtime,['default/' actualmethod],iter);
        else
            % Store what ran, not what was asked: 'exact' falls back to inap
            % and must not banner the approximation as exact.
            self.setAvgResults(QN,UN,RN,TN,AN,[],CN,XN,runtime,actualmethod,iter);
        end

        if ~isempty(percResults)
            self.result.Percentile = percResults;
        end
end
end
