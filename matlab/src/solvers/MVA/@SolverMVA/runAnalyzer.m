function runtime = runAnalyzer(self, options)
% RUNTIME = RUNANALYZER(OPTIONS)
% Run the solver

if nargin<2
    options = self.getOptions;
end

% Wall-clock time-budget launch marker (see options.timeout / lineTimeoutExceeded)
options.timeout_tic = tic;

[pyHandled, options, pyRuntime] = self.runAnalyzerPreamble(options, 'MVA');
if pyHandled
    runtime = pyRuntime;
    return
end

verboseGuard = self.runAnalyzerChecks(options); %#ok<NASGU> restores the caller verbosity on return

sn = self.getStruct();
% a non-Markovian reneging patience is refused by name, also with enableChecks off
patWhy = sn_patience_refusal(sn);
if ~isempty(patWhy)
    line_error('LINE:unsupported:Structure', mfilename, patWhy);
end
% Finite Capacity Region: MVA does not enforce the aggregate per-region job
% limit and would silently return the unconstrained product-form answer.
if isfield(sn,'nregions') && sn.nregions > 0
    line_error('LINE:unsupported:Region', mfilename,'This model uses a Finite Capacity Region (addRegion), which is not supported by SolverMVA. Use SolverCTMC, SolverSSA, SolverLDES or SolverJMT, or setCapacity for a single-station limit.');
end
if sn_has_immfeed(sn)
    line_warning(mfilename,'SolverMVA does not handle immediate feedback (immfeed); the solver will treat self-loops as class-switching with re-queueing.\n');
end

Solver.resetRandomGeneratorSeed(options.seed);


iter = 0;
%options.lang='java';

switch options.lang
    case 'java'
        line_debug(options, 'MVA: using lang=java, delegating to JLINE');
        % carry the JAR-side fork-join (MMT) iterate across the rebuilt JLINE solver;
        % see _kb/06-solver-catalog.md (MVA section) on the fork-join fixed point
        prepare = [];
        if options.config.fj_warmstart && ~isempty(self.fjForkLambda)
            prepare = @(js) js.setForkWarmStart(JLINE.from_line_matrix(self.fjForkLambda));
        end
        res = JavaBackend().getAvg(self, options, 'Prepare', prepare, 'Cache', 'full', ...
            'RefreshStruct', true, 'LogNormConst', NaN);
        if self.model.hasFork
            self.fjForkLambda = JLINE.from_jline_matrix(res.jsolver.getForkWarmStart());
        end
        LineBackend.store(self, res);
        runtime = res.runtime;
        return
    case 'matlab'
        line_debug(options, 'MVA: using lang=matlab');
        % solver-agnostic fork-join fixed point (fjFixedPoint) driven with
        % mvaDispatch as callback; see _kb/06-solver-catalog.md (MVA section)
        fjres = self.fjFixedPoint(options, @(sn_, opt_) self.mvaDispatch(sn_, opt_));
        QN = fjres.QN; UN = fjres.UN; RN = fjres.RN; TN = fjres.TN;
        CN = fjres.CN; XN = fjres.XN; lG = fjres.lG;
        runtime = fjres.runtime; iter = fjres.iter; method = fjres.method;
        actualmethod = fjres.actualmethod;

        sn = self.model.getStruct();

        % Compute average residence time at steady-state
        AN = sn_get_arvr_from_tput(sn, TN, self.getAvgTputHandles());
        % the open retrieval analyzer books its fetches to the read class, which sn.rt does not route from the
        % Cache, so it supplies the fetch stations' arrival rates itself (NaN elsewhere)
        if isfield(fjres, 'AN') && ~isempty(fjres.AN) && isequal(size(fjres.AN), size(AN))
            setA = ~isnan(fjres.AN);
            AN(setA) = fjres.AN(setA);
        end
        WN = sn_get_residt_from_respt(sn, RN, self.getAvgResidTHandles());
        if strcmp(method,'default') && ~isempty(actualmethod)
            self.setAvgResults(QN,UN,RN,TN,AN,WN,CN,XN,runtime,['default/' actualmethod],iter);
        else
            self.setAvgResults(QN,UN,RN,TN,AN,WN,CN,XN,runtime,method,iter);
        end
        self.result.FJ = fjres.FJ; % fork-join section metrics, see getAvgFJ
        self.result.Prob.logNormConstAggr = lG;
        if lineTimeoutExceeded(options)
            self.result.Avg.timedOut = true;
            line_warning(mfilename,'Solver stopped after the wall-clock time budget (options.timeout=%gs) was exceeded; returning the interim solution.\n', options.timeout);
        end
end
end


