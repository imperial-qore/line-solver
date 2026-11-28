function runtime = runAnalyzer(self, options)
% RUNTIME = RUNANALYZER(OPTIONS)
% Run the solver

if nargin<2
    options = self.getOptions;
end

[pyHandled, options, pyRuntime, timeoutGuard] = self.runAnalyzerPreamble(options, 'MVA'); %#ok<ASGLU> disarms options.timeout on return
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
% a closed chain whose (station,class) routing has several closed sets would be
% normalized over all of them at once; see sn_reducible_chain_refusal
redWhy = sn_reducible_chain_refusal(sn);
if ~isempty(redWhy)
    line_error('LINE:unsupported:Structure', mfilename, redWhy);
end
% Finite Capacity Region: MVA does not enforce the aggregate per-region job
% limit and would silently return the unconstrained product-form answer.
% The one exception is method 'oqnrc' (or 'default' resolved to it), the
% Buitenhek-van Houtum-Zijm approximate MVA for an open network inside one
% region; solver_oqnrc refuses a model outside its scope with the reason.
if isfield(sn,'nregions') && sn.nregions > 0
    if ~strcmp(self.resolveMethod(options), 'oqnrc')
        line_error('LINE:unsupported:Region', mfilename,'This model uses a Finite Capacity Region (addRegion), which SolverMVA supports only through method ''oqnrc'' (an open network whose stations all sit in one region). Use SolverCTMC, SolverSSA, SolverLDES or SolverJMT, or setCapacity for a single-station limit.');
    elseif strcmp(options.lang, 'matlab')
        T0 = tic;
        [QN,UN,RN,TN,CN,XN,iter,fcr] = solver_oqnrc(sn, options);
        runtime = toc(T0);
        AN = sn_get_arvr_from_tput(sn, TN, self.getAvgTputHandles());
        WN = sn_get_residt_from_respt(sn, RN, self.getAvgResidTHandles());
        % region pseudo-row after the stations (LDES/JMT convention)
        QN = [QN; fcr.QNfcr]; UN = [UN; NaN(1,sn.nclasses)]; RN = [RN; fcr.RNfcr];
        TN = [TN; fcr.TNfcr]; WN = [WN; fcr.RNfcr]; AN = [AN; NaN(1,sn.nclasses)];
        self.result.FCR.TNfcr = fcr.TNfcr;
        self.result.FCR.DropRateNfcr = fcr.DropRateNfcr;
        if strcmp(options.method, 'default')
            self.setAvgResults(QN,UN,RN,TN,AN,WN,CN,XN,runtime,'default/oqnrc',iter);
        else
            self.setAvgResults(QN,UN,RN,TN,AN,WN,CN,XN,runtime,'oqnrc',iter);
        end
        return
    end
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
        if ~isempty(actualmethod) && ~isempty(SolverMVA.qsysPrioVariant(sn))
            % exact class-deadline tardiness of the priority M/M/c queue, see getAvgTard
            [self.result.Avg.Tard, self.result.Avg.SysTard] = solver_mva_qsys_prio_tardiness(sn, actualmethod);
        end
        self.result.Prob.logNormConstAggr = lG;
        self.flagTimeout(options);
end
end


