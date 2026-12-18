function runtime = runAnalyzer(self, options)
% RUNTIME = RUNANALYZER(OPTIONS)
% Run the solver

if nargin<2
    options = self.options;
end

% One wall-clock budget for the whole selection: every candidate tried below
% arms options.timeout INSIDE this frame, so it draws on what is left rather
% than restarting the clock (see lineTimeoutArm).
timeoutGuard = lineTimeoutArm(options); %#ok<NASGU> disarms options.timeout on return

self.result = [];

% Reset random seed
Solver.resetRandomGeneratorSeed(options.seed);

line_debug('AUTO solver starting: method=%s, lang=%s, model=%s', options.method, options.lang, class(self.model));

% The bridges receive AUTO's selection method name, not the delegate's method: the
% constructor resets options.method, so without this every mode would arrive as
% 'default' on the JAR and native-python sides.
if ~strcmp(options.lang,'matlab') && ~strcmp(self.selectionMode,'default')
    options.method = self.selectionMode;
end

% Check if using Java backend
switch options.lang
    case 'python'
        line_debug(options, 'AUTO: using lang=python, delegating to native line_solver');
        res = PythonBackend().getAvg(self, options);
        LineBackend.store(self, res);
        runtime = res.runtime;
        return
    case 'cpp'
        % The CHOSEN candidate is what runs under lang='cpp'. line-cli's own
        % `-s auto` re-runs its chooser on the C++ side and can pick a different
        % engine than the one this heuristic reported, which would leave the
        % selection this solver announces unattributable to the numbers.
        line_debug(options, 'AUTO: using lang=cpp, delegating the chosen solver to the C++ line-cli');
        chosenSolver = self.chooseSolver('getAvg');
        CPPLINE.solverToken(chosenSolver.getName()); % refuse a wrapper by name
        if ~chosenSolver.supports(self.model)
            line_error('LINE:unsupported:Backend', mfilename, sprintf(['AUTO chose %s for this model, which does not ' ...
                'support it; lang=''cpp'' delegates the chosen solver rather than trying ' ...
                'the candidates in turn, so there is no fallback here. Use lang=''matlab''.'], ...
                chosenSolver.getName()));
        end
        cppOptions = chosenSolver.getOptions();
        cppOptions.lang = 'cpp';
        if isfield(options,'arith')
            cppOptions.arith = options.arith;
        end
        runtime = chosenSolver.runAnalyzer(cppOptions);
        self.result = chosenSolver.result;
        self.result.('solver') = self.getName();
        self.result.SelectedSolver = chosenSolver.getName();
        return
    case 'java'
        % Use Java SolverAUTO
        res = JavaBackend().getAvg(self, options);
        LineBackend.store(self, res);
        runtime = res.runtime;
        self.result.SelectedSolver = char(res.jsolver.result.selectedSolver);
        return
    case 'matlab'
        % Fall through to MATLAB implementation below
end

runtime = self.delegate('runAnalyzer', 1, options);
end
