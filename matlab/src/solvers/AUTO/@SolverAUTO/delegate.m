function varargout = delegate(self, method, nretout, varargin)
% Try the eligible delegates in order, probing each strict-mode alternative
% only after its predecessor fails.
analyzing = strcmp(method, 'runAnalyzer');
if analyzing
    metric = 'getAvg';
    overrides = SolverAUTO.optionsDelta(varargin{1}, self.options);
else
    metric = method;
    timeoutGuard = lineTimeoutArm(self.options); %#ok<NASGU>
end
remaining = [];
token = '';
if numel(self.solvers) == 1
    proposed = self.solvers;
elseif strcmp(self.selectionMode, 'exact')
    [first, remaining, token] = self.chooseSolverExact(metric);
    proposed = {first};
elseif strcmp(self.selectionMode, 'sim')
    [first, remaining] = self.chooseSolverSim(metric);
    proposed = {first};
else
    first = self.chooseSolver(metric);
    proposed = self.candidates;
    % A ranked solver has passed its model/method gate. Put it first once.
    proposed = [{first}, proposed(~cellfun(@(s) isequal(s, first), proposed))];
end

lastError = [];
for k = 1:(numel(proposed) + numel(remaining))
    if k <= numel(proposed)
        solver = proposed{k};
    else
        solver = self.chooseSolverRanked(remaining(k-numel(proposed)), token);
        if isempty(solver)
            continue
        end
    end
    try
        if numel(self.solvers) > 1 && ~any(strcmp(self.selectionMode, {'exact','sim'})) ...
                && ~solver.supports(self.model) && ~(isa(solver, 'SolverMAM') && self.ispnPreferred())
            continue
        end
        LineConsole.substep('chose %s for %s', class(solver), metric);
        if analyzing
            candidateOptions = solver.getOptions();
            opts = Solver.mergeOptions(overrides, candidateOptions);
            if any(strcmp(self.selectionMode, {'exact','sim'}))
                opts.method = candidateOptions.method;
            end
            if isa(solver, 'SolverENV')
                previous = solver.getOptions();
                restore = onCleanup(@() solver.setOptions(previous));
                solver.setOptions(opts);
                started = tic;
                solver.runAnalyzer();
                varargout{1} = toc(started);
                clear restore
            else
                varargout{1} = solver.runAnalyzer(opts);
            end
            if ~isempty(solver.result)
                self.result = solver.result;
                self.result.solver = self.getName();
                self.result.SelectedSolver = solver.getName();
            end
        else
            [varargout{1:nretout}] = solver.(method)(varargin{:});
        end
        return
    catch ME
        if numel(proposed) == 1 && isempty(remaining)
            rethrow(ME);
        end
        self.candidateFailed(ME, class(solver));
        lastError = ME;
    end
end
if ~isempty(lastError)
    rethrow(lastError);
end
line_error('LINE:unsupported:Structure', mfilename, 'No candidate solver supports method ''%s''.', metric);
end
