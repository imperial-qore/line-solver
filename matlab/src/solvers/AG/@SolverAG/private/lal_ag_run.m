function lal_ag_run(self, options)
% LAL_AG_RUN(SELF, OPTIONS) SolverAG analysis of a finite LAL Composition.
%
% Port of the Composition branch of the native Python SolverAG.runAnalyzer.
% 'default'/'ctmc' enumerate the reachable CTMC (lal_ctmc_solve) with
% max_states = options.lal_ctmc_max_states; 'default' falls back, on
% LINE:unsupported:StateSpace, to 'inaprc' when its structural conditions
% hold and to 'meanfield' otherwise, and tries the exact RCAT certificate on
% an inaprc fallback. 'rcat' solves the inaprc fixed point and requires the
% exact certificate (LINE:unsupported:ProductForm otherwise). 'meanfield'
% and 'grouped' are the independent-marginal approximations. The result is
% stored in self.result.lal; both tables carry the provenance in
% Properties.UserData (method, exact, truncated, fallback_reason, ...).
comp = self.model;
if ~lal_native_lang(options, SolverAG.defaultOptions())
    line_error('LINE:unsupported:Language', mfilename, 'SolverAG LAL compositions currently require lang=''matlab''.');
end
method = lower(char(options.method));
sig = lal_ag_signature(self, options);
snapshot = sig.model;
truncated = sig.truncated;
[ok, reason] = lal_ag_supports(snapshot, method, options);
if ~ok
    line_error('LINE:unsupported:Method', mfilename, '%s', reason);
end
fallbackReason = [];
result = [];
if any(strcmp(method, {'default', 'ctmc'}))
    try
        solved = lal_ctmc_solve(comp, 'maxStates', options.lal_ctmc_max_states, 'snapshot', snapshot);
        result = struct('stateTable', solved.stateTable, 'actionTable', solved.actionTable, ...
            'method', 'ctmc', 'exact', true, 'states', {solved.states}, ...
            'probabilities', solved.probabilities, 'diagnostics', []);
    catch err
        if ~strcmp(method, 'default') || ~strcmp(err.identifier, 'LINE:unsupported:StateSpace')
            rethrow(err);
        end
        if ~isempty(lal_model_features(snapshot))
            rethrow(err);   % no approximate method reads the extended actions
        end
        fallbackReason = lal_ag_message(err);
        if lal_ag_supports(snapshot, 'inaprc', options)
            method = 'inaprc';
        else
            method = 'meanfield';
        end
    end
end
if any(strcmp(method, {'inap', 'inaprc', 'rcat'}))
    solveMethod = method;
    if strcmp(method, 'rcat'), solveMethod = 'inaprc'; end
    try
        result = lal_rcat_solve(snapshot, options.tol, options.iter_max, solveMethod);
    catch err
        if isempty(fallbackReason)
            rethrow(err);
        end
        error('LINE:unsupported:StateSpace', '%s AG decomposition also refused the model: %s', ...
            fallbackReason, lal_ag_message(err));
    end
    if ~result.converged
        noconvergence(sprintf('SolverAG LAL %s did not converge within the iteration limit.', method));
    end
    if strcmp(method, 'rcat') || ~isempty(fallbackReason)
        [result, certified, why] = lal_rcat_certify_result(snapshot, result, options.tol);
        if strcmp(method, 'rcat') && ~certified
            error('LINE:unsupported:ProductForm', 'RCAT product form could not be certified: %s', why);
        end
        if ~isempty(fallbackReason) && ~certified
            result.diagnostics.certificate_reason = why;
        end
    end
end
if strcmp(method, 'meanfield')
    try
        result = lal_meanfield_solve(snapshot, options.tol, options.iter_max);
    catch err
        if isempty(fallbackReason)
            rethrow(err);
        end
        error('LINE:unsupported:StateSpace', '%s Mean-field decomposition also refused the model: %s', ...
            fallbackReason, lal_ag_message(err));
    end
    if ~result.converged
        noconvergence('SolverAG LAL meanfield did not converge within the iteration limit.');
    end
end
if strcmp(method, 'grouped')
    result = lal_grouped_solve(comp, snapshot, options.groups, options.group_max_states, ...
        options.tol, options.iter_max, truncated);
    if ~result.converged
        noconvergence('SolverAG LAL grouped did not converge within the iteration limit.');
    end
end
% A flattened LINE import with an explicit cutoff represents that finite
% truncation, not the original unbounded network.
result.truncated = truncated;
if truncated && result.exact
    result.exact = false;
end
if strcmp(method, 'ctmc') || (strcmp(method, 'default') && isempty(fallbackReason))
    result.exact = ~truncated;
end
result.fallbackReason = fallbackReason;
result.stateTable.Properties.UserData = provenance(result.stateTable.Properties.UserData, result, fallbackReason);
result.actionTable.Properties.UserData = provenance(result.actionTable.Properties.UserData, result, fallbackReason);
self.result = struct('solver', self.getName(), 'lal', result);
self.result.lalSignature = sig;
end

function prov = provenance(prov, result, fallbackReason)
if ~isstruct(prov), prov = struct(); end
prov.method = result.method;
prov.exact = result.exact;
prov.truncated = result.truncated;
prov.fallback_reason = fallbackReason;
end

function noconvergence(msg)
% lineStart runs 'warning off', so a bare warning() never reached a LINE
% session: an unconverged LAL result was reported with no notice at all. When
% the warning is enabled it is raised as before (verifyWarning, try/catch on
% warnings-as-errors); otherwise it is printed like every other LINE warning,
% and lastwarn still carries the identifier for programmatic checks.
id = 'LINE:SolverAG:NoConvergence';
st = warning('query', id);
if strcmp(st.state, 'on')
    warning(id, '%s', msg);
else
    line_warning_always(mfilename, '%s', msg);
    lastwarn(msg, id);
end
end
