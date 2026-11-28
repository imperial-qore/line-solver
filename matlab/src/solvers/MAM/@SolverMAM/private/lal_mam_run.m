function lal_mam_run(self, options)
% LAL_MAM_RUN(SELF, OPTIONS) SolverMAM analysis of a LAL Composition.
%
% MATLAB port of the Composition branch of solver_mam.SolverMAM.runAnalyzer.
% Finite compositions are solved as a finite level-dependent QBD
% ('finiteqbd', Cartesian phases, falling back to 'reachableqbd' on
% 'default'), or by offered-traffic reduction ('compress'/'interpos') when
% the exact QBD exceeds lal_max_phases/lal_max_states. A single unbounded
% queue is an infinite QBD ('infiniteqbd'). Several unbounded queues use a
% network lowering: 'jackson' (product form), 'parallelqbd' (independent
% QBDs over shared exact sources), 'dec.source' (MAP decomposition through
% the native SolverMAM) or 'marked.thinning' (marked-traffic visit thinning).
%
% The result struct and both tables carry the provenance in
% Properties.UserData (method, exact, truncated, fallback_reason).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
comp = self.model;
method = lower(char(options.method));
defaults = SolverMAM.defaultOptions();
if ~lal_native_lang(options, defaults)
    line_error('LINE:unsupported:Language', mfilename, 'LAL MAM requires lang=''matlab''.');
end
sig = lal_mam_signature(self, options);
snapshot = sig.model;
truncated = sig.truncated;
% As Python's supportsModelMethod: a refused embedded-network lowering is
% the reason given, ahead of the structural gate on the unlowered model.
if ~isempty(self.lalLoweringReason_)
    ok = false;
    reason = self.lalLoweringReason_;
else
    [ok, reason] = lal_mam_supports(snapshot, method, options);
end
if ~ok
    line_error('LINE:unsupported:Method', mfilename, '%s', reason);
end
if ~isequaln(options.config, defaults.config) || ~isequal(options.timespan, defaults.timespan) ...
        || ~isequal(options.cutoff, defaults.cutoff)
    line_error('LINE:unsupported:Option', mfilename, 'Finite QBD does not support config, timespan or cutoff options.');
end
if isfinite(options.timeout)
    line_error('LINE:unsupported:Option', mfilename, 'LAL MAM does not implement a timeout option.');
end
maxPhases = options.lal_max_phases;
maxStates = options.lal_max_states;
levelName = lal_mam_level_name(options);
maxIter = options.iter_max;
tol = options.tol;
if ~isnumeric(tol) || ~isscalar(tol) || ~isreal(tol) || ~isfinite(tol) || tol <= 0 || ...
        ~isnumeric(maxIter) || ~isscalar(maxIter) || ~isreal(maxIter) || ~isfinite(maxIter) || ...
        maxIter <= 0 || maxIter ~= round(maxIter)
    line_error('LINE:input:Argument', mfilename, 'LAL MAM tol and max_iter must be finite and positive');
end
netOpts = lal_mam_network_opts(options);
agents = snapshot.agents;
unbounded = find(arrayfun(@(a) logical(a.unbounded_queue), agents));
hasUnbounded = ~isempty(unbounded);
trafficMethod = lower(char(options.lal_traffic_method));
fallbackReason = [];
result = [];
useNetwork = numel(unbounded) > 1 || any(strcmp(method, {'jackson', 'dec.source', 'parallelqbd', 'marked.thinning'}));
jacksonMatch = []; mapMatch = []; parallelMatch = [];
if useNetwork
    jacksonMatch = lal_jackson_recognize(snapshot);
    mapMatch = lal_map_network_recognize(snapshot, false);
    parallelMatch = lal_parallel_qbd_recognize(snapshot);
end
if useNetwork && (strcmp(method, 'jackson') || (strcmp(method, 'default') && ~isempty(jacksonMatch)))
    result = lal_jackson_solve(snapshot, maxStates, truncated);
elseif useNetwork && (strcmp(method, 'parallelqbd') || (strcmp(method, 'default') && ~isempty(parallelMatch) ...
        && any(strcmp(trafficMethod, {'auto', 'exact'}))))
    try
        result = lal_parallel_qbd_solve(comp, maxPhases, maxStates, maxIter, tol);
    catch err
        if ~strcmp(method, 'default') || ~strcmp(err.identifier, 'LINE:unsupported:StateSpace')
            rethrow(err);
        end
        splitMatch = lal_map_network_recognize(snapshot, true);
        if isempty(splitMatch)
            rethrow(err);
        end
        fallbackReason = ['Exact parallel QBD exceeded a resource limit: ', err.message];
        if ~isempty(mapMatch)
            result = lal_map_network_solve(snapshot, netOpts, truncated);
        else
            result = lal_marked_network_solve(snapshot, netOpts, truncated);
        end
    end
elseif useNetwork && (strcmp(method, 'marked.thinning') || (strcmp(method, 'default') && isempty(mapMatch)))
    result = lal_marked_network_solve(snapshot, netOpts, truncated);
elseif useNetwork
    result = lal_map_network_solve(snapshot, netOpts, truncated);
elseif ~hasUnbounded && strcmp(method, 'reachableqbd')
    result = lal_reachable_qbd_solve(snapshot, maxPhases, maxStates, levelName, truncated);
elseif strcmp(trafficMethod, 'auto')
    if hasUnbounded
        level = unbounded(1);
    else
        level = lal_mam_structure(snapshot, Inf, Inf, levelName);
    end
    others = setdiff(1:numel(agents), level);
    phaseCount = prod(arrayfun(@(a) numel(agents(a).states), others));
    boundary = phaseCount * numel(agents(level).states);
    if phaseCount > maxPhases || boundary > maxStates
        fallbackReason = sprintf('Exact QBD requires %s phases and %s boundary states, exceeding configured limits.', ...
            lal_mam_int2str(phaseCount), lal_mam_int2str(boundary));
        if ~hasUnbounded
            try
                result = lal_reachable_qbd_solve(snapshot, maxPhases, maxStates, levelName, truncated);
            catch err
                if ~strcmp(err.identifier, 'LINE:unsupported:StateSpace')
                    rethrow(err);
                end
                result = [];
            end
        end
        if isempty(result)
            if numel(agents) > 2
                trafficMethod = 'interpos';
            else
                trafficMethod = 'compress';
            end
        end
    else
        trafficMethod = 'exact';
    end
end
if isempty(result)
    if hasUnbounded && strcmp(trafficMethod, 'exact')
        result = lal_infinite_qbd_solve(snapshot, maxPhases, maxStates, levelName, maxIter, tol, truncated);
    elseif strcmp(trafficMethod, 'exact')
        try
            result = lal_qbd_solve(snapshot, maxPhases, maxStates, levelName, truncated);
        catch err
            if ~strcmp(method, 'default') || (isempty(strfind(err.message, 'unique closed class')) ...
                    && ~strcmp(err.identifier, 'LINE:unsupported:Numerical')) %#ok<STREMP>
                rethrow(err);
            end
            result = lal_reachable_qbd_solve(snapshot, maxPhases, maxStates, levelName, truncated);
            fallbackReason = sprintf('Cartesian QBD could not be used (%s); restricted to initial reachability.', err.message);
        end
    else
        if hasUnbounded
            levelAgent = agents(unbounded(1)).name;
        else
            level = lal_mam_structure(snapshot, Inf, Inf, levelName);
            levelAgent = agents(level).name;
        end
        result = lal_traffic_solve_reduced(comp, levelAgent, trafficMethod, lower(char(options.lal_compress_method)), ...
            options.lal_fit_time, options.lal_fit_tolerance, maxPhases, maxStates, maxIter, tol);
    end
end
if isempty(fallbackReason) && isfield(result, 'fallback_reason')
    fallbackReason = result.fallback_reason;
end
result.fallback_reason = fallbackReason;
if ~isfield(result, 'traffic'), result.traffic = []; end
if ~isempty(fallbackReason)
    if isstruct(result.traffic)
        result.traffic.fallback_reason = fallbackReason;
    end
    result.state_table.Properties.UserData.fallback_reason = fallbackReason;
    result.action_table.Properties.UserData.fallback_reason = fallbackReason;
    if isfield(result, 'queue_measures') && istable(result.queue_measures)
        result.queue_measures.Properties.UserData.fallback_reason = fallbackReason;
    end
end
if comp.lalLowered_
    % some recognizers name rows agent.action; a lowered model reads them as
    % LINE node events (Q.DEP[Jobs]); getQueueTable keeps the per-route rows
    % it needs in raw_action_table
    result.raw_action_table = result.action_table;
    result.action_table = lal_mam_relabel(result.action_table, comp.lalLabels_);
end
if ~lal_signature_equal(lal_mam_signature(self, options), sig)
    line_error('LINE:unsupported:Model', mfilename, ...
        'The LAL model or solver options changed during MAM analysis; retry with a stable snapshot.');
end
self.result = struct('solver', self.getName(), 'lal', result);
self.result.lalSignature = sig;
end
