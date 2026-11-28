function capability = getCompositionCapabilities(self)
% CAPABILITY = GETCOMPOSITIONCAPABILITIES(SELF)
% Describe the LAL binding of SolverMAM before solving, including runtime
% conditions: requested and selected method, support and reason,
% exactness, conditions, transformations, limits, measures and the
% measures that are unavailable. After a run on the unchanged model the
% selected method, exactness and fallback reason come from the result.
if ~isa(self.model, 'Composition')
    line_error('LINE:unsupported:Model', mfilename, 'Composition capabilities require a LAL composition.');
end
options = self.getOptions();
% As Python: the method is reported as requested (not case-folded), and the
% gate is supportsModelMethod, so a stored embedded-network lowering refusal
% is the reason given.
method = char(options.method);
snapshot = self.model.getModel();
[ok, reason] = self.supportsModelMethod(method);
trafficMethod = char(options.lal_traffic_method);
unboundedCount = sum(arrayfun(@(a) logical(a.unbounded_queue), snapshot.agents));
hasUnbounded = unboundedCount > 0;
jackson = false; mapNetwork = false; parallel = false; markedNetwork = false;
if unboundedCount > 1 || any(strcmp(method, {'jackson', 'dec.source', 'parallelqbd', 'marked.thinning'}))
    jackson = ~any(strcmp(method, {'dec.source', 'parallelqbd', 'marked.thinning'})) ...
        && ~isempty(lal_jackson_recognize(snapshot));
    if ~jackson
        parallel = ~any(strcmp(method, {'dec.source', 'marked.thinning'})) ...
            && any(strcmp(trafficMethod, {'auto', 'exact'})) && ~isempty(lal_parallel_qbd_recognize(snapshot));
        if ~parallel
            mapNetwork = ~any(strcmp(method, {'parallelqbd', 'marked.thinning'})) ...
                && ~isempty(lal_map_network_recognize(snapshot, false));
            markedNetwork = ~mapNetwork;
        end
    end
end
selected = [];
exactness = [];
if ok
    if jackson
        selected = 'jackson';
    elseif mapNetwork
        selected = 'dec.source';
    elseif parallel
        selected = 'parallelqbd';
    elseif markedNetwork
        selected = 'marked.thinning';
    elseif hasUnbounded
        selected = 'infiniteqbd';
    elseif strcmp(method, 'reachableqbd')
        selected = 'reachableqbd';
    else
        selected = 'finiteqbd';
    end
    if mapNetwork || markedNetwork
        exactness = 'approximate';
    elseif any(strcmp(trafficMethod, {'exact', 'auto'}))
        exactness = 'conditional';
    else
        exactness = 'approximate';
    end
end
conditions = {'Events change the selected level by at most one.', 'The block system is numerically solvable.'};
if markedNetwork || jackson || mapNetwork || parallel
    conditions{end+1} = 'Routing is open and every queue is stable.';
elseif hasUnbounded
    conditions{end+1} = 'The homogeneous phase process has one closed class and negative drift.';
else
    conditions{end+1} = 'The Cartesian method requires a unique closed class; reachableqbd handles multiple classes.';
end
if markedNetwork
    transformations = {'visit_thinning', 'poisson_feedback_if_needed'};
elseif mapNetwork
    transformations = {'native_queue_decomposition'};
else
    transformations = {};
end
if ~strcmp(trafficMethod, 'exact')
    transformations{end+1} = trafficMethod;
end
if mapNetwork || markedNetwork
    unavailable = {'queue-state distributions', 'convergence certificate'};
elseif parallel
    unavailable = {'joint queue-state distribution'};
elseif strcmp(trafficMethod, 'exact')
    unavailable = {};
else
    unavailable = {'original source phase probabilities if fitted', ...
        'original source internal action throughputs if fitted'};
end
capability = struct('solver', 'MAM', 'requested_method', method, 'selected_method', selected, ...
    'supported', ok, 'reason', reason, 'exactness', exactness, ...
    'conditions', {conditions}, 'transformations', {transformations}, ...
    'limits', struct('phases', options.lal_max_phases, 'states', options.lal_max_states), ...
    'measures', {{'agent-state probabilities', 'labelled action throughputs', ...
    'structured queue occupancy, utilization and throughput'}}, ...
    'unavailable', {unavailable});
if ok && ~isempty(self.result) && isstruct(self.result) && isfield(self.result, 'lal') ...
        && lal_signature_equal(self.result.lalSignature, lal_mam_signature(self, options))
    res = self.result.lal;
    capability.selected_method = res.method;
    if res.exact
        capability.exactness = 'exact';
    else
        capability.exactness = 'approximate';
    end
    capability.fallback_reason = res.fallback_reason;
    if any(strcmp(res.method, {'dec.source', 'marked.thinning'}))
        capability.unavailable = {'queue-state distributions', 'convergence certificate'};
        if isfield(res, 'unavailable_clock_phases')
            phases = cellstr(res.unavailable_clock_phases);
            for k = 1:numel(phases)
                capability.unavailable{end+1} = [phases{k}, ' phase probabilities'];
            end
        end
        if isfield(res, 'unavailable_busy_probabilities')
            busy = cellstr(res.unavailable_busy_probabilities);
            for k = 1:numel(busy)
                capability.unavailable{end+1} = [busy{k}, ' busy probability'];
            end
        end
    elseif strcmp(res.method, 'parallelqbd')
        capability.unavailable = {'joint queue-state distribution'};
    elseif isstruct(res.traffic) && isfield(res.traffic, 'exact') && isequal(res.traffic.exact, false)
        capability.unavailable = {'original source phase probabilities if fitted', ...
            'original source internal action throughputs if fitted'};
    else
        capability.unavailable = {};
    end
    if strcmp(res.method, 'marked.thinning')
        capability.transformations = {'visit_thinning', 'poisson_feedback_if_needed'};
    end
    if isfield(res, 'phase_dependent_routing') && ~isempty(res.phase_dependent_routing)
        capability.transformations{end+1} = 'mean_service_routing_probabilities';
    end
    if isfield(res, 'correlated_service_reset') && ~isempty(res.correlated_service_reset)
        capability.transformations{end+1} = 'independent_ph_service';
    end
end
end
