function [bool, reason] = lal_mam_supports(snapshot, method, options)
% [BOOL, REASON] = LAL_MAM_SUPPORTS(SNAPSHOT, METHOD, OPTIONS)
%
% SolverMAM methods on a LAL Composition record SNAPSHOT (MATLAB port of the
% Composition branch of solver_mam.SolverMAM.supportsModelMethod).
%
% A composition with immediate, functional, embedded or multi-label actions,
% or a discrete-time one, is refused (an embedded open queueing network is
% lowered to plain agents beforehand, see lal_mam_lower).
% Finite compositions take 'finiteqbd' and 'reachableqbd'; a single
% unbounded queue takes 'infiniteqbd'; several unbounded queues take the
% network lowerings 'jackson', 'dec.source', 'parallelqbd' and
% 'marked.thinning'. 'default' selects among them.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
method = lower(char(method));
bool = false;
if ~lal_mam_posint(options.lal_max_phases) || ~lal_mam_posint(options.lal_max_states)
    reason = 'lal_max_phases and lal_max_states must be positive integers.';
    return
end
features = lal_model_features(snapshot);
if ~isempty(features) || any(arrayfun(@(a) a.discrete, snapshot.agents))
    described = strjoin(features, ', ');
    if isempty(described), described = 'discrete-time'; end
    reason = sprintf(['SolverMAM LAL methods recognize timed hand-declared agents only; the composition ' ...
        'uses %s actions.'], described);
    return
end
traffic = lower(char(options.lal_traffic_method));
trafficOk = any(strcmp(traffic, {'auto', 'exact', 'compress', 'interpos'}));
unbounded = find(arrayfun(@(a) logical(a.unbounded_queue), snapshot.agents));
if ~isempty(unbounded)
    if numel(unbounded) > 1 || strcmp(method, 'jackson')
        if ~any(strcmp(method, {'default', 'jackson', 'dec.source', 'parallelqbd', 'marked.thinning'}))
            reason = 'Multiple unbounded queues require jackson, dec.source, parallelqbd or marked.thinning.';
            return
        end
        if ~isempty(options.lal_level_agent)
            reason = 'This network lowering does not select a single level agent.';
            return
        end
        if ~trafficOk
            reason = 'lal_traffic_method must be auto, exact, compress or interpos.';
            return
        end
        [recognized, reason] = lal_jackson_recognize(snapshot);
        jacksonReason = reason;
        if ~any(strcmp(method, {'dec.source', 'parallelqbd', 'marked.thinning'})) && ~isempty(recognized)
            if ~any(strcmp(traffic, {'auto', 'exact'}))
                reason = 'Jackson lowering does not use marked-traffic fitting.';
                return
            end
            bool = true; reason = '';
            return
        end
        if strcmp(method, 'jackson')
            return
        end
        [recognized, reason] = lal_map_network_recognize(snapshot, false);
        mapReason = reason;
        if strcmp(method, 'dec.source')
            bool = ~isempty(recognized);
            return
        end
        [parallelRecognized, parallelReason] = lal_parallel_qbd_recognize(snapshot);
        if ~strcmp(method, 'marked.thinning') && ~isempty(parallelRecognized)
            if any(strcmp(traffic, {'auto', 'exact'}))
                bool = true; reason = '';
                return
            end
            if strcmp(method, 'parallelqbd')
                reason = 'Parallel QBD currently requires exact source phases.';
                return
            end
        end
        if strcmp(method, 'parallelqbd')
            reason = parallelReason;
            return
        end
        if ~strcmp(method, 'marked.thinning') && ~isempty(recognized)
            bool = true; reason = '';
            return
        end
        [recognized, reason] = lal_map_network_recognize(snapshot, true);
        if isempty(recognized) && strcmp(method, 'default')
            % Each recognizer was tried in turn: report why each refused,
            % not only the last one consulted.
            if ~isempty(parallelRecognized)
                parallelReason = 'Parallel QBD currently requires exact source phases.';
            end
            reason = sprintf(['No LAL network lowering applies. jackson: %s dec.source: %s ', ...
                'parallelqbd: %s marked.thinning: %s'], jacksonReason, mapReason, parallelReason, reason);
        end
        bool = ~isempty(recognized);
        return
    end
    if ~isempty(options.lal_level_agent) && ~strcmp(char(options.lal_level_agent), snapshot.agents(unbounded(1)).name)
        reason = 'Infinite QBD requires the unbounded queue as its selected level.';
        return
    end
    if ~any(strcmp(method, {'default', 'infiniteqbd'}))
        reason = 'Unbounded LAL queues support the infiniteqbd MAM method.';
        return
    end
    if ~trafficOk
        reason = 'lal_traffic_method must be auto, exact, compress or interpos.';
        return
    end
    bool = true; reason = '';
    return
end
if ~any(strcmp(method, {'default', 'finiteqbd', 'reachableqbd'}))
    reason = 'Finite LAL compositions support the finiteqbd and reachableqbd MAM methods.';
    return
end
if strcmp(method, 'reachableqbd') && ~any(strcmp(traffic, {'auto', 'exact'}))
    reason = 'reachableqbd does not use traffic reduction.';
    return
end
if ~trafficOk
    reason = 'lal_traffic_method must be auto, exact, compress or interpos.';
    return
end
if strcmp(traffic, 'exact') && ~strcmp(method, 'reachableqbd')
    phases = options.lal_max_phases; states = options.lal_max_states;
else
    phases = Inf; states = Inf;
end
[level, reason] = lal_mam_structure(snapshot, phases, states, lal_mam_level_name(options));
bool = ~isempty(level);
end

function tf = lal_mam_posint(x)
tf = isnumeric(x) && isscalar(x) && ~islogical(x) && isfinite(x) && x > 0 && x == round(x);
end
