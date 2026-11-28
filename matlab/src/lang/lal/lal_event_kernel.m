function K = lal_event_kernel(model)
% K = LAL_EVENT_KERNEL(MODEL) event labels and joint-state transition function
%
% MATLAB port of line_solver.lal.core.event_kernel: the legacy interface of
% the timed finite kernel, built on the extended kernel lal_events. Returns
% a struct with
%   K.labels    event labels in order of first appearance (a transition's
%               label, else 'Agent.action'; for a minimum synchronization
%               only its first active endpoint names the event)
%   K.names     agent names, K.nstates number of local states per agent
%   K.outgoing  @(s, include) -> [T, L, R]: from the joint state s (row of
%               1-based local state indices) the target states T (one row per
%               move), the label indices L into K.labels and the rates R.
%               INCLUDE is [] or a logical mask over K.labels restricting the
%               events enumerated.
% Models with immediate actions, embedded LINE models or multi-label
% transitions need the extended interface (lal_events) and are refused
% (LINE:unsupported:Model), so that a solver path built on this kernel cannot
% silently misread them.
features = intersect(lal_model_features(model), {'embedded', 'immediate', 'multilabel'});
if ~isempty(features)
    error('LINE:unsupported:Model', ['this LAL method supports only timed hand-declared agents; ' ...
        'the composition uses %s actions.'], strjoin(sort(features), ', '));
end
E = lal_events(model);
K = struct('labels', {E.labels}, 'names', {E.names}, 'nstates', E.nstates, 'outgoing', @outgoing);

    function [T, L, R] = outgoing(s, include)
        [T, LC, R] = E.outgoing(s);
        if isempty(R)
            L = zeros(0, 1);
            return
        end
        L = cellfun(@(x) x(1), LC);
        if nargin >= 2 && ~isempty(include)
            keep = include(L);
            T = T(keep, :); L = L(keep); R = R(keep);
        end
        L = reshape(L, [], 1);
    end
end
