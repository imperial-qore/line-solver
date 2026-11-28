function features = lal_model_features(model)
% FEATURES = LAL_MODEL_FEATURES(MODEL) features only the extended kernel interprets
%
% MATLAB port of line_solver.lal.core.model_features. FEATURES is a sorted
% cellstr subset of {'embedded', 'functional', 'immediate', 'multilabel'}:
% an embedded LINE model (or a hand passive joining its events), a rate or
% weight given as a function handle, an immediate action, and a transition
% crediting one firing to several labels. The legacy timed kernel
% (lal_event_kernel), NRM, the AG non-CTMC methods, MDD and the MAM
% recognizers refuse a model with any of them.
features = {};
for i = 1:numel(model.agents)
    a = model.agents(i);
    if ~isempty(a.embedded)
        features{end+1} = 'embedded'; %#ok<AGROW>
        continue
    end
    for k = 1:numel(a.transitions)
        t = a.transitions(k);
        if strcmp(t.role, 'immediate')
            features{end+1} = 'immediate'; %#ok<AGROW>
        end
        if isa(t.value, 'function_handle')
            features{end+1} = 'functional'; %#ok<AGROW>
        end
        if iscell(t.label)
            features{end+1} = 'multilabel'; %#ok<AGROW>
        end
    end
end
if isfield(model, 'ext_syncs') && ~isempty(model.ext_syncs)
    features{end+1} = 'embedded';
end
features = sort(unique(features));
features = reshape(features, 1, []);
end
