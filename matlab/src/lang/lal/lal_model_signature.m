function [model, parts] = lal_model_signature(model)
% [MODEL, PARTS] = LAL_MODEL_SIGNATURE(MODEL) a model record fit for comparison
%
% Python keys a LAL result on repr(snapshot), in which an embedded LINE
% model appears by identity. Here each embedded model (an EmbeddedNetwork or
% EmbeddedEnvironment handle) is taken out of the record and returned in
% the cell PARTS, its place holding only its class, so that the remaining
% record compares by value and the parts compare by handle identity
% (lal_signature_equal), never property by property.
parts = {};
if ~isstruct(model) || ~isfield(model, 'agents')
    return
end
for i = 1:numel(model.agents)
    emb = model.agents(i).embedded;
    if ~isempty(emb) && ~isstruct(emb)
        parts{end+1} = emb; %#ok<AGROW>
        model.agents(i).embedded = struct('class', class(emb));
    end
end
end
