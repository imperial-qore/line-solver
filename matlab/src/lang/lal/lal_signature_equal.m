function tf = lal_signature_equal(a, b)
% TF = LAL_SIGNATURE_EQUAL(A, B) compare two cache keys of a LAL solver run
%
% A and B are the signature structs the LAL solver branches store with
% their results (a 'model' field holding the model record, plus options).
% As Python's repr(snapshot), the embedded LINE models compare by identity
% (the same handle) and everything else by value (lal_model_signature); a
% Composition.refresh does not by itself invalidate a cached result.
if ~isstruct(a) || ~isstruct(b)
    tf = false;
    return
end
pa = {}; pb = {};
if isfield(a, 'model')
    [a.model, pa] = lal_model_signature(a.model);
end
if isfield(b, 'model')
    [b.model, pb] = lal_model_signature(b.model);
end
tf = numel(pa) == numel(pb) && isequaln(a, b);
for k = 1:numel(pa)
    tf = tf && strcmp(class(pa{k}), class(pb{k})) && pa{k} == pb{k};
end
end
