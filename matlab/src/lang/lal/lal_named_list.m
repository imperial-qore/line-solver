function [labels, values] = lal_named_list(x, msg)
% [LABELS, VALUES] = LAL_NAMED_LIST(X, MSG) ordered name -> value pairs
%
% Accepts a struct (field order), an Nx2 cell {name, value} or a
% containers.Map (key order). This is the MATLAB stand-in for the ordered
% Python dicts of the LAL builder (departures, marks, events). MSG is the
% error raised for any other input.
if isstruct(x) && isscalar(x)
    labels = reshape(fieldnames(x), 1, []);
    values = reshape(struct2cell(x), 1, []);
elseif iscell(x) && (isempty(x) || size(x, 2) == 2)
    labels = reshape(x(:, 1), 1, []);
    values = reshape(x(:, 2), 1, []);
    labels = cellfun(@(v) char(v), labels, 'UniformOutput', false);
elseif iscell(x) && isvector(x) && mod(numel(x), 2) == 0
    labels = cellfun(@(v) char(v), x(1:2:end), 'UniformOutput', false);
    values = x(2:2:end);
elseif isa(x, 'containers.Map')
    labels = reshape(x.keys(), 1, []);
    values = reshape(x.values(), 1, []);
else
    error('LINE:input:Model', '%s', msg);
end
if numel(unique(labels)) ~= numel(labels)
    error('LINE:input:Model', '%s', msg);
end
end
