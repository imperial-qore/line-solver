function value = lal_identifier(value, kind)
% VALUE = LAL_IDENTIFIER(VALUE, KIND) validate a LAL identifier
%
% Identifiers match [A-Za-z_][A-Za-z_0-9]*, as in the Python LAL builder.
if isstring(value) && isscalar(value), value = char(value); end
if ~ischar(value) || isempty(regexp(value, '^[A-Za-z_][A-Za-z_0-9]*$', 'once'))
    error('LINE:input:Model', '%s must be a valid LAL identifier', kind);
end
end
