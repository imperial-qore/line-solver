function v = lal_getfield(s, f, default)
% V = LAL_GETFIELD(S, F, DEFAULT) field F of S, or DEFAULT when absent
if isfield(s, f)
    v = s.(f);
else
    v = default;
end
end
