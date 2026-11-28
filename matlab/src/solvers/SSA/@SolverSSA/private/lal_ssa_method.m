function method = lal_ssa_method(method)
% METHOD = LAL_SSA_METHOD(METHOD) lower-cased SSA method name without the
% 'ssa.' prefix of the method registry.
method = lower(char(method));
if startsWith(method, 'ssa.')
    method = method(5:end);
end
end
