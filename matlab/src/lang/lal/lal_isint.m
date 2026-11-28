function tf = lal_isint(x)
% TF = LAL_ISINT(X) true for a finite integer-valued real numeric scalar
%
% MATLAB has no separate integer literal, so an integer-valued double is
% accepted where Python requires an int (and rejects 2.0 or True).
tf = isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x) && x == round(x) && ~islogical(x);
end
