function s = lal_mam_g(x, fmt)
% S = LAL_MAM_G(X, FMT) text of X as Python's format(X, FMT) prints it
% (FMT defaults to 'g'; '.6g' style precisions are accepted), including
% Python's spelling of infinities and NaN.
if nargin < 2, fmt = 'g'; end
if isnan(x)
    s = 'nan';
elseif isinf(x)
    if x > 0, s = 'inf'; else, s = '-inf'; end
else
    s = sprintf(['%' fmt], x);
end
end
