function [ok, v] = lal_pyfloat(tok)
% [OK, V] = LAL_PYFLOAT(TOK) parse TOK as Python float() would
%
% Accepts decimal literals and inf/infinity/nan with an optional sign, and
% nothing else (str2double would also accept e.g. 'i' as a complex number).
v = NaN;
t = strtrim(tok);
if ~isempty(regexp(t, '^[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?$', 'once'))
    v = str2double(t); ok = true; return
end
m = regexp(lower(t), '^([+-]?)(inf|infinity|nan)$', 'tokens', 'once');
ok = ~isempty(m);
if ok
    if strcmp(m{2}, 'nan'), v = NaN; else, v = Inf; end
    if strcmp(m{1}, '-'), v = -v; end
end
end
