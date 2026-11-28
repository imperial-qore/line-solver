function v = lal_number(token, integer)
% V = LAL_NUMBER(TOKEN, INTEGER) parse a numeric declaration word
%
% Mirrors Python float(token) and, when INTEGER is true, int(token): the
% integer form accepts only an optionally signed run of digits.
if nargin < 2, integer = false; end
token = strtrim(token);
if integer
    if isempty(regexp(token, '^[+-]?\d+$', 'once'))
        error('LINE:input:Model', 'invalid literal for int(): ''%s''', token);
    end
    v = str2double(token);
    return
end
v = str2double(token);
if isnan(v) && ~any(strcmpi(token, {'nan', '+nan', '-nan'}))
    error('LINE:input:Model', 'could not convert string to float: ''%s''', token);
end
end
