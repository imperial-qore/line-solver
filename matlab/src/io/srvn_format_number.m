function s = srvn_format_number(x)
% S = SRVN_FORMAT_NUMBER(X) the spelling srvn2lqnx gives a computed SPEX parameter value.
%
% @brief Shortest C %g spelling of X that reads back to X exactly.
% @details An integral X below 1e15 prints as %d; otherwise the first of %.1g ... %.17g that
% round-trips through str2double. The JAR, Python and C++ SRVN readers share this rule, so a
% computed value is written identically by all four (Python: line_solver.io.srvn_io.format_number).
% @param x A real scalar.
% @return s Its spelling.
%
% See also srvn2lqnx

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if x == fix(x) && abs(x) < 1e15
    s = sprintf('%d', int64(x));
    return
end
for p = 1:17
    s = sprintf('%.*g', p, x);
    if str2double(s) == x
        return
    end
end
s = sprintf('%.17g', x);
end
