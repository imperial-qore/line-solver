function ns = servers_from_json(v)
% Decode a server count. Inf crosses the wire as the string "Infinity" (the form
% Place numServers already used); a numeric value is taken verbatim.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if ischar(v) || isstring(v)
    if strcmpi(v, 'Infinity')
        ns = Inf;
    else
        ns = str2double(v);
    end
else
    ns = double(v);
end
end
