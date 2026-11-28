function m0 = spn_initmarking(sn, net, init, caller)
% M0 = SPN_INITMARKING(SN, NET, INIT, CALLER)
% Initial tokens per place level (1 x n, place-major), by precedence:
%   1. INIT, when given and non-empty;
%   2. the marking declared on the Places (State.initialOccupancy), when any
%      place level holds a token;
%   3. the population of each closed class at its reference station, as
%      SPN_SINVARIANTS does.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

n = net.n; R = net.R; places = net.places; P = numel(places);
if ~isempty(init)
    if numel(init) ~= n
        line_error('LINE:input:Argument', caller, 'init must hold one token count per place level');
    end
    m0 = zeros(1, n);
    for i = 1:n, m0(i) = i_asinteger(init(i), caller); end
    return
end
m0 = zeros(1, n);
for pp = 1:P
    for k = 1:R
        m0((pp - 1) * R + k) = State.initialOccupancy(sn, places(pp), k);
    end
end
if any(m0 > 0)
    for i = 1:n, m0(i) = i_asinteger(m0(i), caller); end
    return
end
for k = 1:R
    ref = sn.refstat(k);
    for pp = 1:P
        if sn.nodeToStation(places(pp)) == ref
            m0((pp - 1) * R + k) = m0((pp - 1) * R + k) + i_asinteger(sn.njobs(k), caller);
        end
    end
end
end

% -------------------------------------------------------------------------
function v = i_asinteger(x, caller)
r = floor(x + 0.5);
if abs(x - r) > 1e-9 || r < 0
    line_error('LINE:input:Argument', caller, 'an initial marking must be a non-negative integer');
end
v = r;
end
