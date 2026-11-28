%{ @file sn_renewal_lst.m
 % @brief LST of the class-1 renewal law of a station, or [] if it is not renewal.
%}

function LA = sn_renewal_lst(sn, ist)
% LA = SN_RENEWAL_LST(SN, IST)
%
% Returns a handle LA(s) = E[exp(-s A)] for the class-1 law A of station IST
% (the interarrival time of a Source, the service time of any other station)
% when successive draws are independent and identically distributed, and []
% otherwise. A Markovian source {D0, D1} is renewal when D1 has rank
% one (a PH renewal process); then A is PH with initial vector the
% arrival-epoch law pie = map_pie({D0,D1}) and
%   LA(s) = pie (sI - D0)^-1 D1 1.
% A non-Markovian law is taken from sn.lst when it holds a handle there.
% A MAP with correlated draws returns [], since the GI/M/c closed
% form (qsys_gimc) needs independent interarrival times.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

LA = [];
if ProcessType.isMarkovian(sn.procid(ist, 1))
    phPair = sn.proc{ist}{1};
    if iscell(phPair) && numel(phPair) >= 2
        D0 = phPair{1};
        D1 = phPair{2};
        if size(D0, 1) == size(D0, 2) && all(size(D0) == size(D1)) && rank(D1) <= 1
            pie = map_pie({D0, D1});
            e1 = D1 * ones(size(D1, 1), 1);
            n = size(D0, 1);
            LA = @(s) real(pie * ((s * eye(n) - D0) \ e1));
        end
    end
    return
end
if isfield(sn, 'lst') && numel(sn.lst) >= ist && iscell(sn.lst{ist}) ...
        && ~isempty(sn.lst{ist}) && isa(sn.lst{ist}{1}, 'function_handle')
    h = sn.lst{ist}{1};
    LA = @(s) h(s);
end
end
