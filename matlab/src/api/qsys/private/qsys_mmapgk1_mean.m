function m = qsys_mmapgk1_mean(law)
% QSYS_MMAPGK1_MEAN Mean of a service law given as a struct (.moments), a
% cell {D0, D1} or a LINE Distribution object.
%
% Shared by QSYS_MMAPGK1 and QSYS_MMAPGK1_LCFSPR.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if isstruct(law)
    m = law.moments(1);
elseif iscell(law)
    m = map_mean(law);
else
    m = law.getMean();
end
end
