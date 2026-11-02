function tab = fluiddep_table(h, L, npts)
% TAB = FLUIDDEP_TABLE(H, L, NPTS)
% Tabulate a level-dependent firing multiplier h(level) for model.json, which
% cannot carry a function handle: NPTS equally spaced levels on [0, L] and the
% multiplier at each. The reader interpolates linearly and holds the last value
% beyond L (FLUIDDEP_TABLE_TO_HANDLE), so the round trip is exact for a
% piecewise-linear h with knots on the grid and an approximation otherwise.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 3
    npts = 201;
end
levels = linspace(0, L, npts);
values = zeros(1, npts);
for i = 1:npts
    values(i) = h(levels(i));
end
tab = struct('levels', levels, 'values', values);
end
