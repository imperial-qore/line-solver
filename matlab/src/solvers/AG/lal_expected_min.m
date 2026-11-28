function total = lal_expected_min(dists, cutoff)
% TOTAL = LAL_EXPECTED_MIN(DISTS, CUTOFF)
%
% Expectation of the minimum of independent discrete rates, computed from
% products of survival laws (port of lal_meanfield.expected_min). DISTS is a
% cell of {rates, pi} pairs (row vectors over local states); CUTOFF is [] or
% an upper cap included in the minimum.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 2, cutoff = []; end
if ~isempty(cutoff) && cutoff <= 0
    total = 0;
    return
end
if isempty(dists)
    if isempty(cutoff), total = 0; else, total = cutoff; end
    return
end
values = [];
for d = 1:numel(dists)
    r = dists{d}{1};
    values = [values, reshape(r(r > 0), 1, [])]; %#ok<AGROW>
end
if ~isempty(cutoff)
    values = [values(values < cutoff), cutoff];
end
points = unique(values);
last = 0;
total = 0;
for point = points
    probability = 1;
    for d = 1:numel(dists)
        probability = probability * sum(dists{d}{2}(dists{d}{1} >= point));
    end
    total = total + (point - last) * probability;
    last = point;
end
end
