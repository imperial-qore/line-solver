function h = fluiddep_table_to_handle(levels, values)
% H = FLUIDDEP_TABLE_TO_HANDLE(LEVELS, VALUES)
% The level-dependent multiplier written by FLUIDDEP_TABLE: the piecewise-linear
% interpolant of (LEVELS, VALUES), held constant beyond the last level.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
levels = double(linemodel.cell2mat_or_vec(levels));
values = double(linemodel.cell2mat_or_vec(values));
levels = levels(:)'; values = values(:)';
if numel(levels) == 1
    v = values(1);
    h = @(f) v;
    return
end
h = @(f) interp1(levels, values, min(max(f, levels(1)), levels(end)), 'linear');
end
