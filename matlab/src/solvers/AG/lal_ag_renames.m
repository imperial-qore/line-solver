function [from, to] = lal_ag_renames(transformations)
% [FROM, TO] = LAL_AG_RENAMES(TRANSFORMATIONS)
%
% Event-label renames of the dominated-minimum lowering: the trigger
% 'Agent.action' FROM{k} is reported under the first declared supplier's
% label TO{k}, which is the label the event kernel assigns to the event.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
from = cell(1, numel(transformations));
to = cell(1, numel(transformations));
for k = 1:numel(transformations)
    t = transformations{k};
    from{k} = [t.active{1} '.' t.active{2}];
    to{k} = [t.event_label{1} '.' t.event_label{2}];
end
end
