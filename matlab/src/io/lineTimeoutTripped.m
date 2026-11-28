function tf = lineTimeoutTripped()
% TF = LINETIMEOUTTRIPPED()
% True when a budget checkpoint fired inside the innermost armed wall-clock
% budget (see lineTimeoutArm), i.e. some loop of this solve, or of a solve
% nested in it, stopped early on options.timeout and the result is interim.
% This, and NOT a comparison of the elapsed time with the budget, is what an
% analyzer reads to set result.Avg.timedOut: a run that converged and then
% overran during post-processing is complete, not interim.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

stack = getappdata(0, 'LINEtimeoutStack');
tf = ~isempty(stack) && stack(end).tripped;
end
