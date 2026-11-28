function r = lineTimeoutRemaining()
% R = LINETIMEOUTREMAINING()
% Seconds left on the innermost armed wall-clock budget (see lineTimeoutArm),
% floored at 0, or Inf when no budget is armed. Use it to hand an external
% tool (LDES --maxtime, a JMT or LQNS subprocess, a REST call) what is LEFT of
% the caller's budget rather than the full options.timeout again.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

stack = getappdata(0, 'LINEtimeoutStack');
if isempty(stack)
    r = Inf;
    return;
end
top = stack(end);
r = max(0, top.budget - toc(top.tic));
end
