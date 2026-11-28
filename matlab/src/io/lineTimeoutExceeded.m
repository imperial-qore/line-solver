function tf = lineTimeoutExceeded(options) %#ok<INUSD>
% TF = LINETIMEOUTEXCEEDED()
% TF = LINETIMEOUTEXCEEDED(OPTIONS)
% Cooperative wall-clock checkpoint. Returns true when the innermost budget
% armed by lineTimeoutArm has run out, and marks that budget TRIPPED so the
% analyzer reports its result as interim (lineTimeoutTripped). Returns false
% when no budget is armed.
%
% OPTIONS is accepted and ignored: the budget is armed once per solve on the
% session-level deadline stack, so checkpoints in deep utilities with no
% options argument and checkpoints in solver loops read the same deadline,
% and a nested solve never restarts its caller's clock.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tf = false;
stack = getappdata(0, 'LINEtimeoutStack');
if isempty(stack)
    return;
end
top = stack(end);
if toc(top.tic) > top.budget
    tf = true;
    if ~top.tripped
        stack(end).tripped = true;
        setappdata(0, 'LINEtimeoutStack', stack);
    end
end
end
