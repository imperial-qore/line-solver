function guard = lineTimeoutArm(options)
% GUARD = LINETIMEOUTARM(OPTIONS)
% Arm the wall-clock time budget options.timeout (seconds) for the solve that
% calls this, and return a GUARD (an onCleanup, or []) that disarms it when
% the caller's workspace is cleared, on return, error or Ctrl-C alike. Keep
% the guard in a local variable of the analyzer for as long as the solve runs.
%
% The budget lives on ONE session-level deadline stack (appdata
% 'LINEtimeoutStack'), not on the options struct, so that a nested or
% composite solve draws on its caller's budget instead of restarting it:
%   - a finite budget with no deadline armed pushes a frame;
%   - a finite budget inside an armed deadline pushes a frame holding the
%     EARLIER of the two deadlines, so an inner solve can tighten the budget
%     but never extend it;
%   - an infinite budget pushes nothing: inside an armed deadline the inner
%     solve shares the outer frame, outside one there is no budget at all.
% Every checkpoint (lineTimeoutExceeded) reads the top frame, including those
% in deep utilities with no options argument (multichoose, the state-space
% generators). A checkpoint that fires marks the frame TRIPPED; the analyzer
% asks lineTimeoutTripped() at the end to decide whether its result is an
% interim one, and a tripped frame passes the mark to its parent when it pops.
%
% MATLAB parfor workers do not see the client's appdata, so a budget does not
% reach a parallel worker through this stack.
%
% See also LINETIMEOUTEXCEEDED, LINETIMEOUTTRIPPED, LINETIMEOUTREMAINING.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

guard = [];
budget = Inf;
if isstruct(options) && isfield(options, 'timeout') && ~isempty(options.timeout)
    budget = options.timeout;
end
if ~isfinite(budget) || budget <= 0
    return;
end
stack = getappdata(0, 'LINEtimeoutStack');
outerRemaining = lineTimeoutRemaining();
frame = struct('tic', tic, 'budget', min(budget, outerRemaining), 'tripped', false);
if isempty(stack)
    stack = frame;
else
    stack(end+1) = frame;
end
setappdata(0, 'LINEtimeoutStack', stack);
depth = numel(stack);
guard = onCleanup(@() popFrame(depth));
end

function popFrame(depth)
stack = getappdata(0, 'LINEtimeoutStack');
if numel(stack) < depth
    return; % already unwound by an outer guard
end
tripped = any([stack(depth:end).tripped]);
stack = stack(1:depth-1);
if tripped && ~isempty(stack)
    stack(end).tripped = true;
end
setappdata(0, 'LINEtimeoutStack', stack);
end
