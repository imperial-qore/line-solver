function lineTimeoutTrip()
% LINETIMEOUTTRIP()
% Mark the innermost armed time budget TRIPPED without consulting the clock.
% For a checkpoint that runs OUTSIDE this MATLAB session: a subprocess engine
% (LDES) that was handed lineTimeoutRemaining() and reports that it stopped on
% it. Its own clock and this session's agree only to within the launch
% overhead, so asking lineTimeoutExceeded() afterwards could answer false for a
% run that did stop early. A no-op when no budget is armed.
%
% See also LINETIMEOUTARM, LINETIMEOUTEXCEEDED, LINETIMEOUTTRIPPED.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

stack = getappdata(0, 'LINEtimeoutStack');
if isempty(stack) || stack(end).tripped
    return;
end
stack(end).tripped = true;
setappdata(0, 'LINEtimeoutStack', stack);
end
