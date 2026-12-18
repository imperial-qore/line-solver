function tf = lineTimeoutKilled(status, prefix)
% TF = LINETIMEOUTKILLED(STATUS, PREFIX)
% True when a subprocess launched behind PREFIX = lineTimeoutKillPrefix(...)
% was stopped by that bound: coreutils `timeout` exits 124 after its TERM and
% 137 after the follow-up KILL. False when PREFIX is empty, so an engine's own
% exit status 124 is never misread as a budget kill.
%
% Consume the completion stamp once after each subprocess returns.
% See also LINETIMEOUTKILLPREFIX.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tf = false;
if isempty(prefix) || ~any(status == [124 137])
    return
end
% The last argument of the prefix is the unique completion stamp basename.
stamp = regexp(prefix, ' (line_watchdog_[A-Za-z0-9_-]+) $', 'tokens', 'once');
if isempty(stamp)
    return
end
file = fullfile(tempdir, stamp{1});
if isfile(file)
    delete(file);
else
    tf = true;
end
end
