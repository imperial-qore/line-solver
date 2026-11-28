function tf = lineTimeoutKilled(status, prefix)
% TF = LINETIMEOUTKILLED(STATUS, PREFIX)
% True when a subprocess launched behind PREFIX = lineTimeoutKillPrefix(...)
% was stopped by that bound: coreutils `timeout` exits 124 after its TERM and
% 137 after the follow-up KILL. False when PREFIX is empty, so an engine's own
% exit status 124 is never misread as a budget kill.
%
% See also LINETIMEOUTKILLPREFIX.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tf = ~isempty(prefix) && any(status == [124 137]);
end
