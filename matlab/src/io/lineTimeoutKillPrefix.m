function prefix = lineTimeoutKillPrefix(grace)
% PREFIX = LINETIMEOUTKILLPREFIX()
% PREFIX = LINETIMEOUTKILLPREFIX(GRACE)
% Shell prefix that hard-bounds a subprocess launched with system() at the
% REMAINING armed time budget plus GRACE seconds (default 30): coreutils
% `timeout`, TERM first and KILL 5 s later. Returns '' when no budget is armed,
% off Unix, or when the host has no `timeout`. system() itself has no deadline.
%
% A subprocess that exits through this bound produced no result document, so
% the caller raises LINE:numerical:Timeout when lineTimeoutKilled(STATUS, PREFIX) holds.
% The grace is what keeps the bound a backstop: an engine handed the remaining
% budget cooperatively (LDES --maxtime, JMT -maxtime) stops on its own first.
%
% See also LINETIMEOUTKILLED, LINETIMEOUTREMAINING, LINETIMEOUTARM.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

persistent hasTimeout
if nargin < 1 || isempty(grace)
    grace = 30;
end
prefix = '';
remaining = lineTimeoutRemaining();
if ~isfinite(remaining) || ~isunix
    return;
end
if isempty(hasTimeout)
    hasTimeout = system('command -v timeout >/dev/null 2>&1') == 0;
end
if hasTimeout
    % GNU timeout passes through a child's own 124 and 137. The supervised
    % shell records those two normal completions before returning their status.
    [~, stamp] = fileparts(tempname);
    stamp = ['line_watchdog_' stamp];
    % Keep the supervisor alive until the child exits, including during the
    % TERM grace period of an engine that needs the follow-up KILL.
    script = ['dir=$0; stamp=$1; shift; timed=0; trap "timed=1" TERM; "$@"; rc=$?; ' ...
              'if [ "$timed" -eq 0 ]; then case "$rc" in 124|137) : > "$dir/$stamp";; esac; fi; exit "$rc"'];
    prefix = sprintf('timeout -k 5 %d sh -c %s %s %s ', max(1, ceil(remaining + grace)), ...
        CPPLINE.shellQuote(script), CPPLINE.shellQuote(tempdir), stamp);
end
end
