function tripped = flagTimeout(self, options)
% TRIPPED = FLAGTIMEOUT(OPTIONS)
%
% Common closing check of the wall-clock budget options.timeout: when a budget
% checkpoint of this solve (or of a solve nested in it) stopped a loop early,
% mark the stored averages as interim (result.Avg.timedOut = true) and warn.
%
% The decision reads lineTimeoutTripped, NOT the elapsed time: a run that
% completed its iteration and then overran the budget while post-processing
% is a complete result and is not flagged. Call it after setAvgResults, which
% resets the flag to false on every run.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tripped = lineTimeoutTripped();
if tripped
    self.result.Avg.timedOut = true;
    line_warning(mfilename, ['%s stopped early on the wall-clock time budget (options.timeout=%gs); ' ...
        'the returned metrics are the interim solution.\n'], getName(self), options.timeout);
end
end
