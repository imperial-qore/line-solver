function [finalJobs, jobDepartures] = getFinalJobs(self)
% [FINALJOBS, JOBDEPARTURES] = GETFINALJOBS(SELF)
%
% Job-level state at the end of the run, to continue it from there.
%
% FINALJOBS has one row per job present at the end of the run,
% [station, class, remaining, elapsed, qage, sage, order, id], with 1-based
% station and class indexes: the layout of options.init_jobs, so passing it
% back as options.init_jobs restarts each job with its residual service work
% rather than a fresh draw (options.init_sol restores counts only).
% remaining is the work still owed, elapsed the service attained, qage and
% sage the time spent at the station and in the system, order the job's
% position at its station and id its tag.
%
% JOBDEPARTURES has one row [id, station, class, time] per departure of a
% tagged init_jobs job from the station it was placed at.
%
% The analyzer is run with options.track_jobs when the current result
% carries no job state. A transient run (options.timespan) is read at its
% horizon. Supported at FCFS queues, the PS family and Delays.
%
% Copyright (c) 2012-2026, QORE Lab, Imperial College London
% All rights reserved.

if isempty(self.result) || ~isfield(self.result, 'finalJobs')
    if ~isfield(self.options, 'track_jobs') || ~self.options.track_jobs
        self.options.track_jobs = true;
    end
    self.runAnalyzer();
end
if ~isfield(self.result, 'finalJobs')
    line_error('LINE:external:LDES', mfilename, 'The LDES engine returned no job-level state.');
end
finalJobs = self.result.finalJobs;
jobDepartures = self.result.jobDepartures;
end
