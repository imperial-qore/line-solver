function self = initFromJobs(self, jobs)
% SELF = INITFROMJOBS(JOBS)
%
% Start the simulation from a job-level initial state.
%
% JOBS has one row per job, [station, class, remaining, elapsed, qage, sage,
% order, id], with 1-based station and class indexes. remaining is the service
% work the job still owes (-1 draws a fresh service time, -2 the residual given
% the attained service elapsed); qage and sage are the times already spent at
% the station and in the system; order ranks the jobs of a station, the first
% ones taking the servers; and id is an optional tag (-1 untagged). The layout
% is the one getFinalJobs returns, so a run can be continued exactly where an
% earlier one stopped:
%
% @code
% s1 = SolverLDES(model, 'timespan', [0, 10]);
% s1.getTranAvg();
% s2 = SolverLDES(model, 'timespan', [0, 10]);
% s2.initFromJobs(s1.getFinalJobs());
% @endcode
%
% Unlike initFromMarginal, which restores counts only and so restarts every
% job with a fresh service, this keeps each job's residual work. It is
% LDES-specific, so it is held by the solver (options.init_jobs) rather than
% by the model, takes precedence over the model initial state and over
% options.init_sol, and enables options.track_jobs. Supported at FCFS queues,
% the PS family and Delays.
%
% Copyright (c) 2012-2026, QORE Lab, Imperial College London
% All rights reserved.

if isempty(jobs) || size(jobs, 2) < 7
    line_error(mfilename, ['initFromJobs needs one row per job with the columns [station, ' ...
        'class, remaining, elapsed, qage, sage, order, id], id optional.']);
end
self.options.init_jobs = double(jobs);
self.options.track_jobs = true;
self.reset();
end
