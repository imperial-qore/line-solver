function [sn, found] = solver_ctmc_parallelism(sn)
% [SN, FOUND] = SOLVER_CTMC_PARALLELISM(SN)
%
% Record the stations of SolverCTMC's own struct copy where a job seizes
% several servers (Queue.setServerParallelism). MATLAB twin of
% ctmc_parallelism in the Python state/server_parallelism.py.
%
% A class-r job seizes n_r of the station's c servers when it starts and
% holds them for its whole service. Served at FCFS, strictly: a departure
% hands its freed servers to the head-of-line jobs, in order, for as long as
% the head fits (State.afterEventExt), and an arrival enters service only when
% nobody waits and its n_r servers are free (State.ctmcServerBound). Rows are
% the ordinary FCFS rows; the caller generates the state space by
% reachability, since a station can hold waiting jobs next to idle servers.
% The utilization of class k is T*E[S]*n_k/c (solver_ctmc_analyzer).
%
% Refused by name (LINE:unsupported:ServerParallelism): a non-FCFS station,
% an infinite server count, a degree above the server count, and setup and
% delay-off at the same station.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

found = false;
ERR = 'LINE:unsupported:ServerParallelism';
for ind = 1:sn.nnodes
    if ~sn.isstation(ind) || numel(sn.nodeparam) < ind || isempty(sn.nodeparam{ind})
        continue
    end
    np = sn.nodeparam{ind};
    if iscell(np)
        np = np{1};
    end
    if ~isstruct(np) || ~isfield(np,'serverparallelism') || ~any(np.serverparallelism > 1)
        continue
    end
    par = max(np.serverparallelism(:)', 1);
    ist = sn.nodeToStation(ind);
    node = sn.nodenames{ind};
    if sn.sched(ist) ~= SchedStrategy.FCFS
        line_error(ERR, mfilename, sprintf('SolverCTMC serves server parallelism only under FCFS; %s is %s. Use SolverLDES.', ...
            node, SchedStrategy.toText(sn.sched(ist))));
    end
    c = sn.nservers(ist);
    if ~isfinite(c)
        line_error(ERR, mfilename, sprintf('Server parallelism needs a finite number of servers at %s.', node));
    end
    if any(par > c)
        line_error(ERR, mfilename, sprintf('A class at %s seizes more servers than the %d it has.', node, c));
    end
    if isfield(sn,'ctmcstate') && numel(sn.ctmcstate) >= ind && isstruct(sn.ctmcstate{ind}) ...
            && isfield(sn.ctmcstate{ind},'setup')
        line_error(ERR, mfilename, sprintf(['SolverCTMC does not combine server parallelism with setup and ' ...
            'delay-off at %s. Use SolverLDES.'], node));
    end
    if ~isfield(sn,'ctmcstate') || numel(sn.ctmcstate) < sn.nnodes
        sn.ctmcstate = cell(sn.nnodes, 1);
    end
    ext = sn.ctmcstate{ind};
    if isempty(ext), ext = struct(); end
    ext.parallel = struct('ist', ist, 'c', c, 'par', par);
    sn.ctmcstate{ind} = ext;
    found = true;
end
end
