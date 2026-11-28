function Seff = ctmcServerBound(sn, ind, space_buf, space_srv, space_var, class, Seff)
% SEFF = CTMCSERVERBOUND(SN, IND, SPACE_BUF, SPACE_SRV, SPACE_VAR, CLASS, SEFF)
%
% Per-row server bound an FCFS arrival compares its jobs-in-service count
% with, under the SolverCTMC station extensions (sn.ctmcstate, see
% State.afterEventExt). SEFF is returned unchanged at a station without them.
%
% Setup and delay-off: a server OFF, setting up or in delay-off is not an idle
% server, so the trailing block's total is subtracted (the arrival's own
% wake-up has already been applied by State.afterEventExt). Server
% parallelism: the job starts only when nobody waits and its n_r servers are
% free, so the bound is the row's jobs in service plus one when it may start,
% and the jobs in service otherwise. A DEP passes CLASS = 0 and asks only for
% the setup part.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if ~isfield(sn,'ctmcstate') || numel(sn.ctmcstate) < ind || isempty(sn.ctmcstate{ind})
    return
end
ext = sn.ctmcstate{ind};
if isfield(ext,'setup') && ~isempty(ext.setup)
    tl = ext.setup.tail; % the REPLY counters trail the block
    Seff = Seff - sum(space_var(:, end-tl-ext.setup.width+1:end-tl), 2);
end
if class > 0 && isfield(ext,'parallel') && ~isempty(ext.parallel)
    info = ext.parallel;
    ist = info.ist;
    K = sn.phasessz(ist,:);
    Ks = sn.phaseshift(ist,:);
    n = size(space_srv,1);
    out = zeros(n,1);
    % servers held by pending synchronous calls, n_r each (State.ctmcHeldServers)
    held = zeros(n,1);
    if ~isempty(space_var)
        held = State.ctmcHeldServers(sn, ind, space_var);
        if numel(held) < n, held = repmat(held(1), n, 1); end
    end
    for i = 1:n
        busy = 0;
        for r = 1:numel(K)
            busy = busy + info.par(r) * sum(space_srv(i, Ks(r)+1:Ks(r)+K(r)));
        end
        waiting = ~isempty(space_buf) && any(space_buf(min(i,size(space_buf,1)),:) > 0);
        jobs = sum(space_srv(i,:));
        if busy + held(i) + info.par(class) <= info.c && ~waiting
            out(i) = jobs + 1;
        else
            out(i) = jobs;
        end
    end
    Seff = out;
end
end
