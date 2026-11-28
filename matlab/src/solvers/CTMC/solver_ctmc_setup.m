function [sn, found] = solver_ctmc_setup(sn)
% [SN, FOUND] = SOLVER_CTMC_SETUP(SN)
%
% Prepare SolverCTMC's own copy of the struct for the stations that declare
% server setup and delay-off (Queue.setDelayOff). MATLAB twin of
% ctmc_setup in the Python state/setup_delayoff.py.
%
% Semantics (LDES): every server is ACTIVE, OFF, in SETUP or in DELAYOFF. An
% arrival takes an idle ACTIVE server; failing that a server in DELAYOFF,
% whose timer is cancelled and which serves the job at once (chosen uniformly
% among the DELAYOFF servers); failing that an OFF server starts its setup
% under the ARRIVING class's law and the job waits; failing that the job
% waits. A departure that leaves the buffer empty starts the freed server's
% delay-off under the DEPARTING class's law. A completed setup makes the
% server ACTIVE and hands it the head-of-line job; an expired delay-off turns
% it OFF. All servers start ACTIVE.
%
% The station row ends with a block of server counts [off, setup(r,k)...,
% delayoff(r,k)...] (ACTIVE is the remainder of the server count), declared
% in the shared controller column 2R+1 of sn.nvars and appended (all zero) to
% the initial row. The layout goes to sn.ctmcstate{ind}.setup, read by
% State.afterEventExt and State.ctmcServerBound, and one local SETUP and one
% DELAYOFF sync action per class are appended to sn.sync. The caller
% generates the state space by reachability: a station may hold waiting jobs
% while its servers set up, which the population lattice does not enumerate.
%
% Served only at FCFS, with Markovian laws, a law pair for every served
% class, and not together with breakdowns, true BAS blocking, server pools,
% retrials, a MAP service or another controller block: each is refused by
% name (LINE:unsupported:SetupDelayOff).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

found = false;
R = sn.nclasses;
ERR = 'LINE:unsupported:SetupDelayOff';
if ~isfield(sn,'nodeparam') || isempty(sn.nodeparam)
    return
end
local = sn.nnodes + 1;
for ind = 1:sn.nnodes
    if ~sn.isstation(ind) || numel(sn.nodeparam) < ind || ~iscell(sn.nodeparam{ind})
        continue
    end
    np = sn.nodeparam{ind};
    has = false(1,R);
    for r = 1:min(R, numel(np))
        has(r) = isstruct(np{r}) && isfield(np{r},'setupTime') && ~isempty(np{r}.setupTime) ...
            && isfield(np{r},'delayoffTime') && ~isempty(np{r}.delayoffTime);
    end
    if ~any(has)
        continue
    end
    ist = sn.nodeToStation(ind);
    node = sn.nodenames{ind};
    if sn.sched(ist) ~= SchedStrategy.FCFS
        line_error(ERR, mfilename, sprintf(['SolverCTMC serves setup and delay-off only under FCFS; %s is %s. ' ...
            'Use SolverLDES.'], node, SchedStrategy.toText(sn.sched(ist))));
    end
    c = sn.nservers(ist);
    if ~isfinite(c)
        line_error(ERR, mfilename, sprintf('Setup and delay-off need a finite number of servers at %s.', node));
    end
    % every served class needs both laws: the setup an arrival starts and the
    % delay-off a departure starts are those of its own class
    % A REPLY answering a call held here needs no law of its own: it brings back
    % the server its call held, and that server follows the CALLING class's
    % delay-off law (State.afterEventExt).
    isreply = false(1,R);
    if isfield(sn,'syncreply') && ~isempty(sn.syncreply) && isfield(sn,'replyblock') && ~isempty(sn.replyblock)
        for r = 1:R
            if sn.syncreply(r) >= 0 && sn.replyblock(ind,r) > 0 % syncreply is 0-based, -1 none
                isreply(sn.syncreply(r)+1) = true;
            end
        end
    end
    for r = 1:R
        served = ~isempty(sn.proc{ist}{r}) && ~any(any(isnan(sn.proc{ist}{r}{1})));
        if served && ~has(r) && ~isreply(r)
            line_error(ERR, mfilename, sprintf(['Class %s is served at %s without a setup and delay-off law, ' ...
                'while other classes have one; SolverCTMC needs one per served class.'], sn.classnames{r}, node));
        end
    end
    clash = '';
    if isfield(sn,'hasbreakdown') && numel(sn.hasbreakdown) >= ind && sn.hasbreakdown(ind) == 1
        clash = 'server breakdowns';
    elseif ~isempty(sn.isbasblocking) && numel(sn.isbasblocking) >= ind && sn.isbasblocking(ind) == 1
        clash = 'true BAS blocking';
    elseif isstruct(sn.nodeparam{ind}) && isfield(sn.nodeparam{ind},'ctmcpool')
        clash = 'heterogeneous server pools';
    elseif isfield(sn,'retrialProc') && ~isempty(sn.retrialProc) && any(~cellfun(@isempty, sn.retrialProc(ist,:)))
        clash = 'retrials';
    elseif any(sn.procid(ist,:) == ProcessType.MAP | sn.procid(ist,:) == ProcessType.MMPP2)
        clash = 'a non-renewal (MAP) service';
    elseif sn.nvars(ind, 2*R+1) ~= 0
        % the shared controller column; the REPLY blocked-server counters in
        % columns 2R+2..3R+1 coexist with the block and stay the row's tail
        clash = 'another station controller (polling or round robin)';
    end
    if ~isempty(clash)
        line_error(ERR, mfilename, sprintf('SolverCTMC does not combine setup and delay-off with %s at %s. Use SolverLDES.', clash, node));
    end
    info = struct('ist', ist, 'c', c, 'setup', {cell(1,R)}, 'delay', {cell(1,R)}, 'width', 0);
    off = 1;
    for r = find(has)
        info.setup{r} = sub_ph(np{r}.setupTime, 'setup', node, sn.classnames{r}, off, ERR);
        off = off + numel(info.setup{r}.alpha);
    end
    for r = find(has)
        info.delay{r} = sub_ph(np{r}.delayoffTime, 'delay-off', node, sn.classnames{r}, off, ERR);
        off = off + numel(info.delay{r}.alpha);
    end
    info.width = off;
    % columns after the block: the REPLY blocked-server counters (State.replyBlockInfo)
    rinfo = State.replyBlockInfo(sn, ind);
    info.tail = rinfo.width;
    if ~isfield(sn,'ctmcstate') || numel(sn.ctmcstate) < sn.nnodes
        sn.ctmcstate = cell(sn.nnodes, 1);
    end
    ext = sn.ctmcstate{ind};
    if isempty(ext), ext = struct(); end
    ext.setup = info;
    sn.ctmcstate{ind} = ext;
    sn.nvars(ind, 2*R+1) = info.width;
    isf = sn.nodeToStateful(ind);
    if ~isempty(sn.state) && numel(sn.state) >= isf && ~isempty(sn.state{isf})
        st0 = sn.state{isf};
        cut = size(st0,2) - info.tail;
        sn.state{isf} = [st0(:,1:cut), zeros(size(st0,1), info.width), st0(:,cut+1:end)];
    end
    for r = find(has)
        sn.sync{end+1,1} = struct('active', {{Event(EventType.SETUP, ind, r)}}, ...
            'passive', {{Event(EventType.LOCAL, local, r, 1.0)}});
        sn.sync{end+1,1} = struct('active', {{Event(EventType.DELAYOFF, ind, r)}}, ...
            'passive', {{Event(EventType.LOCAL, local, r, 1.0)}});
    end
    found = true;
end
end

function law = sub_ph(proc, what, node, cls, off, ERR)
% phase-type form (alpha, T, t) of a setup or delay-off law stored as its
% getProcess {D0, D1} pair
if ~iscell(proc) || numel(proc) < 2 || ~isnumeric(proc{1}) || ~isnumeric(proc{2}) ...
        || size(proc{1},1) ~= size(proc{1},2) || any(isnan(proc{1}(:)))
    line_error(ERR, mfilename, sprintf(['SolverCTMC needs a Markovian %s law at %s for class %s; ' ...
        'the declared law has no phase-type form. Use SolverLDES.'], what, node, cls));
end
T = proc{1};
t = -sum(T, 2);
D1 = proc{2};
k = find(t > 0, 1);
alpha = D1(k,:) / t(k);
law = struct('alpha', alpha(:)', 'T', T, 't', t(:), 'off', off);
end
