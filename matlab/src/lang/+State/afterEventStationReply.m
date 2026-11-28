function [outspace, outrate, outprob, outstart] = afterEventStationReply(sn, ind, ist, class, K, Ks, S, pie, space_buf, space_srv, space_var)
% [OUTSPACE, OUTRATE, OUTPROB, OUTSTART] = AFTEREVENTSTATIONREPLY(SN, IND, IST, CLASS, K, KS, S, PIE, SPACE_BUF, SPACE_SRV, SPACE_VAR)
%
% OUTSTART is the START annotation of each successor row (see State.tagArc):
% the reply takes the server it just released whenever one is free, which is a
% service start like any other; a reply that has to queue starts nobody.
%
% Arrival of a REPLY signal class at the FCFS station that is holding a server
% for the matching synchronous call. The reply completes the call:
%
%   1. one held server of the calling class is released (the reply block
%      counter is decremented);
%   2. if jobs are waiting, the head of line takes the released server, since
%      those jobs queued before the reply arrived (FCFS buffer is right-aligned,
%      head of line = rightmost occupied slot);
%   3. the reply itself then joins like an ordinary arrival: into a server if
%      one is still free, otherwise at the tail of the buffer.
%
% Unlike a NEGATIVE or CATASTROPHE signal the reply is NOT annihilated: it is a
% job that carries the call result onward, so it is served here (typically
% Immediate) and routed on by the ordinary routing matrix. This mirrors LDES,
% where a REPLY arrival frees the blocked server and then continues routing.
%
% The event is passive: the rate is set by the active departure at the callee.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

R = sn.nclasses;
rinfo = State.replyBlockInfo(sn, ind);

% The calling class this reply releases: the class whose expected reply is
% CLASS and which holds a block here. sn.syncreply is stored 0-based.
callclass = 0;
for r = rinfo.classes
    if sn.syncreply(r) + 1 == class
        callclass = r;
        break
    end
end

outspace = [];
outrate = [];
outprob = [];
outstart = [];
for row = 1:size(space_srv,1)
    buf = space_buf(row,:);
    srv = space_srv(row,:);
    var = space_var(row,:);

    if callclass > 0 && var(rinfo.slot(callclass)) > 0
        var(rinfo.slot(callclass)) = var(rinfo.slot(callclass)) - 1;
        % PASS-THROUGH: the released server is taken by the REPLY itself, never
        % by a waiting job. The reply is the released work of a call this
        % station already paid for, so it does not queue behind the residents
        % (queueing it gave QLen 0.125 and residence 0.0996 against 0 in LDES,
        % and stole capacity, costing 5% of throughput). Its service is
        % typically Immediate, so the server is handed back at once and the
        % ordinary FCFS departure path then promotes the head of line -- which
        % also keeps sum(srv) <= S, unlike admitting the reply on top of a
        % promoted job.
    end
    [sp, pr, st] = sub_joinReply(sn, ind, ist, class, K, Ks, S, pie, buf, srv, var);
    outspace = [outspace; sp]; %#ok<AGROW>
    outprob = [outprob; pr]; %#ok<AGROW>
    outstart = State.tagArc(outstart, size(outspace,1), size(sp,1), R, st);
end
outrate = -1*ones(size(outspace,1),1); % passive action
outstart = State.tagPad(outstart, size(outspace,1), R);
end

function [sp, pr, st] = sub_joinReply(sn, ind, ist, class, K, Ks, S, pie, buf, srv, var)
% The reply job joins the station: into a free server (enumerating its entry
% phase) or, if all remaining servers are busy, at the tail of the buffer.
[~, nb] = State.replyBlocked(sn, ind, var);
Seff = S(ist) - nb;
sp = [];
pr = [];
st = 0; % class starting service on these rows, 0 = the reply queues
fits = sum(srv) < Seff;
if isfield(sn,'ctmcstate') && numel(sn.ctmcstate) >= ind && isstruct(sn.ctmcstate{ind}) ...
        && isfield(sn.ctmcstate{ind},'parallel') && ~isempty(sn.ctmcstate{ind}.parallel)
    % server parallelism: count SERVERS, n_r per job in service and per call held
    info = sn.ctmcstate{ind}.parallel;
    busy = 0;
    for r = 1:numel(K)
        busy = busy + info.par(r) * sum(srv(Ks(r)+1:Ks(r)+K(r)));
    end
    fits = busy + State.ctmcHeldServers(sn, ind, var) + info.par(class) <= info.c;
end
if fits
    pentry = pie{ist}{class};
    for kentry = 1:K(class)
        if pentry(kentry) <= 0
            continue
        end
        srv_k = srv;
        srv_k(Ks(class)+kentry) = srv_k(Ks(class)+kentry) + 1;
        sp = [sp; buf, srv_k, var]; %#ok<AGROW>
        pr = [pr; pentry(kentry)]; %#ok<AGROW>
    end
    st = class; % the reply took a free server
    return
end
% All available servers busy: queue at the tail. The FCFS buffer is
% right-aligned with the newest job leftmost, so the tail is the last empty
% slot; grow the buffer by one column when it is full, as the ordinary arrival
% branch of State.afterEventStation does.
emptypos = find(buf == 0, 1, 'last');
if isempty(emptypos)
    buf = [0, buf];
    emptypos = 1;
end
buf(emptypos) = class;
sp = [buf, srv, var];
pr = 1;
end
