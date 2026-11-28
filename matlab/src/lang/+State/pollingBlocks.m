function trips = pollingBlocks(pinfo, srvclass, nbuf, R)
% TRIPS = POLLINGBLOCKS(PINFO, SRVCLASS, NBUF, R)
%
% Every controller configuration compatible with a service facility holding a
% class-SRVCLASS job (0 when empty) and buffers holding NBUF. Returns one
% [pos, swk, ctr] triple per configuration, in full regardless of which columns
% State.pollingInfo materializes (project with State.pollingProject), and zero
% rows when the combination is unoccupiable.
%
% The three tangible configurations of State.pollingInfo map as follows.
%
% SERVING(p): the server stands at the buffer of the job it is serving, so pos
% is pinned to srvclass. The visit budget is free within the bounds its
% discipline can have left it in:
%   GATED        ctr counts the jobs admitted at the polling instant that have
%                not completed, the one in service included, so ctr >= 1; and
%                the ctr-1 still uncompleted ones are all waiting in the
%                buffer, so ctr-1 <= nbuf(p).
%   KLIMITED     1 <= ctr <= K, the one in service counted.
%   GLIMITED     as GATED, and the admitted count is also capped at K, so
%                1 <= ctr <= min(K, nbuf(p)+1).
%   DECREMENTING ctr is the population the visit is driving the class down to;
%                it started at one below the level found and the visit is still
%                running, so the current population nbuf(p)+1 exceeds it.
%
% SWITCHING(q): the facility must be empty, and q must be a buffer whose
% switchover takes time, since a zero-time one is never dwelt in. Every phase
% of that switchover is reachable. Jobs may wait meanwhile: this is exactly the
% configuration that makes a polling station non-work-conserving.
%
% PARKED: the facility and the whole station are empty and no switchover takes
% time. With work waiting and only immediate switchovers the server would have
% reached it in zero time, so an idle facility and a non-empty station is
% unoccupiable and yields no rows at all. That pruning matters even when no
% column is materialized: leaving those rows in the state space would make the
% generator reducible.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

% With a polling table, a load-dependent order or a visit timer the triples
% become full controller vectors [pos, swk, ctr, src, tht, trt_1..trt_R]
% (see State.pollingInfo), enumerated by the same rules plus:
%   SERVING(p)   with a table every position p of class srvclass when pos is
%                materialized; tht in 1..T (0 too for a non-preemptive timer,
%                the expired-awaiting-completion state).
%   SWITCHING    under a load-dependent order the destination is any polled
%                buffer and src any buffer whose leg is timed.
%   PARKED       under a load-dependent order the server waits wherever it
%                was whenever the station is empty, at every position when the
%                legs are timed (pos materialized) and canonically otherwise.
%   trt          GLOBAL timers: every phase of each rotation timer, expired
%                (0) included, independently of the rest.

R = numel(pinfo.polled);
W = 5 + R;
trips = zeros(0,W);

% rotation-timer configurations (one row of trt_1..trt_R each)
T = zeros(1,R);
if pinfo.tmode == PollingTimer.GLOBAL
    for r = find(pinfo.polled)
        Tn = zeros(0,R);
        for k = 0:pinfo.tK(r)
            Tk = T;
            Tk(:,r) = k;
            Tn = [Tn; Tk]; %#ok<AGROW>
        end
        T = Tn;
    end
end

if srvclass > 0
    if ~pinfo.polled(srvclass)
        return % a buffer outside the cyclic order can hold no job
    end
    switch pinfo.ptype
        case PollingType.EXHAUSTIVE
            ctrset = 0;
        case PollingType.GATED
            ctrset = 1:(nbuf(srvclass)+1);
        case PollingType.KLIMITED
            ctrset = 1:pinfo.pk;
        case PollingType.DECREMENTING
            ctrset = 0:nbuf(srvclass);
        case PollingType.GLIMITED
            ctrset = 1:min(pinfo.pk, nbuf(srvclass)+1);
    end
    if pinfo.tmode == PollingTimer.NONE
        thtset = 0;
    elseif pinfo.tpreempt
        thtset = 1:pinfo.tK(srvclass);
    else
        thtset = 0:pinfo.tK(srvclass);
    end
    if pinfo.wpos
        posset = find(pinfo.ring == srvclass);
    else
        posset = pinfo.posOf(srvclass);
    end
    for pos = posset
        for ctr = ctrset
            for tht = thtset
                for t = 1:size(T,1)
                    trips(end+1,:) = [pos, 0, ctr, 0, tht, T(t,:)]; %#ok<AGROW>
                end
            end
        end
    end
else
    if pinfo.ld
        if pinfo.wsrc
            srcset = find(pinfo.hasSw);
        else
            srcset = find(pinfo.hasSw, 1, 'first');
        end
        for i = srcset
            for j = find(pinfo.polled)
                if pinfo.wsrc && j == i
                    continue % a timed leg is never paid to stay put
                end
                for swk = 1:pinfo.Ksw(i)
                    for t = 1:size(T,1)
                        trips(end+1,:) = [j, swk, 0, i, 0, T(t,:)]; %#ok<AGROW>
                    end
                end
            end
        end
        if sum(nbuf) == 0
            if pinfo.wpos
                parkset = find(pinfo.polled);
            else
                parkset = pinfo.canonPos;
            end
            for p = parkset
                for t = 1:size(T,1)
                    trips(end+1,:) = [p, 0, 0, 0, 0, T(t,:)]; %#ok<AGROW>
                end
            end
        end
        return
    end
    for q = find(pinfo.hasSw)
        for swk = 1:pinfo.Ksw(q)
            for t = 1:size(T,1)
                trips(end+1,:) = [q, swk, 0, 0, 0, T(t,:)]; %#ok<AGROW>
            end
        end
    end
    if ~any(pinfo.hasSw) && sum(nbuf) == 0
        if pinfo.wpos
            parkset = 1:pinfo.M; % a table that repeats a class: the park position is observable
        else
            parkset = pinfo.canonPos; % parked, pos canonical
        end
        for p = parkset
            for t = 1:size(T,1)
                trips(end+1,:) = [p, 0, 0, 0, 0, T(t,:)]; %#ok<AGROW>
            end
        end
    end
end
end
