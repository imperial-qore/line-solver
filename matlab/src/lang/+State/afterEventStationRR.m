function [outspace, outrate, outprob, eventCache, outstart, outpreempt] = afterEventStationRR(sn, ind, ist, inspace, event, class, isSimulation, eventCache, ...
    R, S, K, Ks, pie, mu, phi, proc, capacity, classcap, V, lldscaling, lldlimit, cdscaling, key)
% [OUTSPACE, OUTRATE, OUTPROB, EVENTCACHE, OUTSTART, OUTPREEMPT] = AFTEREVENTSTATIONRR(...)
%
% Event handler for round-robin (SchedStrategy.RR) stations: FCFS service
% with a finite time slice (quantum), Haverkort (1998), Sect. 6.4. The job in
% service runs until its service completes or its quantum expires, whichever
% is first. On expiry it is preempted, keeps its service phase (preemptive
% resume) and rejoins the TAIL of the queue, while the head of the queue
% enters service. Every entry into service draws a fresh quantum. There is no
% context-switch overhead.
%
% State layout (State.fromMarginal, State.rrInfo): the FCFS preempt-resume
% row [buffer | server | vars]. The buffer holds right-aligned (class, phase)
% pairs, the OLDEST waiting job on the right and empty pairs on the left; a
% fresh arrival that waits stores the service phase drawn at arrival, a
% preempted job the phase it held. The server columns count the class-r jobs
% in service per service phase, and the node block of the vars (nvars column
% 2*R+1) refines them into m(r,k,q), the jobs in service phase k whose
% quantum is in phase q.
%
% - ARV (passive): the job enters an idle server in service phase k ~ pie
%   and quantum phase q ~ alpha_r, or else joins the buffer tail.
% - DEP (active): a class-`class` job completes from (k,q) at rate
%   m(class,k,q) t_k; the head of the buffer then enters service with a
%   fresh quantum.
% - PHASE (active, class `class`): the service phase moves k->k' at rate
%   m D0(k,k') keeping q; the quantum phase moves q->q' at rate m T(q,q');
%   the quantum expires at rate m tq(q). An expired job goes to the buffer
%   tail and the head enters service with a fresh quantum; with an empty
%   buffer the expired job restarts at once with a fresh quantum, which is a
%   self-loop when the quantum is exponential and is then not emitted.
%
% Load and class dependence scale the service transitions only: the quantum
% is a time slice of wall-clock time and is not sped up with the server.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

outspace = [];
outrate = [];
outprob = [];
outstart = [];
outpreempt = [];

rinfo = State.rrInfo(sn, ind);
if ~all(rinfo.markovian)
    bad = find(~rinfo.markovian, 1);
    line_error('LINE:unsupported:Det', mfilename, sprintf(['The quantum of class %s at round-robin station %s has no ' ...
        'renewal phase-type form, so it has no state-space representation. Use a phase-type quantum ' ...
        '(Exp, Erlang, HyperExp, APH, Coxian, PH) or simulate the model with SolverLDES.'], ...
        sn.classnames{bad}, sn.nodenames{ind}));
end
if any(sn.nvars(ind,1:R) > 0)
    line_error('LINE:unsupported:MAP', mfilename, sprintf(['Round-robin station %s has a Markov-modulated (MAP) service, ' ...
        'whose modulating phase would have to survive the quantum preemptions; this is not encoded.'], sn.nodenames{ind}));
end
if event ~= EventType.ARV && event ~= EventType.DEP && event ~= EventType.PHASE
    line_error('LINE:unsupported:SchedStrategy_RR', mfilename, sprintf(['Event %s is not supported at round-robin station %s ' ...
        '(no reneging, retrial, breakdown or switchover at an RR queue).'], EventType.toText(event), sn.nodenames{ind}));
end

sumK = sum(K);
W = size(inspace,2);
bufw = W - sumK - V;
srvcols = bufw + (1:sumK);
rroff = bufw + sumK + sum(sn.nvars(ind,1:2*R)); % last column before the RR block
blk = @(r,k,q) rroff + rinfo.off(r) + (k-1)*rinfo.Q(r) + q;

for row=1:size(inspace,1)
    x = inspace(row,:);
    buf = x(1:bufw);
    nbufjobs = sum(buf(1:2:end) > 0);
    nsrv = sum(x(srvcols));
    ni = nbufjobs + nsrv;
    nir = zeros(1,R);
    for r=1:R
        nir(r) = sum(buf(1:2:end) == r) + sum(x(srvcols(Ks(r)+(1:K(r)))));
    end
    switch event
        case EventType.ARV
            if isfield(sn,'issignal') && ~isempty(sn.issignal) && sn.issignal(class)
                line_error('LINE:unsupported:Signal', mfilename, sprintf(['Signal (negative customer) arrivals are not supported ' ...
                    'at round-robin station %s.'], sn.nodenames{ind}));
            end
            if isfield(sn,'balkingStrategy') && ~isempty(sn.balkingStrategy) && size(sn.balkingStrategy,1) >= ist ...
                    && sn.balkingStrategy(ist,class) ~= 0
                line_error('LINE:unsupported:Balking', mfilename, sprintf('Balking is not supported at round-robin station %s.', sn.nodenames{ind}));
            end
            if ni + 1 > capacity(ist) || nir(class) + 1 > classcap(ist,class)
                if State.isPhysicalCapacity(sn, ist, class) && State.arrivalIsLost(sn, ist, class)
                    % lost arrival: self-loop, so the offered job is counted
                    outspace = [outspace; x]; %#ok<AGROW>
                    outrate = [outrate; -1]; %#ok<AGROW>
                    outprob = [outprob; 1]; %#ok<AGROW>
                    outstart = [outstart; zeros(1,R)]; %#ok<AGROW>
                    outpreempt = [outpreempt; zeros(1,R)]; %#ok<AGROW>
                end
                continue % blocked, or beyond the state-space cutoff
            end
            pentry = pie{ist}{class};
            for kentry=1:K(class)
                if pentry(kentry) <= 0
                    continue
                end
                if nsrv < S(ist)
                    % an idle server: start at once with a fresh quantum
                    qa = rinfo.qa{class};
                    for q=1:rinfo.Q(class)
                        if qa(q) <= 0
                            continue
                        end
                        y = x;
                        y(srvcols(Ks(class)+kentry)) = y(srvcols(Ks(class)+kentry)) + 1;
                        y(blk(class,kentry,q)) = y(blk(class,kentry,q)) + 1;
                        st = zeros(1,R); st(class) = 1;
                        outspace = sub_append(outspace, y);
                        outrate = [outrate; -1]; %#ok<AGROW>
                        outprob = [outprob; pentry(kentry)*qa(q)]; %#ok<AGROW>
                        outstart = [outstart; st]; %#ok<AGROW>
                        outpreempt = [outpreempt; zeros(1,R)]; %#ok<AGROW>
                    end
                else
                    % all servers busy: join the buffer tail
                    y = [sub_bufpush(buf, class, kentry), x((bufw+1):end)];
                    outspace = sub_append(outspace, y);
                    outrate = [outrate; -1]; %#ok<AGROW>
                    outprob = [outprob; pentry(kentry)]; %#ok<AGROW>
                    outstart = [outstart; zeros(1,R)]; %#ok<AGROW>
                    outpreempt = [outpreempt; zeros(1,R)]; %#ok<AGROW>
                end
            end
        case EventType.DEP
            xv = sub_routeadvance(sn, ind, R, x, bufw + sumK, class);
            scale = sub_scale(cdscaling, lldscaling, lldlimit, ist, nir, ni, class);
            for k=1:K(class)
                tk = mu{ist}{class}(k)*phi{ist}{class}(k);
                if ~(tk > 0)
                    continue
                end
                for q=1:rinfo.Q(class)
                    m = x(blk(class,k,q));
                    if m <= 0
                        continue
                    end
                    y = xv;
                    y(srvcols(Ks(class)+k)) = y(srvcols(Ks(class)+k)) - 1;
                    y(blk(class,k,q)) = y(blk(class,k,q)) - 1;
                    [ys, ps, st] = sub_promote(y, bufw, srvcols, Ks, rinfo, blk, R);
                    for j=1:size(ys,1)
                        outspace = sub_append(outspace, ys(j,:));
                        outrate = [outrate; scale*m*tk*ps(j)]; %#ok<AGROW>
                        outprob = [outprob; 1]; %#ok<AGROW>
                        outstart = [outstart; st(j,:)]; %#ok<AGROW>
                        outpreempt = [outpreempt; zeros(1,R)]; %#ok<AGROW>
                    end
                end
            end
        case EventType.PHASE
            scale = sub_scale(cdscaling, lldscaling, lldlimit, ist, nir, ni, class);
            D0 = proc{ist}{class}{1};
            T = rinfo.qT{class};
            tq = rinfo.qt{class};
            qa = rinfo.qa{class};
            for k=1:K(class)
                for q=1:rinfo.Q(class)
                    m = x(blk(class,k,q));
                    if m <= 0
                        continue
                    end
                    % service phase move, the quantum phase is kept
                    for kd=setdiff(1:K(class),k)
                        if D0(k,kd) <= 0
                            continue
                        end
                        y = x;
                        y(srvcols(Ks(class)+k)) = y(srvcols(Ks(class)+k)) - 1;
                        y(srvcols(Ks(class)+kd)) = y(srvcols(Ks(class)+kd)) + 1;
                        y(blk(class,k,q)) = y(blk(class,k,q)) - 1;
                        y(blk(class,kd,q)) = y(blk(class,kd,q)) + 1;
                        outspace = sub_append(outspace, y);
                        outrate = [outrate; scale*m*D0(k,kd)]; %#ok<AGROW>
                        outprob = [outprob; 1]; %#ok<AGROW>
                        outstart = [outstart; zeros(1,R)]; %#ok<AGROW>
                        outpreempt = [outpreempt; zeros(1,R)]; %#ok<AGROW>
                    end
                    % quantum phase move, the service phase is kept
                    for qd=setdiff(1:rinfo.Q(class),q)
                        if T(q,qd) <= 0
                            continue
                        end
                        y = x;
                        y(blk(class,k,q)) = y(blk(class,k,q)) - 1;
                        y(blk(class,k,qd)) = y(blk(class,k,qd)) + 1;
                        outspace = sub_append(outspace, y);
                        outrate = [outrate; m*T(q,qd)]; %#ok<AGROW>
                        outprob = [outprob; 1]; %#ok<AGROW>
                        outstart = [outstart; zeros(1,R)]; %#ok<AGROW>
                        outpreempt = [outpreempt; zeros(1,R)]; %#ok<AGROW>
                    end
                    % quantum expiry
                    if tq(q) <= 0
                        continue
                    end
                    y = x;
                    y(srvcols(Ks(class)+k)) = y(srvcols(Ks(class)+k)) - 1;
                    y(blk(class,k,q)) = y(blk(class,k,q)) - 1;
                    if nbufjobs == 0
                        % nobody waits: the job restarts with a fresh quantum
                        for qd=1:rinfo.Q(class)
                            if qa(qd) <= 0 || qd == q
                                continue % a restart in the same phase is a self-loop
                            end
                            z = y;
                            z(srvcols(Ks(class)+k)) = z(srvcols(Ks(class)+k)) + 1;
                            z(blk(class,k,qd)) = z(blk(class,k,qd)) + 1;
                            outspace = sub_append(outspace, z);
                            outrate = [outrate; m*tq(q)*qa(qd)]; %#ok<AGROW>
                            outprob = [outprob; 1]; %#ok<AGROW>
                            outstart = [outstart; zeros(1,R)]; %#ok<AGROW>
                            outpreempt = [outpreempt; zeros(1,R)]; %#ok<AGROW>
                        end
                    else
                        % head of the buffer enters service, the expired job
                        % goes to the tail with its service phase k
                        [ys, ps, st] = sub_promote(y, bufw, srvcols, Ks, rinfo, blk, R);
                        for j=1:size(ys,1)
                            z = [sub_bufpush(ys(j,1:bufw), class, k), ys(j,(bufw+1):end)];
                            pr = zeros(1,R); pr(class) = 1;
                            outspace = sub_append(outspace, z);
                            outrate = [outrate; m*tq(q)*ps(j)]; %#ok<AGROW>
                            outprob = [outprob; 1]; %#ok<AGROW>
                            outstart = [outstart; st(j,:)]; %#ok<AGROW>
                            outpreempt = [outpreempt; pr]; %#ok<AGROW>
                        end
                    end
                end
            end
    end
end

outstart = State.tagPad(outstart, size(outspace,1), R);
outpreempt = State.tagPad(outpreempt, size(outspace,1), R);

if isSimulation
    if ~isnan(key) && isobject(eventCache)
        eventCache{key} = {outprob, outspace, outrate, outstart, outpreempt};
    end
    if size(outspace,1) > 1
        if event == EventType.ARV
            cum_prob = cumsum(outprob) / sum(outprob);
            firing_ctr = 1 + max([0, find(rand > cum_prob')]);
            outspace = outspace(firing_ctr,:);
            outrate = -1;
            outprob = 1;
        else
            tot_rate = sum(outrate);
            cum_rate = cumsum(outrate) / tot_rate;
            firing_ctr = 1 + max([0, find(rand > cum_rate')]);
            outspace = outspace(firing_ctr,:);
            outrate = tot_rate;
            outprob = 1;
        end
        outstart = outstart(firing_ctr,:);
        outpreempt = outpreempt(firing_ctr,:);
    end
end
end

function out = sub_append(out, y)
% Stack successor rows; a buffer that grew is wider, and since the buffer is
% right-aligned the narrower rows are padded on the left.
if isempty(out)
    out = y;
    return
end
if size(y,2) > size(out,2)
    out = [zeros(size(out,1), size(y,2)-size(out,2)), out];
elseif size(y,2) < size(out,2)
    y = [zeros(1, size(out,2)-size(y,2)), y];
end
out = [out; y];
end

function buf = sub_bufpush(buf, r, k)
% Put a (class r, phase k) job at the TAIL of the right-aligned pair buffer,
% the rightmost empty pair, prepending an empty pair when the buffer is full.
cls = buf(1:2:end);
e = find(cls == 0, 1, 'last');
if isempty(e)
    buf = [0, 0, buf];
    e = 1;
end
buf(2*e-1) = r;
buf(2*e) = k;
end

function [ys, ps, st] = sub_promote(y, bufw, srvcols, Ks, rinfo, blk, R)
% Move the HEAD of the buffer (the rightmost non-empty pair) into service
% with its stored service phase and a fresh quantum. Returns one row per
% initial quantum phase, with its probability and START tag; a row with an
% empty buffer is returned unchanged.
buf = y(1:bufw);
cls = buf(1:2:end);
h = find(cls > 0, 1, 'last');
if isempty(h)
    ys = y;
    ps = 1;
    st = zeros(1,R);
    return
end
c = buf(2*h-1);
kc = buf(2*h);
buf = [0, 0, buf(1:(2*h-2)), buf((2*h+1):end)];
y(1:bufw) = buf;
y(srvcols(Ks(c)+kc)) = y(srvcols(Ks(c)+kc)) + 1;
qa = rinfo.qa{c};
ys = zeros(0, numel(y));
ps = zeros(0, 1);
st = zeros(0, R);
for q=1:rinfo.Q(c)
    if qa(q) <= 0
        continue
    end
    z = y;
    z(blk(c,kc,q)) = z(blk(c,kc,q)) + 1;
    ys(end+1,:) = z; %#ok<AGROW>
    ps(end+1,1) = qa(q); %#ok<AGROW>
    t = zeros(1,R); t(c) = 1;
    st(end+1,:) = t; %#ok<AGROW>
end
end

function x = sub_routeadvance(sn, ind, R, x, varstart, cls)
% Advance the round-robin routing pointer of the departing class CLS, as the
% FCFS DEP arm of State.afterEventStation does.
slot = varstart + sum(sn.nvars(ind,1:(R+cls)));
switch sn.routing(ind,cls)
    case RoutingStrategy.RROBIN
        ol = sn.nodeparam{ind}{cls}.outlinks;
        idx = find(x(slot) == ol);
        if idx < length(ol)
            x(slot) = ol(idx+1);
        else
            x(slot) = ol(1);
        end
    case RoutingStrategy.WRROBIN
        if isfield(sn.nodeparam{ind}{cls}, 'weighted_outlinks') && ~isempty(sn.nodeparam{ind}{cls}.weighted_outlinks)
            cycle_len = length(sn.nodeparam{ind}{cls}.weighted_outlinks);
        else
            cycle_len = length(sn.nodeparam{ind}{cls}.outlinks);
        end
        pos = x(slot);
        if pos < 1 || pos >= cycle_len
            x(slot) = 1;
        else
            x(slot) = pos + 1;
        end
end
end

function s = sub_scale(cdscaling, lldscaling, lldlimit, ist, nir, ni, class)
% Load- and class-dependent speed of the server at the current population.
if ni <= 0
    s = 1;
    return
end
s = State.cdclassfactor(cdscaling{ist}, nir, 1, class) * lldscaling(ist, min(ni, lldlimit));
end
