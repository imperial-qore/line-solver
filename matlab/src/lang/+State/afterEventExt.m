function [outspace, outrate, outprob, outstart, outpreempt, handled] = afterEventExt(sn, ind, inspace, event, class, isSimulation, noPromote)
% [OUTSPACE, OUTRATE, OUTPROB, OUTSTART, OUTPREEMPT, HANDLED] = AFTEREVENTEXT(SN, IND, INSPACE, EVENT, CLASS, ISSIMULATION, NOPROMOTE)
%
% Station extensions that SolverCTMC prepares on its own copy of the struct
% (sn.ctmcstate{ind}, see solver_ctmc_setup, solver_ctmc_attempts and
% solver_ctmc_parallelism) and that wrap the ordinary events of
% State.afterEvent. MATLAB twin of the wrappers in the Python after_event
% (state/setup_delayoff.py, state/retrial_attempts.py,
% state/server_parallelism.py):
%
%   setup     server setup and delay-off at an FCFS station: the ARV first
%             applies the block move (wake a DELAYOFF server, else start an
%             OFF server's setup under the arriving class's law), the DEP
%             starts the departing class's delay-off on a server it freed onto
%             an empty buffer, and SETUP/DELAYOFF are the block's own clocks.
%   attempts  retrial with a finite number of attempts: the attempt-level
%             counters ride along the ARV (an arrival joining the orbit
%             enters level 0) and split the RETRY over the levels; a job
%             failing its last allowed retry is lost.
%   parallel  server parallelism at an FCFS station: a DEP frees its job's
%             servers without the ordinary one-for-one promotion, then the
%             head-of-line jobs start while the head fits.
%
% HANDLED is false when the event is not one the extension wraps, in which
% case the caller proceeds with the ordinary handlers. The inner calls go
% through State.afterEvent with its BYPASS flag set.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

R = sn.nclasses;
outspace = []; outrate = []; outprob = []; outstart = zeros(0,R); outpreempt = zeros(0,R);
handled = false;
ext = sn.ctmcstate{ind};
inner = @(rows, ev, cls, np) State.afterEvent(sn, ind, rows, ev, cls, isSimulation, [], [], np, true);

if isfield(ext, 'setup') && ~isempty(ext.setup) && any(event == [EventType.ARV, EventType.DEP, EventType.SETUP, EventType.DELAYOFF])
    handled = true;
    info = ext.setup;
    if event == EventType.SETUP || event == EventType.DELAYOFF
        [outspace, outrate, outprob, outstart] = setupLocal(sn, ind, inspace, event, class, info);
        outpreempt = zeros(size(outspace,1), R);
        return
    end
    for i = 1:size(inspace,1)
        row = inspace(i,:);
        if event == EventType.ARV
            [vrows, vw] = setupArrivalVariants(sn, ind, row, class, info);
            for v = 1:size(vrows,1)
                [o, rt, pr, ~, st, pe] = inner(vrows(v,:), event, class, noPromote);
                [outspace, outrate, outprob, outstart, outpreempt] = collect(outspace, outrate, outprob, outstart, outpreempt, o, rt, pr, st, pe, vw(v), [], R);
            end
        else
            [o, rt, pr, ~, st, pe] = inner(row, event, class, noPromote);
            post = @(r_) setupDepartureVariants(sn, ind, r_, class, info);
            [outspace, outrate, outprob, outstart, outpreempt] = collect(outspace, outrate, outprob, outstart, outpreempt, o, rt, pr, st, pe, 1, post, R);
        end
    end
    return
end

if isfield(ext, 'attempts') && ~isempty(ext.attempts) && (event == EventType.ARV || event == EventType.RETRY)
    handled = true;
    info = ext.attempts;
    M = info.M;
    for i = 1:size(inspace,1)
        row = inspace(i,:);
        n = numel(row);
        if event == EventType.ARV
            [o, rt, pr, ~, st, pe] = inner(row, event, class, noPromote);
            if isempty(o)
                continue
            end
            before = 0;
            if class == info.cls
                before = orbitSize(sn, ind, row, info);
            end
            for j = 1:size(o,1)
                new = o(j,:);
                if class == info.cls && orbitSize(sn, ind, new, info) > before
                    new(n-M+1) = new(n-M+1) + 1; % the arrival found every server busy: level 0
                end
                [outspace, outrate, outprob, outstart, outpreempt] = addRow(outspace, outrate, outprob, outstart, outpreempt, ...
                    new, pick(rt, j), pick(pr, j), pickRow(st, j, R), pickRow(pe, j, R));
            end
            continue
        end
        % RETRY of the retrial class
        if class ~= info.cls
            continue
        end
        blk = row(n-M+1:n);
        orbit = sum(blk);
        if orbit <= 0
            continue
        end
        [o, rt, pr, ~, st, ~] = inner(row, event, class, noPromote);
        if ~isempty(o) && serverFree(sn, ind, row, info)
            % the ordinary retry fired the whole orbit at orbit*mu; split it
            % over the levels by their share of the orbit
            for j = 1:size(o,1)
                for a = 1:M
                    if blk(a) <= 0
                        continue
                    end
                    new = o(j,:);
                    new(n-M+a) = new(n-M+a) - 1;
                    [outspace, outrate, outprob, outstart, outpreempt] = addRow(outspace, outrate, outprob, outstart, outpreempt, ...
                        new, pick(rt, j) * blk(a) / orbit, pick(pr, j), pickRow(st, j, R), zeros(1,R));
                end
            end
            continue
        end
        % every server busy: each level-a job fails at its own rate
        for a = 1:M
            if blk(a) <= 0
                continue
            end
            new = row;
            new(n-M+a) = new(n-M+a) - 1;
            if a < M
                new(n-M+a+1) = new(n-M+a+1) + 1;
            else
                new = dropOrbitJob(sn, ind, new, info); % the job is lost
            end
            [outspace, outrate, outprob, outstart, outpreempt] = addRow(outspace, outrate, outprob, outstart, outpreempt, ...
                new, blk(a) * info.mu, 1, zeros(1,R), zeros(1,R));
        end
    end
    return
end

if isfield(ext, 'parallel') && ~isempty(ext.parallel) && event == EventType.DEP && ~noPromote
    handled = true;
    info = ext.parallel;
    [o, rt, pr, ~, st, pe] = inner(inspace, event, class, true);
    for j = 1:size(o,1)
        [prows, pp, pstart] = promoteFitting(sn, ind, o(j,:), info);
        for q = 1:size(prows,1)
            st_j = pickRow(st, j, R) + pstart(q,:);
            % active event: the promotion's phase split goes into the rate
            [outspace, outrate, outprob, outstart, outpreempt] = addRow(outspace, outrate, outprob, outstart, outpreempt, ...
                prows(q,:), pick(rt, j) * pp(q), pick(pr, j), st_j, pickRow(pe, j, R));
        end
    end
    return
end
end

% ------------------------------------------------------------------ helpers
function v = pick(x, j)
if isempty(x)
    v = 1;
elseif numel(x) == 1
    v = x;
else
    v = x(min(j, numel(x)));
end
end

function v = pickRow(x, j, R)
if isempty(x)
    v = zeros(1,R);
else
    v = x(min(j, size(x,1)),:);
end
end

function [os, ors, ops, oss, ope] = addRow(os, ors, ops, oss, ope, row, rate, prob, st, pe)
if ~isempty(os) && size(os,2) ~= numel(row)
    w = max(size(os,2), numel(row));
    os = [zeros(size(os,1), w-size(os,2)), os];
    row = [zeros(1, w-numel(row)), row];
end
os = [os; row];
ors = [ors; rate];
ops = [ops; prob];
oss = [oss; st];
ope = [ope; pe];
end

function [os, ors, ops, oss, ope] = collect(os, ors, ops, oss, ope, o, rt, pr, st, pe, weight, post, R)
for j = 1:size(o,1)
    if isempty(post)
        vr = o(j,:); vp = 1;
    else
        [vr, vp] = post(o(j,:));
    end
    for q = 1:size(vr,1)
        % POST variants follow a DEPARTURE, the active half of its
        % synchronization, and the generator reads an active event's branching
        % from its RATE only (solver_ctmc multiplies in the passive outprob, not
        % the active one), so the delay-off phase split VP goes into the rate.
        % In outprob every phase got the full departure rate: a two-phase
        % delay-off law turned each departure into two. WEIGHT, the arrival's
        % pre-move split, stays a probability: an ARV is passive.
        [os, ors, ops, oss, ope] = addRow(os, ors, ops, oss, ope, vr(q,:), pick(rt, j) * vp(q), weight * pick(pr, j), ...
            pickRow(st, j, R), pickRow(pe, j, R));
    end
end
end

function [buf, srv, bufw] = splitRow(sn, ind, row)
% (buffer, server) parts of a station row [buf | srv | vars]
ist = sn.nodeToStation(ind);
V = sum(sn.nvars(ind,:));
sumK = sum(sn.phasessz(ist,:));
n = numel(row);
bufw = n - V - sumK;
buf = row(1:bufw);
srv = row(bufw+1:n-V);
end

% ------------------------------------------------------------ setup/delay-off
function blk = setupBlock(row, info)
% the block, just before the REPLY blocked-server counters (the row's tail)
b = setupBase(row, info);
blk = row(b+1:b+info.width);
end

function b = setupBase(row, info)
b = numel(row) - info.tail - info.width;
end

function h = setupHeld(sn, ind, row)
% servers held at IND by synchronous calls awaiting their REPLY: neither idle
% nor in the block, so an arrival cannot take one and a departure frees none
h = 0;
V = sum(sn.nvars(ind,:));
if V > 0
    [~, h] = State.replyBlocked(sn, ind, row(end-V+1:end));
end
end

function r = callingClass(sn, ind, class)
% the calling class whose held server a REPLY of CLASS releases at IND, or 0
r = 0;
if ~isfield(sn,'syncreply') || isempty(sn.syncreply) || ~isfield(sn,'replyblock') || isempty(sn.replyblock)
    return
end
for q = 1:sn.nclasses
    if sn.syncreply(q) + 1 == class && sn.replyblock(ind,q) > 0 % syncreply is 0-based
        r = q;
        return
    end
end
end

function [rows, w] = setupArrivalVariants(sn, ind, row, class, info)
% Pre-arrival moves of the block, to hand to the FCFS arrival. With an idle
% ACTIVE server, or nothing to wake, the row is unchanged. With none idle, a
% DELAYOFF server (uniformly among them) is made ACTIVE, so the arrival finds
% it free; with none in DELAYOFF, an OFF server starts the arriving class's
% setup in a phase drawn from its initial vector.
rows = row; w = 1;
if callingClass(sn, ind, class) > 0
    return % a REPLY brings back the server its call held: it wakes nobody
end
blk = setupBlock(row, info);
base = setupBase(row, info);
[~, srv] = splitRow(sn, ind, row);
active = info.c - sum(blk) - setupHeld(sn, ind, row);
if sum(srv) < active
    return
end
nd = 0;
for r = 1:sn.nclasses
    if ~isempty(info.delay{r})
        d = info.delay{r};
        nd = nd + sum(blk(d.off+1:d.off+numel(d.alpha)));
    end
end
if nd > 0
    rows = zeros(0, numel(row)); w = zeros(0,1);
    for r = 1:sn.nclasses
        if isempty(info.delay{r})
            continue
        end
        d = info.delay{r};
        for k = 1:numel(d.alpha)
            nk = blk(d.off+k);
            if nk > 0
                new = row;
                new(base+d.off+k) = new(base+d.off+k) - 1;
                rows(end+1,:) = new; %#ok<AGROW>
                w(end+1,1) = nk / nd; %#ok<AGROW>
            end
        end
    end
    return
end
if blk(1) > 0 && ~isempty(info.setup{class})
    su = info.setup{class};
    rows = zeros(0, numel(row)); w = zeros(0,1);
    for k = 1:numel(su.alpha)
        if su.alpha(k) > 0
            new = row;
            new(base+1) = new(base+1) - 1;
            new(base+su.off+k) = new(base+su.off+k) + 1;
            rows(end+1,:) = new; %#ok<AGROW>
            w(end+1,1) = su.alpha(k); %#ok<AGROW>
        end
    end
end
end

function [rows, w] = setupDepartureVariants(sn, ind, row, class, info)
% Post-departure moves: a server freed onto an empty buffer starts the
% departing class's delay-off.
rows = row; w = 1;
caller = callingClass(sn, ind, class);
if caller > 0
    % a REPLY leaving releases the server its call held, and that server
    % finished a job of the CALLING class, whose delay-off law it follows
    class = caller;
elseif isfield(sn,'replyblock') && ~isempty(sn.replyblock) && sn.replyblock(ind,class) > 0
    return % a synchronous call keeps its server: this departure frees none
end
[buf, srv] = splitRow(sn, ind, row);
if any(buf > 0) || isempty(info.delay{class})
    return
end
blk = setupBlock(row, info);
if sum(srv) >= info.c - sum(blk) - setupHeld(sn, ind, row)
    return % no idle ACTIVE server (the freed one took a waiting job, or is held)
end
d = info.delay{class};
base = setupBase(row, info);
rows = zeros(0, numel(row)); w = zeros(0,1);
for k = 1:numel(d.alpha)
    if d.alpha(k) > 0
        new = row;
        new(base+d.off+k) = new(base+d.off+k) + 1;
        rows(end+1,:) = new; %#ok<AGROW>
        w(end+1,1) = d.alpha(k); %#ok<AGROW>
    end
end
end

function [os, ors, ops, oss] = setupLocal(sn, ind, inspace, event, class, info)
% SETUP and DELAYOFF clock moves of class CLASS: phase moves at n*T(k,j);
% completions at n*t(k). A completed setup makes the server ACTIVE and hands
% it the head-of-line job (if any); an expired delay-off turns it OFF.
R = sn.nclasses;
os = []; ors = []; ops = []; oss = zeros(0,R);
if event == EventType.SETUP
    law = info.setup{class};
else
    law = info.delay{class};
end
if isempty(law)
    return
end
ist = sn.nodeToStation(ind);
K = sn.phasessz(ist,:);
Ks = sn.phaseshift(ist,:);
for i = 1:size(inspace,1)
    row = inspace(i,:);
    base = setupBase(row, info);
    nph = numel(law.alpha);
    for k = 1:nph
        nk = row(base+law.off+k);
        if nk <= 0
            continue
        end
        for j = 1:nph
            if j ~= k && law.T(k,j) > 0
                new = row;
                new(base+law.off+k) = new(base+law.off+k) - 1;
                new(base+law.off+j) = new(base+law.off+j) + 1;
                os = [os; new]; ors = [ors; nk*law.T(k,j)]; ops = [ops; 1]; oss = [oss; zeros(1,R)]; %#ok<AGROW>
            end
        end
        if law.t(k) > 0
            new = row;
            new(base+law.off+k) = new(base+law.off+k) - 1;
            if event == EventType.SETUP
                % the server that finished its setup takes the head-of-line job
                [buf, ~, bufw] = splitRow(sn, ind, new);
                if bufw <= 0 || ~any(buf > 0)
                    os = [os; new]; ors = [ors; nk*law.t(k)]; ops = [ops; 1]; oss = [oss; zeros(1,R)]; %#ok<AGROW>
                else
                    cls = buf(end);
                    pie_c = sn.pie{ist}{cls};
                    for kk = 1:K(cls)
                        if kk > numel(pie_c) || pie_c(kk) <= 0
                            continue
                        end
                        nw = new;
                        nw(1:bufw) = [0, buf(1:end-1)];
                        nw(bufw+Ks(cls)+kk) = nw(bufw+Ks(cls)+kk) + 1;
                        st = zeros(1,R); st(cls) = 1;
                        % a local (active) event: the entry-phase split goes into the rate
                        os = [os; nw]; ors = [ors; nk*law.t(k)*pie_c(kk)]; ops = [ops; 1]; oss = [oss; st]; %#ok<AGROW>
                    end
                end
            else
                new(base+1) = new(base+1) + 1; % the delay-off expires: OFF
                os = [os; new]; ors = [ors; nk*law.t(k)]; ops = [ops; 1]; oss = [oss; zeros(1,R)]; %#ok<AGROW>
            end
        end
    end
end
end

% --------------------------------------------------------------- attempts
function o = orbitSize(sn, ind, row, info)
[~, nir, sir] = State.toMarginal(sn, ind, row);
o = round(nir(info.cls) - sir(info.cls));
end

function tf = serverFree(sn, ind, row, info)
[~, ~, sir] = State.toMarginal(sn, ind, row);
tf = sum(sir) < sn.nservers(info.ist);
end

function new = dropOrbitJob(sn, ind, row, info)
% Remove one orbiting job of the retrial class from the buffer (it is lost).
[buf, ~, bufw] = splitRow(sn, ind, row);
slot = find(buf == info.cls, 1, 'first');
new = row;
buf(slot) = [];
new(1:bufw) = [0, buf];
end

% ------------------------------------------------------------- parallelism
function b = busyServers(info, srv, K, Ks)
b = 0;
for r = 1:numel(K)
    b = b + info.par(r) * sum(srv(Ks(r)+1:Ks(r)+K(r)));
end
end

function [rows, probs, starts] = promoteFitting(sn, ind, row, info)
% Hand freed servers to the head-of-line jobs while the head fits; one row
% per entry-phase combination drawn, with its probability and START counts.
R = sn.nclasses;
ist = info.ist;
K = sn.phasessz(ist,:);
Ks = sn.phaseshift(ist,:);
rows = zeros(0, numel(row)); probs = zeros(0,1); starts = zeros(0,R);
stack = {row, 1, zeros(1,R)};
while ~isempty(stack)
    r_ = stack{1,1}; p = stack{1,2}; st = stack{1,3};
    stack(1,:) = [];
    [buf, srv, bufw] = splitRow(sn, ind, r_);
    h = 0;
    if bufw > 0 && any(buf > 0)
        h = buf(end);
    end
    held = 0;
    V = sum(sn.nvars(ind,:));
    if V > 0
        held = State.ctmcHeldServers(sn, ind, r_(end-V+1:end));
    end
    if h == 0 || busyServers(info, srv, K, Ks) + held + info.par(h) > info.c
        rows(end+1,:) = r_; probs(end+1,1) = p; starts(end+1,:) = st; %#ok<AGROW>
        continue
    end
    pie_h = sn.pie{ist}{h};
    for k = 1:K(h)
        if k > numel(pie_h) || pie_h(k) <= 0
            continue
        end
        new = r_;
        new(1:bufw) = [0, buf(1:end-1)];
        new(bufw+Ks(h)+k) = new(bufw+Ks(h)+k) + 1;
        st2 = st; st2(h) = st2(h) + 1;
        stack(end+1,:) = {new, p * pie_h(k), st2}; %#ok<AGROW>
    end
end
end
