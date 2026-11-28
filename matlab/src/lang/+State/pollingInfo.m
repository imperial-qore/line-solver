function pinfo = pollingInfo(sn, ind)
% PINFO = POLLINGINFO(SN, IND)
%
% Derived description of the polling controller at the station of node IND.
% Returns [] when the node is not a polling station.
%
% The polling controller is stored in the trailing local-variable block of the
% station state, whose width is sn.nvars(ind,2*R+1). The block holds, in order,
% the columns [pos, swk, ctr]; each is materialized only when the discipline
% actually needs it (see the widths below), so that a polling station never
% carries state that its dynamics cannot distinguish.
%
%   pos  index of the buffer the server is currently at (serving) or heading to
%        (switching). It is materialized only when at least one switchover is
%        non-immediate: while a job is in service pos always equals the class of
%        that job, and while the station is empty and every switchover is
%        immediate the server position is unobservable (see PARKED below).
%   swk  0 when the server sits at pos, otherwise the phase of the switchover
%        PH into buffer pos. Materialized only when some switchover is
%        non-immediate.
%   ctr  the visit budget, materialized for every discipline except EXHAUSTIVE:
%          GATED        jobs of class pos admitted at the polling instant that
%                       have not completed yet (the job in service counts as
%                       one of them), so the visit ends when ctr reaches 0;
%          KLIMITED     services still permitted in this visit, the one in
%                       progress included;
%          GLIMITED     as GATED, but at most K of the jobs present at the
%                       polling instant are admitted (G-limited);
%          DECREMENTING the target class-pos population: the visit ends once
%                       the population has dropped to ctr, i.e. one below the
%                       level found at the polling instant (semi-exhaustive).
%
% Three further columns extend the block, again only when the feature that
% needs them is set (Queue.setPollingTable/setPollingOrder/setPollingTimer):
%
%   src  load-dependent order only: the buffer whose switchover law the server
%        is walking (the switchover is charged on the buffer LEFT, while pos
%        holds the buffer the server is heading to). Materialized only when
%        the timed legs do not all share one law.
%   tht  visit timer: 0 when no timer runs (or, while serving, once a
%        non-preemptive timer has expired and the visit ends at the next
%        completion), otherwise the phase of the holding timer (LOCAL) or of
%        the residual rotation time that bounds the visit (GLOBAL).
%   trt  GLOBAL timer only, one column per polled class: the phase of the
%        token rotation timer TRT_r, 0 once it has expired (token late).
%
% With a polling table (Haverkort section 9.1.2) the server walks the table
% positions 1..M cyclically, pinfo.ring(p) being the class served at
% position p, and pos holds the table POSITION. In the cyclic order ring is
% 1..R, so position and class coincide and the state is the classical one.
% pos is materialized in table mode also when the table repeats a class, since
% the class in service then no longer determines the position.
%
% The full controller vector handled by State.pollingGetFull/pollingSetFull
% and State.pollingBlocks is [pos, swk, ctr, src, tht, trt_1..trt_R], of width
% 5+R; State.pollingProject keeps the materialized columns.
%
% The three tangible controller configurations are therefore
%   SERVING(p)   swk=0, one class-p job in the service facility;
%   SWITCHING(p) swk>0, service facility empty;
%   PARKED       swk=0, service facility empty, station empty. Reachable only
%                when every switchover is immediate, in which case a server that
%                completes a full lap without finding work would otherwise cycle
%                in zero time forever. pos is then unobservable and canonical.
%
% Immediate() switchovers are NOT represented as states: Immediate.getProcess
% returns an exponential of rate GlobalConstants.Immediate, and taking that
% literally would put a ~1e8 rate in the generator (stiff, and a spurious state
% per buffer). They are instead folded into the enclosing transition by
% State.pollingNext, which walks the cyclic order until a tangible state.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

pinfo = [];
if ~sn.isstation(ind)
    return
end
ist = sn.nodeToStation(ind);
if sn.sched(ist) ~= SchedStrategy.POLLING
    return
end

% The description is a pure function of the model, but it is read once per
% state per synchronization when the generator is built, so it is memoized on
% nodeparam by refreshLocalVars rather than rebuilt (map_pie and all) per call.
if ~isempty(sn.nodeparam{ind}) && iscell(sn.nodeparam{ind}) ...
        && ~isempty(sn.nodeparam{ind}{1}) && isfield(sn.nodeparam{ind}{1},'pollinfo')
    pinfo = sn.nodeparam{ind}{1}.pollinfo;
    return
end

R = sn.nclasses;
pinfo.ptype = PollingType.EXHAUSTIVE;
pinfo.pk = 1;
pinfo.hasSw = false(1,R);
pinfo.Ksw = zeros(1,R);
pinfo.swD0 = cell(1,R);
pinfo.swD1 = cell(1,R);
pinfo.swpie = cell(1,R);
pinfo.nonPH = false(1,R);

% Buffers the server actually visits. A class disabled at this station can
% never hold a job, and State.afterEvent short-circuits every event carrying
% it (K(class)==0), so it cannot be given a switchover to walk through: such a
% buffer is dropped from the cyclic order rather than polled forever.
pinfo.polled = true(1,R);
for r=1:R
    if isempty(sn.proc{ist}{r}) || any(any(isnan(sn.proc{ist}{r}{1})))
        pinfo.polled(r) = false;
    end
end
if ~any(pinfo.polled)
    line_error(mfilename, sprintf('Polling station %d has no class with an enabled service.', ist));
end

np = sn.nodeparam{ind};
pinfo.order = PollingOrder.CYCLIC;
pinfo.thrClass = 0;
pinfo.thrL = Inf;
pinfo.tmode = PollingTimer.NONE;
pinfo.tpreempt = false;
tabl = [];
tabsw = {};
tabswid = [];
for r=1:R
    if isempty(np) || length(np) < r || isempty(np{r})
        continue
    end
    if isfield(np{r},'pollingType') && ~isempty(np{r}.pollingType)
        % setPollingType writes the same discipline into every class buffer
        pinfo.ptype = PollingType.toId(np{r}.pollingType);
        if isfield(np{r},'pollingPar') && ~isempty(np{r}.pollingPar)
            pinfo.pk = round(np{r}.pollingPar(1));
        end
    end
    if isfield(np{r},'pollingTable') && ~isempty(np{r}.pollingTable)
        tabl = np{r}.pollingTable;
        tabsw = np{r}.pollingTableSw;
        tabswid = np{r}.pollingTableSwProcId;
    end
    if isfield(np{r},'pollingOrder') && ~isempty(np{r}.pollingOrder)
        pinfo.order = PollingOrder.toId(np{r}.pollingOrder);
        if pinfo.order == PollingOrder.THRESHOLD
            pinfo.thrClass = np{r}.pollingOrderPar(1);
            pinfo.thrL = np{r}.pollingOrderPar(2);
        end
    end
    if isfield(np{r},'pollingTimerScope') && ~isempty(np{r}.pollingTimerScope)
        pinfo.tmode = PollingTimer.toId(np{r}.pollingTimerScope);
        pinfo.tpreempt = logical(np{r}.pollingTimerPreempt);
    end
end
pinfo.table = ~isempty(tabl);
pinfo.ld = pinfo.order ~= PollingOrder.CYCLIC;
polledlist = find(pinfo.polled);
if pinfo.table && pinfo.ld
    line_error('LINE:input:Model', mfilename, 'A polling table cannot be combined with a load-dependent polling order.');
end
if pinfo.table
    if any(~pinfo.polled(tabl))
        line_error('LINE:input:Model', mfilename, sprintf('The polling table of station %d lists a class that is not served there.', ist));
    end
    if any(~ismember(polledlist, tabl))
        line_error('LINE:input:Model', mfilename, sprintf('The polling table of station %d must list every class served there at least once.', ist));
    end
    pinfo.ring = tabl(:)';
else
    pinfo.ring = 1:R;
end
pinfo.M = numel(pinfo.ring);
pinfo.repeats = pinfo.table && numel(unique(pinfo.ring)) < pinfo.M;
if pinfo.order == PollingOrder.THRESHOLD && (pinfo.thrClass < 1 || pinfo.thrClass > R || ~pinfo.polled(pinfo.thrClass))
    line_error('LINE:input:Model', mfilename, sprintf('The THRESHOLD polling order of station %d names a class that is not served there.', ist));
end

% Switchover legs. In the cyclic order and with a table the legs are indexed by
% the DESTINATION position (the leg into p is the leg out of its predecessor),
% which is what lets the SWITCHING(p) state name its law by pos alone. Under a
% load-dependent order the destination is chosen at run time, so the legs are
% indexed by the SOURCE buffer instead and the law in use is src.
L = pinfo.M;
if pinfo.ld
    L = R;
end
pinfo.hasSw = false(1,L);
pinfo.Ksw = zeros(1,L);
pinfo.swD0 = cell(1,L);
pinfo.swD1 = cell(1,L);
pinfo.swpie = cell(1,L);
pinfo.nonPH = false(1,L);
for l=1:L
    if pinfo.ld
        if ~pinfo.polled(l)
            continue
        end
        [proc, procid] = classLeg(np, l);
    elseif pinfo.table
        pr = mod(l-2, pinfo.M) + 1; % the position the server leaves
        if numel(tabswid) >= pr && ~isnan(tabswid(pr))
            proc = tabsw{pr};
            procid = tabswid(pr);
        else
            [proc, procid] = classLeg(np, pinfo.ring(pr));
        end
    else
        % see _kb/04-networkstruct.md (refreshGlobalSync/refreshSync) for rationale
        if ~pinfo.polled(l)
            continue
        end
        jj = find(polledlist == l);
        prevq = polledlist(mod(jj-2, length(polledlist)) + 1);
        [proc, procid] = classLeg(np, prevq);
    end
    % Queue.setSwitchover refuses the pairwise (from,to) form at a polling
    % queue, so the per-buffer vector is the only layout reaching here.
    if isempty(procid) || procid(1) == ProcessType.IMMEDIATE
        continue % zero-time switchover: folded, never a state
    end
    if ~ProcessType.isMarkovian(procid(1))
        % proc of a non-Markovian law is the Erlang fit convertToMAP leaves,
        % not the law: walking it would silently solve another model. The leg
        % still occupies the SWITCHING mode, so it is sized as one placeholder
        % phase, which keeps the model buildable for the solvers that read the
        % law itself (MVA's station-time formulas, LDES, JMT). A state-space
        % walker refuses it through State.pollingRequirePH before reading
        % swD0/swD1.
        pinfo.hasSw(l) = true;
        pinfo.Ksw(l) = 1;
        pinfo.swpie{l} = 1;
        pinfo.nonPH(l) = true;
        continue
    end
    pinfo.hasSw(l) = true;
    pinfo.Ksw(l) = length(proc{1});
    pinfo.swD0{l} = proc{1};
    pinfo.swD1{l} = proc{2};
    pinfo.swpie{l} = map_pie(proc);
end

% Visit timers, one law per polled class.
pinfo.tK = zeros(1,R);
pinfo.tD0 = cell(1,R);
pinfo.tD1 = cell(1,R);
pinfo.tpie = cell(1,R);
pinfo.tNonPH = false(1,R);
if pinfo.tmode ~= PollingTimer.NONE
    for r = polledlist
        if isempty(np) || length(np) < r || isempty(np{r}) || ~isfield(np{r},'pollingTimer') || isempty(np{r}.pollingTimer)
            line_error('LINE:input:Model', mfilename, sprintf('Polling station %d declares a visit timer without a law for class %d.', ist, r));
        end
        if ~ProcessType.isMarkovian(np{r}.pollingTimerProcId(1))
            pinfo.tK(r) = 1;
            pinfo.tpie{r} = 1;
            pinfo.tNonPH(r) = true;
            continue
        end
        tproc = np{r}.pollingTimer;
        pinfo.tK(r) = length(tproc{1});
        pinfo.tD0{r} = tproc{1};
        pinfo.tD1{r} = tproc{2};
        pinfo.tpie{r} = map_pie(tproc);
    end
    if pinfo.tmode == PollingTimer.GLOBAL
        if pinfo.ld
            line_error('LINE:input:Model', mfilename, 'A GLOBAL (timed-token) polling timer needs a fixed visit order; it cannot be combined with a load-dependent polling order.');
        end
        if ~any(pinfo.hasSw)
            line_error('LINE:input:Model', mfilename, ['A GLOBAL (timed-token) polling timer needs at least one timed switchover: ' ...
                'with zero walk times the token would rotate in zero time.']);
        end
    end
end

% Class whose SWITCH event drives the controller clocks: the switchover legs
% into that class, its visit timer and its rotation timer.
pinfo.swclass = false(1,R);
for r = polledlist
    if pinfo.ld
        pinfo.swclass(r) = any(pinfo.hasSw);
    else
        pinfo.swclass(r) = any(pinfo.hasSw(pinfo.ring == r));
    end
    if pinfo.tmode ~= PollingTimer.NONE
        pinfo.swclass(r) = true;
    end
end

% Position held while serving a class when pos is not materialized, and the
% canonical position of an unobservable park.
pinfo.posOf = zeros(1,R);
for r = polledlist
    pinfo.posOf(r) = find(pinfo.ring == r, 1, 'first');
end
pinfo.canonPos = pinfo.posOf(polledlist(1));

% Law of a load-dependent switchover when src is not materialized.
pinfo.srcDefault = 0;
timedsrc = find(pinfo.hasSw);
distinctLaws = 0;
if pinfo.ld && ~isempty(timedsrc)
    pinfo.srcDefault = timedsrc(1);
    distinctLaws = 1;
    for l = timedsrc(2:end)
        if pinfo.nonPH(l) || pinfo.nonPH(timedsrc(1)) || ~isequal(pinfo.swD0{l}, pinfo.swD0{timedsrc(1)}) ...
                || ~isequal(pinfo.swD1{l}, pinfo.swD1{timedsrc(1)})
            distinctLaws = 2;
            break
        end
    end
end
pinfo.ext = pinfo.table || pinfo.ld || pinfo.tmode ~= PollingTimer.NONE;

% Column widths. pos and swk exist only to encode SWITCHING(p); with no
% non-immediate switchover the server is either serving (pos = class in
% service) or parked (pos unobservable), so neither column carries
% information. ctr exists for every discipline that bounds a visit. A table
% that repeats a class needs pos even then; a load-dependent order needs it
% to remember where a timed server waits.
pinfo.wpos = double(any(pinfo.hasSw) || pinfo.repeats);
pinfo.wswk = double(any(pinfo.hasSw));
pinfo.wctr = double(pinfo.ptype ~= PollingType.EXHAUSTIVE);
pinfo.wsrc = double(distinctLaws > 1);
pinfo.wtht = double(pinfo.tmode ~= PollingTimer.NONE);
pinfo.wtrt = double(pinfo.tmode == PollingTimer.GLOBAL & pinfo.polled);
pinfo.width = pinfo.wpos + pinfo.wswk + pinfo.wctr + pinfo.wsrc + pinfo.wtht + sum(pinfo.wtrt);
pinfo.keep = logical([pinfo.wpos, pinfo.wswk, pinfo.wctr, pinfo.wsrc, pinfo.wtht, pinfo.wtrt]);

% Offset of the polling block inside space_var. The block is the 2*R+1 column
% of nvars, hence it trails the per-class Markov-modulation slots (1..R) and
% the routing slots (R+1..2*R).
pinfo.off = sum(sn.nvars(ind,1:2*R));

% Column indices inside space_var, 0 when the column is not materialized.
pinfo.ipos = 0;
pinfo.iswk = 0;
pinfo.ictr = 0;
pinfo.isrc = 0;
pinfo.itht = 0;
pinfo.itrt = zeros(1,R);
c = pinfo.off;
if pinfo.wpos, c = c + 1; pinfo.ipos = c; end
if pinfo.wswk, c = c + 1; pinfo.iswk = c; end
if pinfo.wctr, c = c + 1; pinfo.ictr = c; end
if pinfo.wsrc, c = c + 1; pinfo.isrc = c; end
if pinfo.wtht, c = c + 1; pinfo.itht = c; end
for r=1:R
    if pinfo.wtrt(r), c = c + 1; pinfo.itrt(r) = c; end
end
end

function [proc, procid] = classLeg(np, c)
% Switchover declared with setSwitchover for the buffer of class c, i.e. the
% leg the server pays when it LEAVES that buffer. Empty when none is declared.
proc = [];
procid = [];
if isempty(np) || length(np) < c || isempty(np{c}) ...
        || ~isfield(np{c},'switchoverTime') || isempty(np{c}.switchoverTime)
    return
end
proc = np{c}.switchoverTime;
procid = np{c}.switchoverProcId;
end
