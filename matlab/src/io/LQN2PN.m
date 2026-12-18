function [model, map] = LQN2PN(lqn, replication)
% LQN2PN Convert a LayeredNetwork into a Petri net (a generalised stochastic
% Petri net of Place and Transition nodes) that keeps every layer at once, so
% it can be solved without SolverLN's layer decomposition.
%
% [MODEL, MAP] = LQN2PN(LQN)
% [MODEL, MAP] = LQN2PN(LQN, REPLICATION)
%
% REPLICATION is 'auto' (default), 'materialize' or 'pool', as in LQN2QN.
%
% Construction:
%
% - Every request travels as a token. A reference task replica is a closed
%   class whose population is the task multiplicity, waiting in the place
%   <T>_think and leaving it through a timed, infinite-server transition with
%   the think-time law. An entry with an open arrival process is an open class
%   fed by a Source and absorbed by a Sink at the reply.
% - A finite thread pool (a non-reference task of finite multiplicity) is a
%   closed class of thread tokens held in <T>_free. An immediate mode <E>_acq
%   takes one together with the request and parks it in <T>_busy; the reply
%   returns it.
% - An FCFS or SIRO processor is a closed class of processor tokens in
%   <P>_free. An immediate <A>_get mode takes one and the timed,
%   infinite-server <A>_run mode, with the host-demand law, returns it. A PS
%   processor has no tokens: its run modes are infinite-server with the
%   marking-dependent rate g = min(1, c/n), n the jobs at the processor. A
%   phase-type demand (alpha, S) on a PS processor is expanded into one place
%   <A>_ph<k> per phase, entered by alpha through <A>_start and left through
%   exponential modes <A>_run<k> with rates S(k,j) and the exit rates, all
%   scaled by g, which is exact PS with phase-type service. Under FCFS, SIRO
%   and INF the run mode carries the demand law itself, of any family. An
%   infinite-server processor is the timed run mode alone.
% - An activity is its host demand, then its think time (thread kept,
%   processor released), then its call stages. Sequence and OR precedences are
%   place merges and weighted immediate modes, an AND-fork is one immediate
%   mode putting a token on every branch, an AND-join one immediate mode
%   taking one token from every branch.
% - A synchronous call moves the caller's token into the callee, whose
%   subgraph is copied per call site as in LQN2QN, so that the reply returns
%   the token to the right continuation. Its mean is unrolled into floor(m)
%   stages plus one Bernoulli stage.
% - An asynchronous call mints a token of a class of its own (population 0)
%   that walks the callee copy and is destroyed at its reply, while the caller
%   goes on: a true concurrent send.
% - Forwarding hands the request, with its continuation, to the target entry
%   and releases the forwarder's thread.
% - Phase 2: at the reply the request returns to the caller and the task's
%   thread token itself walks the phase-2 activities back to <T>_free; a task
%   without a thread pool mints a token for it instead.
% - Replication is materialised (one set of places and classes per replica,
%   with the fan-out block rule of LQN2QN) or pooled (r times the tokens).
%
% Unlike LQN2QN, a synchronous caller always releases its processor during
% the call, as lqns and lqsim do.
%
% Documented semantics: a contended thread pool or FCFS processor serves the
% waiting requests in random order, which is exact where one call path queues
% there; tokens are uncoloured within a class, so an AND-join in a task with
% several threads may pair branches of different requests.
%
% Refused by name (LINE:unsupported:*): cache tasks, setup and function
% tasks, an AND-join quorum below its branch count, scheduling other than
% FCFS, SIRO, PS and INF (reference tasks aside), admission constraints, load
% and class dependence, server pools, and a host demand on a PS processor
% that is not a renewal phase-type law (PSNonPhaseType: MAP, ME, RAP, Det,
% Uniform, Gamma, ...).
%
% MAP names, per LQN element, the places and classes to read results from:
%   map.processors  struct array (name, sched, mult, busy, run), where busy is
%                   {place, class} for FCFS/SIRO and run the {place, class}
%                   rows of the run places for PS/INF
%   map.tasks       struct array (name, mult, free, busy, think)
%   map.entries     struct array (name, cells), cells an N-by-2 cell of
%                   {place, class} whose Tput sums to the entry throughput
%   map.activities  struct array (name, cells), as for entries
%
% Example:
%   [pn, map] = LQN2PN(lqn);
%   o = SolverCTMC.defaultOptions; o.config.state_space_gen = 'reachable';
%   SolverCTMC(pn, o).getAvgTable()
%
% Python twin: python/line_solver/io/lqn2pn.py; the two must stay in step.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2 || isempty(replication)
    replication = 'auto';
end
if ~any(strcmp(replication, {'auto', 'materialize', 'pool'}))
    line_error('LINE:input:Option', mfilename, 'replication must be ''auto'', ''materialize'' or ''pool''.');
end

MAXCALLSTAGES = 20;
MAXREPLINSTANCES = 128;
FineTol = GlobalConstants.FineTol;
% Renewal phase-type laws a PS processor expands into one place per phase.
PSPhaseTypes = {'Exp', 'Erlang', 'HyperExp', 'PH', 'APH', 'Coxian', 'Cox2'};

lsn = lqn.getStruct();
names = lsn.names;
nht = lsn.nhosts + lsn.ntasks;

%% Refusals
for zt = 1:lsn.ntasks
    ztidx = lsn.tshift + zt;
    if ztidx <= length(lsn.iscache) && full(lsn.iscache(ztidx))
        unsupported('CacheTask', sprintf('cache task %s has no Petri net image.', names{ztidx}));
    end
    zhasSetup = isfield(lsn, 'hassetup') && ztidx <= numel(lsn.hassetup) && full(lsn.hassetup(ztidx)) ~= 0;
    if zhasSetup || (zt <= numel(lqn.tasks) && isa(lqn.tasks{zt}, 'SetupTask'))
        unsupported('SetupTask', sprintf('setup or function task %s is not represented.', names{ztidx}));
    end
end
if anyNonEmpty(lsn, 'lincon')
    unsupported('AdmissionConstraint', 'admission constraints are not represented.');
end
if anyNonEmpty(lsn, 'lldscaling') || anyNonEmpty(lsn, 'cdscaling') || anyNonEmpty(lsn, 'jdscaling')
    unsupported('LoadDependence', 'load, class or joint dependence is not represented.');
end
if anyNonEmpty(lsn, 'pools')
    unsupported('ServerPools', 'heterogeneous server pools are not represented.');
end
for zh = 1:lsn.nhosts
    zs = lsn.sched(zh);
    if ~any(zs == [SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.PS, SchedStrategy.INF])
        unsupported('SchedStrategy', sprintf('processor %s has scheduling %s; only FCFS, SIRO, PS and INF are represented.', ...
            names{zh}, SchedStrategy.toText(zs)));
    end
end
for zt = 1:lsn.ntasks
    ztidx = lsn.tshift + zt;
    zs = lsn.sched(ztidx);
    if ~any(zs == [SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.PS, SchedStrategy.INF, SchedStrategy.REF])
        unsupported('SchedStrategy', sprintf('task %s has scheduling %s; only FCFS, SIRO, PS, INF and REF are represented.', ...
            names{ztidx}, SchedStrategy.toText(zs)));
    end
end
if isfield(lsn, 'actquorum') && ~isempty(lsn.actquorum)
    for zj = lsn.ashift+1:lsn.ashift+lsn.nacts
        if zj > length(lsn.actquorum)
            continue;
        end
        zq = full(lsn.actquorum(zj));
        znb = countAndJoinBranches(zj);
        if zq >= 1 && zq < znb
            unsupported('AndJoinQuorum', sprintf('AND-join %s has quorum %d of %d branches.', names{zj}, zq, znb));
        end
    end
end

refTaskIndices = find(lsn.isref(:))';
openEntries = [];
if isfield(lsn, 'arrival') && ~isempty(lsn.arrival)
    for ze = lsn.eshift+1:lsn.eshift+lsn.nentries
        if ze <= length(lsn.arrival) && isa(lsn.arrival{ze}, 'Distribution') && ...
                isfinite(lsn.arrival{ze}.getMean()) && lsn.arrival{ze}.getMean() > FineTol
            openEntries(end+1) = ze; %#ok<AGROW>
        end
    end
end
if isempty(refTaskIndices) && isempty(openEntries)
    line_error('LINE:input:Model', mfilename, 'the LQN has no reference task and no open arrival.');
end

%% Replication
replRaw = ones(nht, 1);
if isfield(lsn, 'repl') && ~isempty(lsn.repl)
    zraw = full(lsn.repl(:));
    for zi = 1:min(numel(zraw), nht)
        replRaw(zi) = max(1, zraw(zi));
    end
end
replicated = find(replRaw > 1)';
materialize = false;
if ~isempty(replicated)
    materialize = strcmp(replication, 'materialize') || ...
        (strcmp(replication, 'auto') && replInstantiations() <= MAXREPLINSTANCES);
    if ~materialize
        line_warning(mfilename, ['replication of %s is pooled: its replicas become r times the tokens ' ...
            'of one processor, thread pool or reference population.'], names{replicated(1)});
    end
end

%% Net records
usedNames = containers.Map('KeyType', 'char', 'ValueType', 'double');
usedClassNames = containers.Map('KeyType', 'char', 'ValueType', 'double');
pName = {};
pPinned = false(1, 0);
uf = zeros(1, 0);
cName = {};
cKind = {};
cPop = zeros(1, 0);
cRef = zeros(1, 0);
cArr = {};
tName = {};
tModes = {};
markRows = zeros(0, 3);
emptyMode = struct('name', {}, 'ins', {}, 'outs', {}, 'dist', {}, 'weight', {}, 'inh', {}, 'ps', {});

cpu = containers.Map('KeyType', 'char', 'ValueType', 'any');
thr = containers.Map('KeyType', 'char', 'ValueType', 'any');
thrOrder = {};
ph2cls = containers.Map('KeyType', 'char', 'ValueType', 'double');
psPos = containers.Map('KeyType', 'char', 'ValueType', 'any');
psModes = containers.Map('KeyType', 'char', 'ValueType', 'any');
psOrder = {};
runPos = containers.Map('KeyType', 'char', 'ValueType', 'any');
actMapKeys = {};
actMapCells = {};
entryMapKeys = {};
entryMapCells = {};
entryStack = zeros(0, 2);
ctx = {};

%% Reference tasks and open arrivals
thinkPlaces = zeros(0, 3); % [tidx rep place]
for zrefTidx = refTaskIndices
    for zrep = 0:nrep(zrefTidx)-1
        ztname = suffixed(names{zrefTidx}, zrep);
        ztp = newPlace([ztname '_think'], true);
        zpop = lsn.mult(zrefTidx) * poolFactor(zrefTidx);
        zcls = newClass(ztname, 'closed', zpop, ztp, []);
        markRows(end+1, :) = [ztp, zcls, zpop]; %#ok<AGROW>
        thinkPlaces(end+1, :) = [zrefTidx, zrep, ztp]; %#ok<AGROW>
        zreqs = [];
        for zeidx = lsn.entriesof{zrefTidx}
            zr = expandEntry(zeidx, zrep, zcls, ztp);
            if zr > 0
                zreqs(end+1) = zr; %#ok<AGROW>
            end
        end
        if isempty(zreqs)
            continue;
        end
        zdist = distOrEmpty(cellAt(lsn, 'think', zrefTidx));
        zpost = ztp;
        if ~isempty(zdist)
            zpost = newPlace([ztname '_ready'], false);
            ztt = newTransition([ztname '_thinking']);
            addMode(ztt, [ztp, zcls, 1], [zpost, zcls, 1], zdist, 1, zeros(0, 3), '');
        end
        if numel(zreqs) == 1
            alias(zpost, zreqs(1));
        else
            ztc = newTransition([ztname '_entry']);
            for zr = zreqs
                addMode(ztc, [zpost, zcls, 1], [zr, zcls, 1], [], 1, zeros(0, 3), '');
            end
        end
    end
end

openSrc = zeros(0, 2);
for zeidx = openEntries
    for zrep = 0:nrep(lsn.parent(zeidx))-1
        zcls = newClass(suffixed([names{zeidx} '_arrival'], zrep), 'open', 0, 0, lsn.arrival{zeidx});
        zr = expandEntry(zeidx, zrep, zcls, 0);
        if zr == 0
            line_warning(mfilename, 'open arrival entry %s has no bound activity; ignored.', names{zeidx});
            continue;
        end
        cRef(zcls) = zr;
        openSrc(end+1, :) = [zcls, zr]; %#ok<AGROW>
    end
end

% PS run modes read the jobs at every run place of their processor through
% never-binding inhibitor arcs, so the rate function sees them in all codebases.
% 1e9, not MaxInt: the JAR's Matrix.set(int) reads Integer.MAX_VALUE as
% +Inf, so a MaxInt threshold is "no arc" there and the net reloaded from
% JSON loses its reads.
zbig = 1e9;
for zti = 1:numel(tName)
    zmd = tModes{zti};
    for zk = 1:numel(zmd)
        if ~isempty(zmd(zk).ps)
            zpos = psPos(zmd(zk).ps);
            zown = [findp(zmd(zk).ins(1, 1)), zmd(zk).ins(1, 2)];
            zinh = zeros(0, 3);
            for zq = 1:size(zpos, 1)
                if ~(findp(zpos(zq, 1)) == zown(1) && zpos(zq, 2) == zown(2))
                    zinh(end+1, :) = [zpos(zq, 1), zpos(zq, 2), zbig]; %#ok<AGROW>
                end
            end
            zmd(zk).inh = zinh;
        end
    end
    tModes{zti} = zmd;
end

%% Emission
model = Network(sprintf('%s-PN', lqn.getName()));
usedPlaces = false(1, numel(pName));
needsSink = false;
for zti = 1:numel(tName)
    zmd = tModes{zti};
    for zk = 1:numel(zmd)
        zrows = [zmd(zk).ins; zmd(zk).outs; zmd(zk).inh];
        for zq = 1:size(zrows, 1)
            if zrows(zq, 1) > 0
                usedPlaces(findp(zrows(zq, 1))) = true;
            end
        end
        if any(zmd(zk).outs(:, 1) == 0)
            needsSink = true;
        end
    end
end
for zc = 1:numel(cName)
    if cRef(zc) > 0
        usedPlaces(findp(cRef(zc))) = true;
    end
end
for zq = 1:size(markRows, 1)
    usedPlaces(findp(markRows(zq, 1))) = true;
end
source = [];
sink = [];
if ~isempty(openSrc)
    source = Source(model, 'Source');
end
if needsSink || ~isempty(openSrc)
    sink = Sink(model, 'Sink');
end
pnode = cell(1, numel(pName));
for zp = find(usedPlaces)
    pnode{zp} = Place(model, pName{zp});
end
tnode = cell(1, numel(tName));
for zti = 1:numel(tName)
    if ~isempty(tModes{zti})
        tnode{zti} = Transition(model, tName{zti});
    end
end
cobj = cell(1, numel(cName));
for zc = 1:numel(cName)
    if strcmp(cKind{zc}, 'open')
        cobj{zc} = OpenClass(model, cName{zc}, 0);
        source.setArrival(cobj{zc}, cArr{zc});
    else
        cobj{zc} = ClosedClass(model, cName{zc}, cPop(zc), nodeOf(cRef(zc)), 0);
    end
end

R = model.initRoutingMatrix();
modeIdx = cell(1, numel(tName));
for zti = 1:numel(tName)
    zmd = tModes{zti};
    if isempty(zmd)
        continue;
    end
    ztr = tnode{zti};
    modeIdx{zti} = cell(1, numel(zmd));
    for zk = 1:numel(zmd)
        zm = ztr.addMode(zmd(zk).name);
        if isempty(zmd(zk).dist)
            ztr.setTimingStrategy(zm, TimingStrategy.IMMEDIATE);
            ztr.setFiringWeights(zm, zmd(zk).weight);
        else
            ztr.setDistribution(zm, zmd(zk).dist);
            ztr.setNumberOfServers(zm, Inf);
        end
        for zq = 1:size(zmd(zk).ins, 1)
            zrow = zmd(zk).ins(zq, :);
            ztr.setEnablingConditions(zm, cobj{zrow(2)}, nodeOf(zrow(1)), zrow(3));
            R{zrow(2), zrow(2)}(nodeOf(zrow(1)), ztr) = 1;
        end
        for zq = 1:size(zmd(zk).outs, 1)
            zrow = zmd(zk).outs(zq, :);
            ztr.setFiringOutcome(zm, cobj{zrow(2)}, nodeOf(zrow(1)), zrow(3));
            R{zrow(2), zrow(2)}(ztr, nodeOf(zrow(1))) = 1;
        end
        for zq = 1:size(zmd(zk).inh, 1)
            zrow = zmd(zk).inh(zq, :);
            ztr.setInhibitingConditions(zm, cobj{zrow(2)}, nodeOf(zrow(1)), zrow(3));
        end
        modeIdx{zti}{zk} = zm;
    end
end
for zq = 1:size(openSrc, 1)
    R{openSrc(zq, 1), openSrc(zq, 1)}(source, nodeOf(openSrc(zq, 2))) = 1;
end
model.link(R);

% Rate functions read node and class indices, fixed once the net is linked.
znnodes = model.getNumberOfNodes();
znclasses = model.getNumberOfClasses();
for zi = 1:numel(psOrder)
    zhk = psOrder{zi};
    if cpu.isKey(zhk)
        continue;
    end
    zh = sscanf(zhk, '%d_%d');
    zcap = lsn.mult(zh(1)) * poolFactor(zh(1));
    zpos = psPos(zhk);
    zcellsIdx = zeros(size(zpos, 1), 1);
    for zq = 1:size(zpos, 1)
        zcellsIdx(zq) = sub2ind([znnodes, znclasses], model.getNodeIndex(nodeOf(zpos(zq, 1))), cobj{zpos(zq, 2)}.index);
    end
    zcellsIdx = unique(zcellsIdx);
    zg = @(mk) psRate(mk, zcellsIdx, zcap);
    ztlist = psModes(zhk);
    for zq = 1:numel(ztlist)
        zti = ztlist(zq);
        for zk = 1:numel(modeIdx{zti})
            tnode{zti}.setFiringRateDependence(modeIdx{zti}{zk}, zg);
        end
    end
end

znK = numel(cobj);
for zp = find(usedPlaces)
    zst = zeros(1, znK);
    for zq = 1:size(markRows, 1)
        if findp(markRows(zq, 1)) == zp
            zst(markRows(zq, 2)) = zst(markRows(zq, 2)) + markRows(zq, 3);
        end
    end
    pnode{zp}.setState(zst);
end

if nargout < 2
    return;
end

%% Result map
procs = struct('name', {}, 'sched', {}, 'mult', {}, 'busy', {}, 'run', {});
for zh = 1:lsn.nhosts
    for zm = 0:nrep(zh)-1
        zhk = sprintf('%d_%d', zh, zm);
        if cpu.isKey(zhk)
            zr = cpu(zhk);
            procs(end+1) = struct('name', suffixed(names{zh}, zm), 'sched', SchedStrategy.toText(lsn.sched(zh)), ...
                'mult', zr.mult, 'busy', {{nodeOf(zr.busy).getName(), cobj{zr.cls}.getName()}}, 'run', {cell(0, 2)}); %#ok<AGROW>
        elseif runPos.isKey(zhk)
            zmm = lsn.mult(zh) * poolFactor(zh);
            procs(end+1) = struct('name', suffixed(names{zh}, zm), 'sched', SchedStrategy.toText(lsn.sched(zh)), ...
                'mult', zmm, 'busy', {cell(0, 2)}, 'run', {cellsOf(runPos(zhk))}); %#ok<AGROW>
        end
    end
end
tasks = struct('name', {}, 'mult', {}, 'free', {}, 'busy', {}, 'think', {});
for zi = 1:numel(thrOrder)
    zr = thr(thrOrder{zi});
    tasks(end+1) = struct('name', zr.name, 'mult', zr.mult, ...
        'free', {{nodeOf(zr.free).getName(), cobj{zr.cls}.getName()}}, ...
        'busy', {{nodeOf(zr.busy).getName(), cobj{zr.cls}.getName()}}, 'think', {cell(0, 2)}); %#ok<AGROW>
end
for zq = 1:size(thinkPlaces, 1)
    zt = thinkPlaces(zq, 1);
    znm = suffixed(names{zt}, thinkPlaces(zq, 2));
    tasks(end+1) = struct('name', znm, 'mult', lsn.mult(zt) * poolFactor(zt), 'free', {cell(0, 2)}, ...
        'busy', {cell(0, 2)}, 'think', {{nodeOf(thinkPlaces(zq, 3)).getName(), znm}}); %#ok<AGROW>
end
map = struct();
map.processors = procs;
map.tasks = tasks;
map.entries = struct('name', entryMapKeys, 'cells', cellfun(@cellsOf, entryMapCells, 'UniformOutput', false));
map.activities = struct('name', actMapKeys, 'cells', cellfun(@cellsOf, actMapCells, 'UniformOutput', false));

%% ------------------------------------------------------------------ helpers

    function unsupported(kind, msg)
        line_error(['LINE:unsupported:' kind], mfilename, '%s', ['LQN2PN: ' msg]);
    end

    function tf = anyNonEmpty(s, fld)
        tf = false;
        if ~isfield(s, fld) || isempty(s.(fld))
            return;
        end
        v = s.(fld);
        if iscell(v)
            tf = any(~cellfun(@isempty, v(:)));
        else
            tf = any(v(:) ~= 0);
        end
    end

    function v = cellAt(s, fld, idx)
        v = [];
        if isfield(s, fld) && iscell(s.(fld)) && idx <= numel(s.(fld))
            v = s.(fld){idx};
        end
    end

    function d = distOrEmpty(x)
        d = [];
        if isa(x, 'Distribution')
            if ~isa(x, 'Immediate') && x.getMean() > FineTol
                d = x;
            end
        elseif isnumeric(x) && isscalar(x) && x > FineTol
            d = Exp.fitMean(x);
        end
    end

    function d = demandOf(aidx)
        d = distOrEmpty(cellAt(lsn, 'hostdem', aidx));
    end

    function m = callMean(cidx)
        m = 1.0;
        if isfield(lsn, 'callproc') && cidx <= numel(lsn.callproc) && isa(lsn.callproc{cidx}, 'Distribution')
            m = lsn.callproc{cidx}.getMean();
        end
    end

    function st = callStages(aidx)
        % Rows [target prob isasync], floor(m) certain stages and one Bernoulli.
        st = zeros(0, 3);
        if aidx > numel(lsn.callsof)
            return;
        end
        for cidx = lsn.callsof{aidx}
            ctype = full(lsn.calltype(cidx));
            if ctype ~= CallType.SYNC && ctype ~= CallType.ASYNC
                continue;
            end
            m = callMean(cidx);
            nfull = floor(m + FineTol);
            frac = m - nfull;
            if nfull > MAXCALLSTAGES
                line_warning(mfilename, 'call multiplicity %g truncated to %d stages.', m, MAXCALLSTAGES);
                nfull = MAXCALLSTAGES;
                frac = 0;
            end
            target = lsn.callpair(cidx, 2);
            isasync = double(ctype == CallType.ASYNC);
            st = [st; repmat([target, 1, isasync], nfull, 1)]; %#ok<AGROW>
            if frac > FineTol
                st(end+1, :) = [target, frac, isasync]; %#ok<AGROW>
            end
        end
    end

    function fwd = forwardingOf(eidx)
        fwd = zeros(0, 2);
        if ~isfield(lsn, 'calltype') || isempty(lsn.calltype)
            return;
        end
        for cidx = 1:lsn.ncalls
            if full(lsn.calltype(cidx)) ~= CallType.FWD || lsn.callpair(cidx, 1) ~= eidx
                continue;
            end
            p = min(max(callMean(cidx), 0), 1);
            if p > FineTol
                fwd(end+1, :) = [lsn.callpair(cidx, 2), p]; %#ok<AGROW>
            end
        end
    end

    function tf = isAndFork(succ)
        tf = numel(succ) >= 2 && isfield(lsn, 'actposttype') && ~isempty(lsn.actposttype) && ...
            all(arrayfun(@(s) s <= numel(lsn.actposttype) && ...
            full(lsn.actposttype(s)) == ActivityPrecedenceType.POST_AND, succ));
    end

    function tf = isAndJoinPre(aidx)
        tf = isfield(lsn, 'actpretype') && ~isempty(lsn.actpretype) && aidx <= numel(lsn.actpretype) && ...
            full(lsn.actpretype(aidx)) == ActivityPrecedenceType.PRE_AND;
    end

    function nb_ = countAndJoinBranches(joinAidx)
        % Branch tails feeding an AND-join, i.e. its PRE_AND predecessors.
        nb_ = 0;
        for p_ = find(lsn.graph(:, joinAidx) ~= 0)'
            if p_ ~= joinAidx && isAndJoinPre(p_)
                nb_ = nb_ + 1;
            end
        end
    end

    function f = fanOutOf(aTidx, bTidx, rb)
        f = 1;
        if rb <= 1
            return;
        end
        f = 0;
        if isfield(lsn, 'fanout') && ~isempty(lsn.fanout) && ...
                aTidx <= size(lsn.fanout, 1) && bTidx <= size(lsn.fanout, 2)
            f = full(lsn.fanout(aTidx, bTidx));
        end
        if f <= 0
            ra = replRaw(aTidx);
            if rb > ra
                f = max(1, floor(rb / ra));
            else
                f = 1;
            end
        end
        f = min(max(1, f), rb);
    end

    function n = replInstantiations()
        memo = containers.Map('KeyType', 'double', 'ValueType', 'double');
        roots = refTaskIndices;
        for e2 = openEntries
            roots(end+1) = lsn.parent(e2); %#ok<AGROW>
        end
        roots = unique(roots);
        n = 0;
        for t2 = roots
            n = n + replRaw(t2) * taskCost(t2, []);
        end
        function c = taskCost(tidx2, stack)
            if any(stack == tidx2)
                c = 1;
                return;
            end
            if memo.isKey(tidx2)
                c = memo(tidx2);
                return;
            end
            deeper = [stack, tidx2];
            c = 1;
            for e3 = lsn.entriesof{tidx2}
                targets = [];
                for a3 = lsn.actsof{e3}
                    if a3 > numel(lsn.callsof)
                        continue;
                    end
                    for c3 = lsn.callsof{a3}
                        ct = full(lsn.calltype(c3));
                        if ct == CallType.SYNC || ct == CallType.ASYNC
                            targets(end+1) = lsn.callpair(c3, 2); %#ok<AGROW>
                        end
                    end
                end
                fw = forwardingOf(e3);
                targets = [targets, fw(:, 1)']; %#ok<AGROW>
                for te = targets
                    b = lsn.parent(te);
                    c = c + fanOutOf(tidx2, b, replRaw(b)) * taskCost(b, deeper);
                end
            end
            memo(tidx2) = c;
        end
    end

    function r = nrep(idx)
        if materialize
            r = replRaw(idx);
        else
            r = 1;
        end
    end

    function r = poolFactor(idx)
        if materialize
            r = 1;
        else
            r = replRaw(idx);
        end
    end

    function reps = targetReplicas(aTidx, aRep, bTidx)
        rb = nrep(bTidx);
        if rb <= 1
            reps = 0;
            return;
        end
        f = fanOutOf(aTidx, bTidx, rb);
        reps = mod(aRep * f + (0:f-1), rb);
    end

    function hk = hostKey(tidx, trep)
        h_ = lsn.parent(tidx);
        hk = sprintf('%d_%d', h_, mod(trep, nrep(h_)));
    end

    function s = suffixed(name, rep)
        if rep == 0
            s = name;
        else
            s = sprintf('%s_r%d', name, rep + 1);
        end
    end

    function s = uniqueName(base, isClass)
        if isClass
            store = usedClassNames;
        else
            store = usedNames;
        end
        if store.isKey(base)
            n_ = store(base) + 1;
        else
            n_ = 1;
        end
        store(base) = n_; %#ok<NASGU>
        if n_ == 1
            s = base;
        else
            s = sprintf('%s_d%d', base, n_);
        end
    end

    function p = newPlace(base, pinned)
        pName{end+1} = uniqueName(base, false);
        pPinned(end+1) = pinned;
        uf(end+1) = numel(uf) + 1;
        p = numel(uf);
    end

    function r = findp(p)
        r = p;
        while uf(r) ~= r
            uf(r) = uf(uf(r));
            r = uf(r);
        end
    end

    function alias(a, b)
        % The two places are one position: keep the pinned (named resource)
        % one, else the one created first.
        ra = findp(a);
        rb = findp(b);
        if ra == rb
            return;
        end
        if pPinned(ra) && pPinned(rb)
            line_error('LINE:internal:Invariant', mfilename, 'LQN2PN: two resource places merged (%s, %s).', pName{ra}, pName{rb});
        end
        if pPinned(ra) || (~pPinned(rb) && ra < rb)
            uf(rb) = ra;
        else
            uf(ra) = rb;
        end
    end

    function c = newClass(base, kind, pop, ref, arrival)
        cName{end+1} = uniqueName(base, true);
        cKind{end+1} = kind;
        cPop(end+1) = pop;
        cRef(end+1) = ref;
        cArr{end+1} = arrival;
        c = numel(cName);
    end

    function ti = newTransition(base)
        tName{end+1} = uniqueName(base, false);
        tModes{end+1} = emptyMode;
        ti = numel(tName);
    end

    function addMode(ti, ins, outs, dist, weight, inh, ps)
        % An empty dist is an immediate mode; a timed mode is infinite-server.
        md = tModes{ti};
        if isempty(md)
            nm = tName{ti};
        else
            nm = sprintf('%s_%d', tName{ti}, numel(md) + 1);
        end
        md(end+1) = struct('name', nm, 'ins', ins, 'outs', outs, 'dist', dist, ...
            'weight', weight, 'inh', inh, 'ps', ps);
        tModes{ti} = md;
    end

    function choice(tbase, src, tok, opts)
        % Token tok at place src takes one of opts, each {weight, outs}. A
        % single certain option without side outputs is a place merge.
        keep = cellfun(@(o) o{1} > FineTol, opts);
        opts = opts(keep);
        if isempty(opts)
            return;
        end
        if numel(opts) == 1 && size(opts{1}{2}, 1) == 1 && opts{1}{2}(1, 2) == tok && opts{1}{2}(1, 1) > 0
            alias(src, opts{1}{2}(1, 1));
            return;
        end
        ti = newTransition(tbase);
        for o = 1:numel(opts)
            addMode(ti, [src, tok, 1], opts{o}{2}, [], opts{o}{1}, zeros(0, 3), '');
        end
    end

    function r = cpuOf(hk)
        if ~cpu.isKey(hk)
            hm = sscanf(hk, '%d_%d');
            c_ = lsn.mult(hm(1)) * poolFactor(hm(1));
            free = newPlace(suffixed([names{hm(1)} '_free'], hm(2)), true);
            busy = newPlace(suffixed([names{hm(1)} '_busy'], hm(2)), true);
            cls_ = newClass(suffixed([names{hm(1)} '_cpu'], hm(2)), 'closed', c_, free, []);
            markRows(end+1, :) = [free, cls_, c_];
            cpu(hk) = struct('cls', cls_, 'free', free, 'busy', busy, 'mult', c_);
        end
        r = cpu(hk);
    end

    function tf = hasPool(tidx)
        tf = ~lsn.isref(tidx) && isfinite(lsn.mult(tidx)) && lsn.mult(tidx) < 1e9 && ...
            lsn.sched(tidx) ~= SchedStrategy.INF;
    end

    function r = thrOf(tidx, trep)
        tk = sprintf('%d_%d', tidx, trep);
        if ~thr.isKey(tk)
            c_ = lsn.mult(tidx) * poolFactor(tidx);
            free = newPlace(suffixed([names{tidx} '_free'], trep), true);
            busy = newPlace(suffixed([names{tidx} '_busy'], trep), true);
            cls_ = newClass(suffixed([names{tidx} '_thread'], trep), 'closed', c_, free, []);
            markRows(end+1, :) = [free, cls_, c_];
            thr(tk) = struct('name', suffixed(names{tidx}, trep), 'cls', cls_, 'free', free, 'busy', busy, 'mult', c_);
            thrOrder{end+1} = tk;
        end
        r = thr(tk);
    end

    function c = ph2Of(tidx, trep, refPlace)
        tk = sprintf('%d_%d', tidx, trep);
        if ~ph2cls.isKey(tk)
            ph2cls(tk) = newClass(suffixed([names{tidx} '_ph2'], trep), 'closed', 0, refPlace, []);
        end
        c = ph2cls(tk);
    end

    function demandSeg(aidx, tidx, trep, tok, cur, nxt, dist)
        hk = hostKey(tidx, trep);
        h_ = lsn.parent(tidx);
        s_ = lsn.sched(h_);
        aname = suffixed(names{aidx}, trep);
        if ~isfinite(lsn.mult(h_)) || lsn.mult(h_) >= 1e9 || s_ == SchedStrategy.INF
            ti = newTransition([aname '_run']);
            addMode(ti, [cur, tok, 1], [nxt, tok, 1], dist, 1, zeros(0, 3), '');
            appendPos(runPos, hk, [cur, tok]);
        elseif s_ == SchedStrategy.PS
            if ~any(strcmp(class(dist), PSPhaseTypes))
                unsupported('PSNonPhaseType', sprintf(['activity %s has a %s host demand on PS processor %s; only ' ...
                    'phase-type demands (%s) have an exact image in the net, fit one first (e.g. ' ...
                    'APH.fitMeanAndSCV).'], names{aidx}, class(dist), names{h_}, strjoin(PSPhaseTypes, ', ')));
            end
            alpha = full(dist.getInitProb());
            alpha = alpha(:)';
            S = full(dist.getSubgenerator());
            if ~psPos.isKey(hk)
                psOrder{end+1} = hk;
                psPos(hk) = zeros(0, 2);
                psModes(hk) = zeros(1, 0);
            end
            if numel(alpha) == 1
                % One phase: the run mode itself, scaled by min(1, c/n).
                if ~strcmp(class(dist), 'Exp')
                    dist = Exp(-S(1, 1));
                end
                ti = newTransition([aname '_run']);
                addMode(ti, [cur, tok, 1], [nxt, tok, 1], dist, 1, zeros(0, 3), hk);
                appendPos(psPos, hk, [cur, tok]);
                appendPos(psModes, hk, ti);
                appendPos(runPos, hk, [cur, tok]);
                return;
            end
            % Phase-type demand (alpha, S): one place per phase, entered by
            % alpha through immediate modes, and one exponential mode per phase
            % move and per exit, each scaled by min(1, c/n) with n counted over
            % every phase place of the processor. Each job's phase then advances
            % at rate S(j,k)*min(1,c/n), which is the PS queue with phase-type
            % service.
            K = numel(alpha);
            ph = zeros(1, K);
            for k = 1:K
                ph(k) = newPlace(sprintf('%s_ph%d', aname, k), false);
            end
            ext = -sum(S, 2);
            opts = cell(1, K);
            for k = 1:K
                opts{k} = {alpha(k), [ph(k), tok, 1]};
            end
            a0 = 1 - sum(alpha);
            if a0 > FineTol
                opts{end+1} = {a0, [nxt, tok, 1]};
            end
            choice([aname '_start'], cur, tok, opts);
            for j = 1:K
                ti = newTransition(sprintf('%s_run%d', aname, j));
                for k = 1:K
                    if k ~= j && S(j, k) > FineTol
                        addMode(ti, [ph(j), tok, 1], [ph(k), tok, 1], Exp(S(j, k)), 1, zeros(0, 3), hk);
                    end
                end
                if ext(j) > FineTol
                    addMode(ti, [ph(j), tok, 1], [nxt, tok, 1], Exp(ext(j)), 1, zeros(0, 3), hk);
                end
                appendPos(psModes, hk, ti);
            end
            for k = 1:K
                appendPos(psPos, hk, [ph(k), tok]);
                appendPos(runPos, hk, [ph(k), tok]);
            end
        else
            r = cpuOf(hk);
            srv = newPlace([aname '_srv'], false);
            tg = newTransition([aname '_get']);
            addMode(tg, [cur, tok, 1; r.free, r.cls, 1], [srv, tok, 1; r.busy, r.cls, 1], [], 1, zeros(0, 3), '');
            tr_ = newTransition([aname '_run']);
            addMode(tr_, [srv, tok, 1; r.busy, r.cls, 1], [nxt, tok, 1; r.free, r.cls, 1], dist, 1, zeros(0, 3), '');
        end
    end

    function appendPos(mp, key, row)
        if mp.isKey(key)
            mp(key) = [mp(key); row];
        else
            mp(key) = row;
        end
    end

    function addCell(isEntry, key, row)
        if isEntry
            i2 = find(strcmp(entryMapKeys, key), 1);
            if isempty(i2)
                entryMapKeys{end+1} = key;
                entryMapCells{end+1} = row;
            else
                entryMapCells{i2} = [entryMapCells{i2}; row];
            end
        else
            i2 = find(strcmp(actMapKeys, key), 1);
            if isempty(i2)
                actMapKeys{end+1} = key;
                actMapCells{end+1} = row;
            else
                actMapCells{i2} = [actMapCells{i2}; row];
            end
        end
    end

    function req = expandEntry(eidx, trep, tok, ret)
        % Copy of the subgraph of entry eidx (replica trep of its task) walked
        % by token class tok, which goes to ret at the reply: a place (> 0),
        % the sink (0), or nowhere (-1, the token is destroyed). Returns the
        % request place, or 0 if the entry is not expandable.
        req = 0;
        if ~isempty(entryStack) && any(entryStack(:, 1) == eidx & entryStack(:, 2) == trep)
            line_warning(mfilename, 'recursive call cycle at entry %s truncated.', names{eidx});
            return;
        end
        localActs = lsn.actsof{eidx};
        bound = 0;
        for a_ = localActs
            if full(lsn.graph(eidx, a_)) ~= 0
                bound = a_;
                break;
            end
        end
        if bound == 0
            return;
        end
        entryStack(end+1, :) = [eidx, trep];
        tidx = lsn.parent(eidx);
        ename = suffixed(names{eidx}, trep);
        req = newPlace([ename '_req'], false);
        if trep == 0
            addCell(true, names{eidx}, [req, tok]);
        else
            addCell(true, ename, [req, tok]);
        end
        pool = [];
        if hasPool(tidx)
            pool = thrOf(tidx, trep);
        end
        C = struct('eidx', eidx, 'trep', trep, 'tok', tok, 'ret', ret, 'tidx', tidx, ...
            'pool', pool, 'localActs', localActs, ...
            'visited', containers.Map('KeyType', 'char', 'ValueType', 'double'), ...
            'joins', containers.Map('KeyType', 'double', 'ValueType', 'any'), ...
            'joinOrder', zeros(1, 0), 'forkStack', zeros(1, 0), ...
            'fwdDone', false, 'fwdOpts', zeros(0, 2));
        ctx{end+1} = C;
        start = walk(bound, 1, -1);
        if ~isempty(pool)
            ti = newTransition([ename '_acq']);
            addMode(ti, [req, tok, 1; pool.free, pool.cls, 1], [start, tok, 1; pool.busy, pool.cls, 1], ...
                [], 1, zeros(0, 3), '');
        else
            alias(req, start);
        end
        ctx(end) = [];
        entryStack(end, :) = [];
    end

    function tf = repliesHere(aidx)
        C = ctx{end};
        tf = false;
        if ~isfield(lsn, 'replygraph') || isempty(lsn.replygraph)
            return;
        end
        a = aidx - lsn.ashift;
        e = C.eidx - lsn.eshift;
        if a < 1 || a > size(lsn.replygraph, 1) || e < 1 || e > size(lsn.replygraph, 2)
            return;
        end
        tf = full(lsn.replygraph(a, e)) ~= 0;
    end

    function t = tokOf(phase, refPlace)
        C = ctx{end};
        if phase == 1
            t = C.tok;
        elseif ~isempty(C.pool)
            t = C.pool.cls;
        else
            t = ph2Of(C.tidx, C.trep, refPlace);
        end
    end

    function outs = retOuts()
        C = ctx{end};
        if C.ret < 0
            outs = zeros(0, 3);
        else
            outs = [C.ret, C.tok, 1];
        end
    end

    function opts = forwards()
        % Forwarding targets as rows [request place, weight], built once per
        % entry copy.
        if ctx{end}.fwdDone
            opts = ctx{end}.fwdOpts;
            return;
        end
        C = ctx{end};
        opts = zeros(0, 2);
        fw = forwardingOf(C.eidx);
        for f_ = 1:size(fw, 1)
            reps = targetReplicas(C.tidx, C.trep, lsn.parent(fw(f_, 1)));
            for m_ = reps
                r2 = expandEntry(fw(f_, 1), m_, C.tok, C.ret);
                if r2 > 0
                    opts(end+1, :) = [r2, fw(f_, 2) / numel(reps)]; %#ok<AGROW>
                end
            end
        end
        ctx{end}.fwdDone = true;
        ctx{end}.fwdOpts = opts;
    end

    function emitReply(aname, x, d2)
        % Reply of the token at x. d2 is the phase-2 place, or 0.
        C = ctx{end};
        ins = [x, C.tok, 1];
        tail = zeros(0, 3);
        if ~isempty(C.pool)
            ins(end+1, :) = [C.pool.busy, C.pool.cls, 1];
            if d2 > 0
                tail = [d2, C.pool.cls, 1];
            else
                tail = [C.pool.free, C.pool.cls, 1];
            end
        elseif d2 > 0
            tail = [d2, ph2Of(C.tidx, C.trep, d2), 1];
        end
        fw = forwards();
        pf = sum(fw(:, 2));
        own = {{max(0, 1 - pf), [retOuts(); tail]}};
        for f_ = 1:size(fw, 1)
            own{end+1} = {fw(f_, 2), [fw(f_, 1), C.tok, 1; tail]}; %#ok<AGROW>
        end
        own = own(cellfun(@(o) o{1} > FineTol, own));
        if numel(own) == 1 && size(ins, 1) == 1 && C.ret > 0 && isempty(tail)
            alias(x, C.ret);
            return;
        end
        ti = newTransition([aname '_reply']);
        for o = 1:numel(own)
            addMode(ti, ins, own{o}{2}, [], own{o}{1}, zeros(0, 3), '');
        end
    end

    function emitEnd(aname, x, phaseTok)
        C = ctx{end};
        if ~isempty(C.pool)
            alias(x, C.pool.free);
        else
            ti = newTransition([aname '_end']);
            addMode(ti, [x, phaseTok, 1], zeros(0, 3), [], 1, zeros(0, 3), '');
        end
    end

    function body(aidx, t, cur, out)
        C = ctx{end};
        aname = suffixed(names{aidx}, C.trep);
        segKind = {};
        segArg = {};
        d = demandOf(aidx);
        if ~isempty(d)
            segKind{end+1} = 'demand';
            segArg{end+1} = d;
        end
        th = distOrEmpty(cellAt(lsn, 'actthink', aidx));
        if ~isempty(th)
            segKind{end+1} = 'think';
            segArg{end+1} = th;
        end
        st = callStages(aidx);
        for k_ = 1:size(st, 1)
            segKind{end+1} = 'call'; %#ok<AGROW>
            segArg{end+1} = [k_, st(k_, :)]; %#ok<AGROW>
        end
        if isempty(segKind)
            alias(cur, out);
            return;
        end
        for i2 = 1:numel(segKind)
            if i2 == numel(segKind)
                nxt = out;
            else
                nxt = newPlace(sprintf('%s_s%d', aname, i2), false);
            end
            switch segKind{i2}
                case 'demand'
                    demandSeg(aidx, C.tidx, C.trep, t, cur, nxt, segArg{i2});
                case 'think'
                    ti = newTransition([aname '_think']);
                    addMode(ti, [cur, t, 1], [nxt, t, 1], segArg{i2}, 1, zeros(0, 3), '');
                otherwise
                    arg = segArg{i2};
                    k_ = arg(1);
                    target = arg(2);
                    prob = arg(3);
                    isasync = arg(4) ~= 0;
                    reps = targetReplicas(C.tidx, C.trep, lsn.parent(target));
                    opts = {};
                    for m_ = reps
                        if isasync
                            acls = newClass(sprintf('%s_async%d', aname, k_), 'closed', 0, 0, []);
                            r2 = expandEntry(target, m_, acls, -1);
                            if r2 == 0
                                cRef(acls) = nxt;
                                continue;
                            end
                            cRef(acls) = r2;
                            opts{end+1} = {prob / numel(reps), [nxt, t, 1; r2, acls, 1]}; %#ok<AGROW>
                        else
                            r2 = expandEntry(target, m_, t, nxt);
                            if r2 == 0
                                continue;
                            end
                            opts{end+1} = {prob / numel(reps), [r2, t, 1]}; %#ok<AGROW>
                        end
                    end
                    if isempty(opts)
                        alias(cur, nxt);
                    else
                        pin = 1 - sum(cellfun(@(o) o{1}, opts));
                        if pin > FineTol
                            opts{end+1} = {pin, [nxt, t, 1]}; %#ok<AGROW>
                        end
                        choice(sprintf('%s_call%d', aname, k_), cur, t, opts);
                    end
            end
            cur = nxt;
        end
    end

    function inP = walk(aidx, phase, refPlace)
        C = ctx{end};
        key = sprintf('%d_%d', aidx, phase);
        if C.visited.isKey(key)
            inP = C.visited(key);
            return;
        end
        aname = suffixed(names{aidx}, C.trep);
        inP = newPlace(aname, false);
        C.visited(key) = inP;
        if refPlace <= 0
            refPlace = inP;
        end
        t = tokOf(phase, refPlace);
        if C.trep == 0
            addCell(false, names{aidx}, [inP, t]);
        else
            addCell(false, aname, [inP, t]);
        end
        out = newPlace([aname '_out'], false);
        body(aidx, t, inP, out);
        succ = C.localActs(arrayfun(@(s) full(lsn.graph(aidx, s)) ~= 0, C.localActs));
        if phase == 1 && (repliesHere(aidx) || isempty(succ))
            if ~isempty(ctx{end}.forkStack) && isempty(succ)
                unsupported('Structure', sprintf('activity %s ends an AND-fork branch without an AND-join.', names{aidx}));
            end
            if ~isempty(succ)
                d2 = newPlace([aname '_ph2'], false);
                emitReply(aname, out, d2);
                dispatch(aidx, succ, d2, 2);
            else
                emitReply(aname, out, 0);
            end
            return;
        end
        if isempty(succ)
            if ~isempty(ctx{end}.forkStack)
                unsupported('Structure', sprintf('activity %s ends an AND-fork branch without an AND-join.', names{aidx}));
            end
            emitEnd(aname, out, t);
            return;
        end
        dispatch(aidx, succ, out, phase);
    end

    function dispatch(aidx, succ, d, phase)
        C = ctx{end};
        aname = suffixed(names{aidx}, C.trep);
        t = tokOf(phase, d);
        if isAndJoinPre(aidx)
            j = succ(1);
            if isempty(ctx{end}.forkStack)
                line_warning(mfilename, 'AND-join at %s has no enclosing AND-fork; branches are serialised.', names{j});
                alias(d, walk(j, phase, -1));
                return;
            end
            owner = ctx{end}.forkStack(end);
            if ~C.joins.isKey(j)
                rec = struct('owner', owner, 'inA', zeros(1, 0), 'inP', zeros(1, 0), ...
                    'inC', zeros(1, 0), 'inPh', zeros(1, 0), 'done', false);
                ctx{end}.joinOrder(end+1) = j;
            else
                rec = C.joins(j);
                if rec.owner ~= owner
                    unsupported('Structure', sprintf('AND-join at %s merges branches of different AND-forks.', names{j}));
                end
            end
            if ~any(rec.inA == aidx)
                rec.inA(end+1) = aidx;
                rec.inP(end+1) = newPlace(sprintf('%s_join%d', suffixed(names{j}, C.trep), numel(rec.inA)), false);
                rec.inC(end+1) = t;
                rec.inPh(end+1) = phase;
            end
            C.joins(j) = rec;
            alias(d, rec.inP(rec.inA == aidx));
            return;
        end
        if isAndFork(succ)
            ctx{end}.forkStack(end+1) = aidx;
            outs = zeros(numel(succ), 3);
            for q = 1:numel(succ)
                outs(q, :) = [walk(succ(q), phase, d), t, 1];
            end
            ctx{end}.forkStack(end) = [];
            ti = newTransition([aname '_fork']);
            addMode(ti, [d, t, 1], outs, [], 1, zeros(0, 3), '');
            for j = ctx{end}.joinOrder
                rec = C.joins(j);
                if rec.owner == aidx && ~rec.done
                    finishJoin(j);
                end
            end
            return;
        end
        w = arrayfun(@(s) full(lsn.graph(aidx, s)), succ);
        opts = succ(w > 0);
        w = w(w > 0);
        if numel(opts) == 1
            alias(d, walk(opts(1), phase, d));
            return;
        end
        ti = newTransition([aname '_or']);
        for q = 1:numel(opts)
            addMode(ti, [d, t, 1], [walk(opts(q), phase, d), t, 1], [], w(q), zeros(0, 3), '');
        end
    end

    function finishJoin(j)
        C = ctx{end};
        rec = C.joins(j);
        rec.done = true;
        C.joins(j) = rec;
        nb = countAndJoinBranches(j);
        if numel(rec.inA) ~= nb
            unsupported('Structure', sprintf('AND-join at %s is reached by %d of its %d branches.', ...
                names{j}, numel(rec.inA), nb));
        end
        ins = [rec.inP(:), rec.inC(:), ones(numel(rec.inP), 1)];
        if sum(rec.inPh == 2) > 1
            unsupported('Structure', sprintf('more than one branch of the AND-fork closed at %s replies.', names{j}));
        end
        if any(rec.inPh == 2)
            phase = 2;
        else
            phase = 1;
        end
        ref = rec.inP(find(rec.inPh == phase, 1));
        inJ = walk(j, phase, ref);
        ti = newTransition(sprintf('%s_join', suffixed(names{j}, C.trep)));
        addMode(ti, ins, [inJ, tokOf(phase, ref), 1], [], 1, zeros(0, 3), '');
    end

    function n = nodeOf(p)
        if p == 0
            n = sink;
        else
            n = pnode{findp(p)};
        end
    end

    function c = cellsOf(rows)
        c = cell(0, 2);
        for q = 1:size(rows, 1)
            item = {nodeOf(rows(q, 1)).getName(), cobj{rows(q, 2)}.getName()};
            dup = false;
            for z = 1:size(c, 1)
                if strcmp(c{z, 1}, item{1}) && strcmp(c{z, 2}, item{2})
                    dup = true;
                    break;
                end
            end
            if ~dup
                c(end+1, :) = item; %#ok<AGROW>
            end
        end
    end
end

function g = psRate(mk, cellsIdx, cap)
% Processor-sharing slowdown of one job when n jobs share cap servers.
n = sum(mk(cellsIdx));
if n <= cap
    g = 1;
else
    g = cap / n;
end
end
