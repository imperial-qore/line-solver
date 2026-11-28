%{
 % @brief Focused layered performance model by aggregation (FSPT).
 %
 % @details
 % Reduces a LayeredNetwork to a focused model (FM) that keeps a set of
 % preserved tasks and hosts unchanged and replaces every other task by one
 % aggregate task per dependency group, following Islam, Petriu and Woodside,
 % "Focused Layered Performance Modelling by Aggregation", ACM TOMPECS 7(2-4),
 % 2022 (FSPT).
 %
 % The original model (OM) is solved once with SolverLN to obtain the
 % saturations S = U/m of every task and host. The preserved set PR = PT u PH
 % is then chosen by one of three strategies:
 %   'sat'    (SATr) the reference tasks plus every task or host with
 %            S > Smax/r;
 %   'acc'    (ACCx) the reference tasks plus the i most saturated resources,
 %            with i increased until the user throughput error is below x;
 %   'manual' the reference tasks, the most saturated resource and the names
 %            listed in options.preserve.
 % A preserved task preserves its host and a preserved host preserves all of
 % its tasks. Tasks that use features FSPT does not aggregate are always
 % preserved: priority scheduling, AND forks or joins, second phases,
 % asynchronous calls (caller and callee), forwarding (both ends), open
 % arrivals, replication or fan-in/fan-out, setup/delay-off times and
 % activity think times. Hosts with priority scheduling or replication are
 % always preserved.
 %
 % Each non-preserved task T has the dependency set Pi(T) of preserved tasks
 % that call it directly or transitively. Tasks with equal Pi(T) form a group
 % g that becomes one aggregate task with one entry and one activity:
 %   D_A   = sum of the work of g per invocation of the aggregate   (eq. 7)
 %   m_A   = sum of the task multiplicities, m_H(A) = sum of host
 %           multiplicities (Inf if any member is Inf)              (eq. 8)
 %   s_H(A)= sum_h s_h m_h / m_H(A)                                 (eq. 9)
 %   y_A,E = calls from g to E per invocation of the aggregate      (eq. 10)
 %   y_E,A = sum of the calls from E to the entries of g            (eq. 11)
 % Calls between members of g are absorbed. The invocation rate of the
 % aggregate is the rate of calls entering g from outside, so the total
 % demand of g per user response is the one of the OM. A host shared by
 % several groups is split into one shadow host per group with speed
 % s_H (1 - sum of the saturations of H by the other groups)    (eq. 15)
 % and when that capacity is not positive the host is preserved instead.
 % The speed of the aggregate host is folded into the aggregate demand, so
 % aggregate processors have unit speed. Tasks that no preserved task
 % depends on carry no traffic and are removed.
 %
 % @par Syntax:
 % @code
 % [fm, info] = lqn_focus(model)
 % [fm, info] = lqn_focus(model, 'strategy','sat', 'r',3.3)
 % [fm, info] = lqn_focus(model, 'strategy','acc', 'x',0.02)
 % [fm, info] = lqn_focus(model, 'strategy','manual', 'preserve',{'T2','P3'})
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>model<td>LayeredNetwork original model (OM)
 % <tr><td>strategy<td>'sat' (default), 'acc' or 'manual'
 % <tr><td>r<td>SAT saturation ratio threshold (default 3.3)
 % <tr><td>x<td>ACC relative throughput error target (default 0.02)
 % <tr><td>preserve<td>cell of task or host names forced into the focus
 % <tr><td>solver<td>handle @(m) returning a solver for a LayeredNetwork
 %          (default @(m) SolverLN(m,'verbose',false))
 % <tr><td>validate<td>solve the FM and report errors (default true; always
 %          true for 'acc')
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>fm<td>LayeredNetwork focused model
 % <tr><td>info<td>struct with the preserved set, saturations, Smax, SR and
 %          trusted range, dependency groups, name maps from the OM to the
 %          FM, size fractions FT and F, errors and the OM/FM metrics of the
 %          retained elements
 % </table>
%}
function [fm, info] = lqn_focus(model, varargin)
if ~isa(model,'LayeredNetwork')
    line_error(mfilename,'lqn_focus requires a LayeredNetwork model.');
end
opt = focus_options(varargin{:});
inv = focus_inventory(model);
om = focus_solve(model, opt.solver, inv);
sat = focus_saturation(inv, om);

% names forced by the analyst
userT = false(1,inv.nT); userH = false(1,inv.nH);
for i=1:numel(opt.preserve)
    nm = char(opt.preserve{i});
    ti = find(strcmp(inv.tName, nm)); hi = find(strcmp(inv.hName, nm));
    if isempty(ti) && isempty(hi)
        line_error(mfilename,sprintf('Element "%s" in options.preserve is neither a task nor a host of the model.', nm));
    end
    userT(ti) = true; userH(hi) = true;
end

% candidate resources sorted by decreasing saturation: [type idx S], type 1=task 2=host
cand = [ones(inv.nT,1), (1:inv.nT)', sat.ST(:); 2*ones(inv.nH,1), (1:inv.nH)', sat.SH(:)];
cand = cand(cand(:,3) > 0, :);
[~, ord] = sort(cand(:,3), 'descend');
cand = cand(ord,:);
Smax = 0; if ~isempty(cand), Smax = cand(1,3); end

baseT = inv.forcedT | userT; baseH = inv.forcedH | userH;
history = zeros(0,4);
switch opt.strategy
    case 'sat'
        selT = baseT; selH = baseH;
        if Smax > 0
            sel = cand(cand(:,3) > Smax/opt.r, :);
            selT(sel(sel(:,1)==1,2)) = true; selH(sel(sel(:,1)==2,2)) = true;
        end
        [fm, info] = focus_build(model, inv, om, sat, selT, selH, opt, opt.validate);
    case 'manual'
        selT = baseT; selH = baseH;
        if ~isempty(cand)
            if cand(1,1)==1, selT(cand(1,2)) = true; else, selH(cand(1,2)) = true; end
        end
        [fm, info] = focus_build(model, inv, om, sat, selT, selH, opt, opt.validate);
    case 'acc'
        lastKey = '';
        fm = []; info = [];
        nc = size(cand,1);
        for i=1:max(1,nc)
            selT = baseT; selH = baseH;
            top = cand(1:min(i,nc),:);
            selT(top(top(:,1)==1,2)) = true; selH(top(top(:,1)==2,2)) = true;
            [selT, selH] = focus_closure(inv, selT, selH);
            key = char([selT selH] + '0');
            if strcmp(key, lastKey) && i < nc
                continue
            end
            lastKey = key;
            [fm, info] = focus_build(model, inv, om, sat, selT, selH, opt, true);
            history(end+1,:) = [i, sum(info.preservedMask), info.F, info.err]; %#ok<AGROW>
            if abs(info.err) < opt.x
                break
            end
        end
end
info.strategy = opt.strategy;
info.r = opt.r;
info.x = opt.x;
info.accHistory = history;
info.Smax = Smax;
end

function opt = focus_options(varargin)
opt = struct('strategy','sat','r',3.3,'x',0.02,'preserve',{{}},'solver',[],'validate',true);
if numel(varargin)==1 && isstruct(varargin{1})
    f = fieldnames(varargin{1});
    for i=1:numel(f), opt.(f{i}) = varargin{1}.(f{i}); end
else
    if mod(numel(varargin),2) ~= 0
        line_error(mfilename,'Options must be given as name/value pairs or as a struct.');
    end
    for i=1:2:numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
end
opt.strategy = lower(char(opt.strategy));
if ~any(strcmp(opt.strategy, {'sat','acc','manual'}))
    line_error(mfilename,sprintf('Unknown strategy "%s": use sat, acc or manual.', opt.strategy));
end
if ~(opt.r > 1)
    line_error(mfilename,'options.r must be greater than 1.');
end
if ischar(opt.preserve) || isstring(opt.preserve)
    opt.preserve = cellstr(opt.preserve);
end
if isempty(opt.solver)
    opt.solver = @(m) SolverLN(m,'verbose',false);
end
end

function inv = focus_inventory(model)
% Structural inventory of the OM, with the always-preserved elements.
H = model.hosts; T = model.tasks; E = model.entries; A = model.activities;
inv.nH = numel(H); inv.nT = numel(T); inv.nE = numel(E); inv.nA = numel(A);
inv.hName = cellfun(@(x) x.name, H, 'UniformOutput', false);
inv.tName = cellfun(@(x) x.name, T, 'UniformOutput', false);
inv.eName = cellfun(@(x) x.name, E, 'UniformOutput', false);
inv.aName = cellfun(@(x) x.name, A, 'UniformOutput', false);
lsn = model.getStruct();
inv.tshift = lsn.tshift; inv.eshift = lsn.eshift; inv.ashift = lsn.ashift;
els = [H(:); T(:); E(:); A(:)];
for i=1:numel(els)
    el = els{i};
    if ~isempty(el.linConA) || ~isempty(el.linConRows) || ~isempty(el.lldScaling) || ...
            ~isempty(el.lcdScaling) || ~isempty(el.ljdScaling) || ~isempty(el.serverPools)
        line_error(mfilename,sprintf('Element "%s" uses admission constraints, load-dependent scaling or server pools, which lqn_focus does not support.', el.name));
    end
end
inv.hMult = cellfun(@(x) x.multiplicity, H);
inv.hSpeed = cellfun(@(x) x.speedFactor, H);
inv.tMult = cellfun(@(x) x.multiplicity, T);
inv.tHost = zeros(1,inv.nT);
inv.tIsRef = false(1,inv.nT);
inv.forcedT = false(1,inv.nT);
inv.forcedH = false(1,inv.nH);
for h=1:inv.nH
    if H{h}.replication > 1 || focus_isprio(H{h}.scheduling)
        inv.forcedH(h) = true;
    end
end
for t=1:inv.nT
    tk = T{t};
    if isa(tk,'CacheTask')
        line_error(mfilename,sprintf('Task "%s" is a cache task, which lqn_focus does not support.', tk.name));
    end
    if isempty(tk.parent)
        line_error(mfilename,sprintf('Task "%s" has no host.', tk.name));
    end
    inv.tHost(t) = find(strcmp(inv.hName, tk.parent.name), 1);
    inv.tIsRef(t) = SchedStrategy.fromText(tk.scheduling) == SchedStrategy.REF;
    if inv.tIsRef(t) || tk.replication > 1 || tk.priority ~= 0 || focus_isprio(tk.scheduling) || ...
            tk.hasSetupDelayoff() || ~isempty(tk.fanInSource) || ~isempty(tk.fanOutDest)
        inv.forcedT(t) = true;
    end
    for p=1:numel(tk.precedences)
        pr = tk.precedences(p);
        if pr.preType == ActivityPrecedenceType.PRE_AND || pr.postType == ActivityPrecedenceType.POST_AND
            inv.forcedT(t) = true;
        end
    end
end
inv.eTask = zeros(1,inv.nE);
for e=1:inv.nE
    if ~strcmp(class(E{e}),'Entry')
        line_error(mfilename,sprintf('Entry "%s" is not a plain entry, which lqn_focus does not support.', E{e}.name));
    end
    inv.eTask(e) = find(strcmp(inv.tName, E{e}.parent.name), 1);
end
inv.aTask = zeros(1,inv.nA);
for t=1:inv.nT
    for j=1:numel(T{t}.activities)
        inv.aTask(strcmp(inv.aName, T{t}.activities(j).name)) = t;
    end
end
inv.aDem = cellfun(@(x) x.hostDemandMean, A);
inv.aDem(cellfun(@(x) isa(x.hostDemand,'Immediate'), A)) = 0;
inv.sync = zeros(0,3); inv.async = zeros(0,3); inv.fwd = zeros(0,3);
for a=1:inv.nA
    act = A{a};
    t = inv.aTask(a);
    if ~isempty(act.syncCallGroups)
        line_error(mfilename,sprintf('Activity "%s" uses call groups, which lqn_focus does not support.', act.name));
    end
    if act.phase > 1 || (~isempty(act.thinkTime) && ~isa(act.thinkTime,'Immediate') && act.thinkTimeMean > GlobalConstants.FineTol)
        inv.forcedT(t) = true;
    end
    for s=1:numel(act.syncCallDests)
        inv.sync(end+1,:) = [a, focus_entry(inv, act.syncCallDests{s}), act.syncCallMeans(s)];
    end
    for s=1:numel(act.asyncCallDests)
        e2 = focus_entry(inv, act.asyncCallDests{s});
        inv.async(end+1,:) = [a, e2, act.asyncCallMeans(s)];
        inv.forcedT(t) = true; inv.forcedT(inv.eTask(e2)) = true;
    end
end
for e=1:inv.nE
    if ~isempty(E{e}.arrival)
        inv.forcedT(inv.eTask(e)) = true;
    end
    for f=1:numel(E{e}.forwardingDests)
        e2 = focus_entry(inv, E{e}.forwardingDests{f});
        inv.fwd(end+1,:) = [e, e2, E{e}.forwardingProbs(f)];
        inv.forcedT(inv.eTask(e)) = true; inv.forcedT(inv.eTask(e2)) = true;
    end
end
% task call graph and its transitive closure
C = false(inv.nT);
for i=1:size(inv.sync,1), C(inv.aTask(inv.sync(i,1)), inv.eTask(inv.sync(i,2))) = true; end
for i=1:size(inv.async,1), C(inv.aTask(inv.async(i,1)), inv.eTask(inv.async(i,2))) = true; end
for i=1:size(inv.fwd,1), C(inv.eTask(inv.fwd(i,1)), inv.eTask(inv.fwd(i,2))) = true; end
R = C;
for k=1:inv.nT
    R = R | (R(:,k) & R(k,:));
end
if any(diag(R))
    line_error(mfilename,'The task call graph has a cycle, which FSPT does not support.');
end
inv.reach = R;
end

function e = focus_entry(inv, name)
e = find(strcmp(inv.eName, name), 1);
if isempty(e)
    line_error(mfilename,sprintf('Call destination "%s" is not an entry of the model.', name));
end
end

function b = focus_isprio(sched)
s = lower(char(sched));
b = contains(s,'prio') || strcmp(s,'hol');
end

function om = focus_solve(model, solverFactory, inv)
% Per-element OM metrics, from the solver vectors indexed by the struct.
solver = solverFactory(model);
[QN,UN,RN,TN] = solver.getAvg();
lsn = model.getStruct();
om.hQ = QN(1:inv.nH); om.hU = UN(1:inv.nH);
ti = lsn.tshift + (1:inv.nT); ei = lsn.eshift + (1:inv.nE); ai = lsn.ashift + (1:inv.nA);
om.tQ = QN(ti); om.tU = UN(ti); om.tX = TN(ti);
om.eQ = QN(ei); om.eU = UN(ei); om.eR = RN(ei); om.eX = TN(ei);
om.aX = TN(ai);
om.hU(isnan(om.hU)) = 0; om.tQ(isnan(om.tQ)) = 0; om.tX(isnan(om.tX)) = 0;
om.eX(isnan(om.eX)) = 0; om.aX(isnan(om.aX)) = 0;
om.hQ = om.hQ(:)'; om.hU = om.hU(:)'; om.tQ = om.tQ(:)'; om.tU = om.tU(:)';
om.tX = om.tX(:)'; om.eQ = om.eQ(:)'; om.eU = om.eU(:)'; om.eR = om.eR(:)';
om.eX = om.eX(:)'; om.aX = om.aX(:)';
end

function sat = focus_saturation(inv, om)
% S_{H,T} (eq. 3), S_H (eq. 4) and task saturations S_T = busy threads / m_T.
sat.SHT = zeros(inv.nH, inv.nT);
for a=1:inv.nA
    t = inv.aTask(a); h = inv.tHost(t);
    if isfinite(inv.hMult(h))
        sat.SHT(h,t) = sat.SHT(h,t) + om.aX(a) * inv.aDem(a) / inv.hSpeed(h) / inv.hMult(h);
    end
end
sat.SH = sum(sat.SHT, 2)';
sat.ST = zeros(1,inv.nT);
fin = isfinite(inv.tMult) & ~inv.tIsRef;
sat.ST(fin) = om.tQ(fin) ./ inv.tMult(fin);
end

function [PT, PH] = focus_closure(inv, PT, PH)
PH(inv.tHost(PT)) = true;
PT = PT | PH(inv.tHost);
end

function [fm, info] = focus_build(model, inv, om, sat, PT, PH, opt, validate)
tol = GlobalConstants.CoarseTol;
% preserved set closure and entanglement resolution
while true
    [PT, PH] = focus_closure(inv, PT, PH);
    pidx = find(PT);
    gid = zeros(1,inv.nT); % 0 preserved, -1 dropped, k group
    keys = {};
    for t=find(~PT)
        piv = inv.reach(pidx, t)';
        if ~any(piv)
            gid(t) = -1;
            continue
        end
        key = char(piv + '0');
        k = find(strcmp(keys, key), 1);
        if isempty(k)
            keys{end+1} = key; %#ok<AGROW>
            k = numel(keys);
        end
        gid(t) = k;
    end
    ng = numel(keys);
    shadow = ones(ng, inv.nH); % residual speed fraction of host h for group g
    changed = false;
    for h=find(~PH)
        th = find(inv.tHost == h & gid > 0);
        gs = unique(gid(th));
        if numel(gs) < 2
            continue
        end
        for g=gs
            frac = 1 - sum(sat.SHT(h, th(gid(th) ~= g)));
            if frac <= tol
                PH(h) = true; changed = true;
                break
            end
            shadow(g,h) = frac;
        end
    end
    if ~changed
        break
    end
end

H = model.hosts; T = model.tasks; E = model.entries; A = model.activities;
allNames = [inv.hName, inv.tName, inv.eName, inv.aName];

% aggregate parameters per group
grp = repmat(struct('tasks',{{}},'pi',{{}},'aggTask','','aggEntry','','aggActivity','','aggHost','', ...
    'mult',0,'hostMult',0,'hostSpeed',1,'demand',0,'rate',0,'callDests',{{}},'callMeans',[]), 1, ng);
for g=1:ng
    G = find(gid == g);
    grp(g).tasks = inv.tName(G);
    grp(g).pi = inv.tName(pidx(inv.reach(pidx, G(1))'));
    [grp(g).aggTask, allNames] = focus_name(allNames, sprintf('AggT%d',g));
    [grp(g).aggEntry, allNames] = focus_name(allNames, sprintf('AggE%d',g));
    [grp(g).aggActivity, allNames] = focus_name(allNames, sprintf('AggA%d',g));
    [grp(g).aggHost, allNames] = focus_name(allNames, sprintf('AggP%d',g));
    grp(g).mult = sum(inv.tMult(G));
    hg = unique(inv.tHost(G));
    grp(g).hostMult = sum(inv.hMult(hg));
    if isfinite(grp(g).hostMult)
        grp(g).hostSpeed = sum(inv.hSpeed(hg) .* shadow(g,hg) .* inv.hMult(hg)) / grp(g).hostMult;
    end
end
% external invocation rate and outgoing calls (eqs. 10-11)
fmEntry = cell(1,inv.nE); % FM name of every OM entry
for e=1:inv.nE
    g = gid(inv.eTask(e));
    if g == 0
        fmEntry{e} = inv.eName{e};
    elseif g > 0
        fmEntry{e} = grp(g).aggEntry;
    else
        fmEntry{e} = '';
    end
end
for i=1:size(inv.sync,1)
    a = inv.sync(i,1); e = inv.sync(i,2);
    gs = gid(inv.aTask(a)); gd = gid(inv.eTask(e));
    rate = om.aX(a) * inv.sync(i,3);
    if gd > 0 && gs ~= gd && gs >= 0
        grp(gd).rate = grp(gd).rate + rate;
    end
end
for g=1:ng
    G = find(gid == g);
    rateA = max(grp(g).rate, GlobalConstants.Zero);
    work = 0; time = 0;
    for a=find(ismember(inv.aTask, G))
        h = inv.tHost(inv.aTask(a));
        w = om.aX(a) * inv.aDem(a);
        work = work + w;
        time = time + w / (inv.hSpeed(h) * shadow(g,h));
    end
    if isfinite(grp(g).hostMult)
        grp(g).demand = work / rateA / grp(g).hostSpeed;
    else
        grp(g).demand = time / rateA;
    end
    dests = {}; means = [];
    for i=1:size(inv.sync,1)
        a = inv.sync(i,1); e = inv.sync(i,2);
        if gid(inv.aTask(a)) == g && gid(inv.eTask(e)) ~= g
            k = find(strcmp(dests, fmEntry{e}), 1);
            if isempty(k)
                dests{end+1} = fmEntry{e}; means(end+1) = 0; %#ok<AGROW>
                k = numel(dests);
            end
            means(k) = means(k) + om.aX(a) * inv.sync(i,3) / rateA;
        end
    end
    grp(g).callDests = dests; grp(g).callMeans = means;
end

% build the FM
fm = LayeredNetwork([model.getName(), '_focus']);
newH = cell(1,inv.nH);
for h=find(PH)
    ho = H{h};
    newH{h} = Processor(fm, ho.name, ho.multiplicity, SchedStrategy.fromText(ho.scheduling), ho.quantum, ho.speedFactor);
    if ho.replication > 1, newH{h}.setReplication(ho.replication); end
end
for t=find(PT)
    to = T{t};
    nt = Task(fm, to.name, to.multiplicity, SchedStrategy.fromText(to.scheduling), to.thinkTime);
    nt.on(newH{inv.tHost(t)});
    if to.replication > 1, nt.setReplication(to.replication); end
    if to.priority ~= 0, nt.setPriority(to.priority); end
    if to.hasSetupDelayoff()
        nt.setSetupTime(to.setupTime); nt.setDelayOffTime(to.delayOffTime);
    end
    if ~isempty(to.fanInSource), nt.setFanIn(to.fanInSource, to.fanInValue); end
    for f=1:numel(to.fanOutDest), nt.setFanOut(to.fanOutDest{f}, to.fanOutValue(f)); end
    for e=find(inv.eTask == t)
        eo = E{e};
        ne = Entry(fm, eo.name).on(nt);
        ne.replyActivity = eo.replyActivity;
        ne.type = eo.type;
        if ~isempty(eo.arrival), ne.setArrival(eo.arrival); end
        for f=1:numel(eo.forwardingDests), ne.forward(eo.forwardingDests{f}, eo.forwardingProbs(f)); end
    end
    for a=find(inv.aTask == t)
        ao = A{a};
        na = Activity(fm, ao.name, ao.hostDemand).on(nt);
        if ~isempty(ao.boundToEntry), na.boundTo(ao.boundToEntry); end
        na.setCallOrder(ao.callOrder);
        if ao.phase > 1, na.setPhase(ao.phase); end
        if ~isempty(ao.thinkTime) && ~isa(ao.thinkTime,'Immediate'), na.setThinkTime(ao.thinkTime); end
        dests = {}; means = [];
        for s=1:numel(ao.syncCallDests)
            dn = fmEntry{focus_entry(inv, ao.syncCallDests{s})};
            k = find(strcmp(dests, dn), 1);
            if isempty(k)
                dests{end+1} = dn; means(end+1) = 0; %#ok<AGROW>
                k = numel(dests);
            end
            means(k) = means(k) + ao.syncCallMeans(s);
        end
        for s=1:numel(dests), na.synchCall(dests{s}, means(s)); end
        for s=1:numel(ao.asyncCallDests), na.asynchCall(ao.asyncCallDests{s}, ao.asyncCallMeans(s)); end
    end
    for p=1:numel(to.precedences)
        nt.addPrecedence(to.precedences(p));
    end
end
for g=1:ng
    if isfinite(grp(g).hostMult)
        np = Processor(fm, grp(g).aggHost, grp(g).hostMult, SchedStrategy.PS);
    else
        np = Processor(fm, grp(g).aggHost, Inf, SchedStrategy.INF);
    end
    if isfinite(grp(g).mult)
        nt = Task(fm, grp(g).aggTask, grp(g).mult, SchedStrategy.FCFS).on(np);
    else
        nt = Task(fm, grp(g).aggTask, Inf, SchedStrategy.INF).on(np);
    end
    ne = Entry(fm, grp(g).aggEntry).on(nt);
    if grp(g).demand > GlobalConstants.FineTol
        dem = Exp.fitMean(grp(g).demand);
    else
        dem = Immediate();
    end
    na = Activity(fm, grp(g).aggActivity, dem).on(nt).boundTo(ne).repliesTo(ne);
    for s=1:numel(grp(g).callDests)
        na.synchCall(grp(g).callDests{s}, grp(g).callMeans(s));
    end
end

% maps from OM names to FM names
info = struct();
info.preservedTasks = inv.tName(PT);
info.preservedHosts = inv.hName(PH);
info.forcedTasks = inv.tName(inv.forcedT);
info.droppedTasks = inv.tName(gid == -1);
info.preservedMask = [PT PH];
info.taskNames = inv.tName; info.taskSat = sat.ST;
info.hostNames = inv.hName; info.hostSat = sat.SH;
info.groups = grp;
info.taskMap = cell(inv.nT,2); info.entryMap = cell(inv.nE,2); info.activityMap = cell(inv.nA,2);
for t=1:inv.nT
    info.taskMap(t,:) = {inv.tName{t}, focus_mapname(gid(t), inv.tName{t}, grp, 'aggTask')};
end
for e=1:inv.nE
    info.entryMap(e,:) = {inv.eName{e}, fmEntry{e}};
end
for a=1:inv.nA
    info.activityMap(a,:) = {inv.aName{a}, focus_mapname(gid(inv.aTask(a)), inv.aName{a}, grp, 'aggActivity')};
end
info.hostMap = cell(0,2);
for h=1:inv.nH
    if PH(h)
        info.hostMap(end+1,:) = {inv.hName{h}, inv.hName{h}};
    else
        gs = unique(gid(inv.tHost == h & gid > 0));
        if isempty(gs)
            info.hostMap(end+1,:) = {inv.hName{h}, ''};
        end
        for g=gs
            info.hostMap(end+1,:) = {inv.hName{h}, grp(g).aggHost};
        end
    end
end
% saturation ratio of the focus and trusted range of the ASH
Sout = [sat.ST(~PT), sat.SH(~PH)];
Sall = [sat.ST, sat.SH];
if isempty(Sout) || max(Sout) <= 0
    info.SR = Inf;
else
    info.SR = max(Sall) / max(Sout);
end
if info.SR > 2
    info.trustedRange = [1/(info.SR-2), info.SR-2];
else
    info.trustedRange = [NaN, NaN];
end
info.FT = sum(PT) / inv.nT;
info.F = (sum(PT) + sum(PH) + 2*ng) / (inv.nT + inv.nH);
info.err = NaN; info.errResp = NaN;
info.refTasks = inv.tName(inv.tIsRef);
info.errRef = NaN(1,sum(inv.tIsRef)); info.errRespRef = NaN(1,sum(inv.tIsRef));
info.retained = struct('names',{{}},'types',{{}},'X_om',[],'X_fm',[],'R_om',[],'R_fm',[],'Q_om',[],'Q_fm',[],'U_om',[],'U_fm',[]);
if validate
    solver = opt.solver(fm);
    [QN,UN,RN,TN] = solver.getAvg();
    lfm = fm.getStruct();
    nm = lfm.names(:)';
    ret = info.retained;
    for t=find(PT)
        i = find(strcmp(nm, inv.tName{t}) & (1:numel(nm)) > lfm.tshift & (1:numel(nm)) <= lfm.eshift, 1);
        ret = focus_ret(ret, inv.tName{t}, 'task', om.tX(t), TN(i), NaN, NaN, om.tQ(t), QN(i), om.tU(t), UN(i));
    end
    for e=find(PT(inv.eTask))
        i = find(strcmp(nm, inv.eName{e}) & (1:numel(nm)) > lfm.eshift & (1:numel(nm)) <= lfm.ashift, 1);
        ret = focus_ret(ret, inv.eName{e}, 'entry', om.eX(e), TN(i), om.eR(e), RN(i), om.eQ(e), QN(i), om.eU(e), UN(i));
    end
    for h=find(PH)
        i = find(strcmp(nm, inv.hName{h}) & (1:numel(nm)) <= lfm.nhosts, 1);
        ret = focus_ret(ret, inv.hName{h}, 'host', NaN, NaN, NaN, NaN, om.hQ(h), QN(i), om.hU(h), UN(i));
    end
    info.retained = ret;
    refs = find(inv.tIsRef);
    for k=1:numel(refs)
        t = refs(k);
        i = find(strcmp(ret.names, inv.tName{t}) & strcmp(ret.types,'task'), 1);
        xo = ret.X_om(i); xf = ret.X_fm(i);
        z = T{t}.thinkTimeMean; if z <= GlobalConstants.FineTol, z = 0; end
        info.errRef(k) = (xf - xo) / xo;
        ro = inv.tMult(t)/xo - z; rf = inv.tMult(t)/xf - z;
        info.errRespRef(k) = (rf - ro) / ro;
    end
    if ~isempty(refs)
        [~, k] = max(abs(info.errRef));
        info.err = info.errRef(k);
        [~, k] = max(abs(info.errRespRef));
        info.errResp = info.errRespRef(k);
    end
end
end

function ret = focus_ret(ret, name, type, xo, xf, ro, rf, qo, qf, uo, uf)
ret.names{end+1} = name; ret.types{end+1} = type;
ret.X_om(end+1) = xo; ret.X_fm(end+1) = xf; ret.R_om(end+1) = ro; ret.R_fm(end+1) = rf;
ret.Q_om(end+1) = qo; ret.Q_fm(end+1) = qf; ret.U_om(end+1) = uo; ret.U_fm(end+1) = uf;
end

function nm = focus_mapname(g, name, grp, field)
if g == 0
    nm = name;
elseif g > 0
    nm = grp(g).(field);
else
    nm = '';
end
end

function [nm, allNames] = focus_name(allNames, base)
nm = base;
while any(strcmp(allNames, nm))
    nm = [nm, '_']; %#ok<AGROW>
end
allNames{end+1} = nm;
end
