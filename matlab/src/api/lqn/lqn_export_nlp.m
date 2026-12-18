function P = lqn_export_nlp(lqn, varargin)
% P = LQN_EXPORT_NLP(LQN, 'lld', LLD, 'alpha', ALPHA, 'fork', FORK, 'name', NAME)
%
% State a layered queueing network as ONE nonlinear program: linear equality
% and inequality constraints over the flows, the service-time composition and
% the closures, plus a nonlinear least-squares objective made of the relations
% the linear block cannot carry. Its global minimum is zero, attained where
%
%   flow            X(c) = y(c)*X(a),  X(e) = sum_c X(c),  X(a) = v(a)*X(e)
%   entry service   S(e) = sum_a v(a)*[W(a) + sum_c y(c)*R(c)]
%   host residence  W(a)*G(h) = D(a)*(1 + Qbar(h,a))
%   task residence  R(c)*G(t) = S(e)*(1 + Qbar(t,c))
%   station rate    G(i) = r_i(1 + delta_i*sum_j Q_j)
%   queue lengths   Q(a) = X(a)*W(a),  Qt(c) = X(c)*R(c)
%   busy threads    B(c) = X(c)*S(e),  z(t)*X(e_t) + B(t) = N(t)
%
% which is QD-AMVA (Casale, Perez, Wang, PERFORMANCE 2015). r_i(n) is the rate
% station i serves at with n jobs present: softmin(n, m) for an m-server
% station, times any declared smooth multiplier, and n at a delay.
%
% This is the MATLAB twin of python's line_solver.api.lqn.export_nlp. The
% python function emits the program as a standalone script; this one builds
% the SAME PROGRAM in memory and returns it as a struct, with the same element
% numbering, variable layout (Xe,Xa,Xc,W,S,R,Q,Qt,BC,BR,GH,GT,SA), row order of
% AEQ/AUB and residual order, so a solution vector is comparable component by
% component across the codebases. Element positions are 1-based here.
%
% LQN is a LayeredNetwork or its LayeredNetworkStruct. Options:
%   'lld'   queue-dependent rate multipliers, a struct or containers.Map
%           {station name: expression in n} (see LQN_NLP_LLD). A tabulated row
%           is refused: its interpolant has a corner at every knot.
%   'alpha' sharpness of the softmin standing in for min(n, m), default 20
%   'fork'  'refuse' (default) declines an AND-fork/join by name; 'exp' carries
%           a well-formed block under the EXPONENTIAL-BRANCH closure
%           (LQN_NLP_FJ_MAX_EXP), an assumption about branch shape
%   'name'  model name to record
%
% P carries the parameters and derived index sets under the python names
% (HOSTS, TASK_MULT, ACTS_OF_HOST, QD_HOSTS, HOST_MAXMULT, OFFSET, NVAR, NRES,
% AEQ, BEQ, AUB, BUB, ...) and these function handles:
%   residuals(x), jacobian(x), objective(x), initial_point(warm), polish(x),
%   solved(x), solve(warm, maxiter), fallback(x0, maxiter), var_names(),
%   qbar_host(Q,h,a), qd_pop_host(Q,h), qbar_task(Qt,t,c), qd_pop_task(Qt,t),
%   col(block,i), fj_max_exp(m), mgrad(f,u)
%
% solve() runs the Newton root-find on the square system from an escalating
% warm-start ladder, and falls back to a projected Levenberg-Marquardt descent
% on the merit ||r||^2 + ||AEQ x - BEQ||^2 + ||max(0, AUB x - BUB)||^2 when no
% rung reaches a feasible root. That fallback is a documented divergence from
% python, which uses scipy's trust-constr there; the Newton path is identical.
%
% A feature the algebraic form cannot express raises
% LINE:unsupported:NlpExport naming every offending element.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

opts = struct('lld', [], 'alpha', 20.0, 'fork', 'refuse', 'name', '');
if mod(numel(varargin), 2) ~= 0
    line_error('LINE:input:NlpExport', mfilename, 'options must be name-value pairs');
end
for k = 1:2:numel(varargin)
    key = lower(char(varargin{k}));
    if ~isfield(opts, key)
        line_error('LINE:input:NlpExport', mfilename, sprintf('unknown option ''%s''', key));
    end
    opts.(key) = varargin{k+1};
end

name = char(opts.name);
if isa(lqn, 'LayeredNetwork')
    if isempty(name)
        name = char(lqn.getName());
    end
    lqn = lqn.getStruct();
end
fork = opts.fork;
if ~(ischar(fork) || isstring(fork)) || ~any(strcmp(char(fork), {'refuse', 'exp'}))
    nlpError(sprintf('fork takes ''refuse'' or ''exp'', got %s', reprOf(fork)));
end
fork = char(fork);

p = collect(lqn, name, fork);
p = attachLld(p, opts.lld, opts.alpha);
P = buildProgram(p);
end

% ========================================================================
% errors
% ========================================================================

function nlpError(msg)
line_error('LINE:unsupported:NlpExport', mfilename, '%s', msg);
end

function s = reprOf(v)
if ischar(v) || isstring(v)
    s = sprintf('''%s''', char(v));
elseif isnumeric(v) && isscalar(v)
    s = sprintf('%.17g', v);
else
    s = class(v);
end
end

% ========================================================================
% scope
% ========================================================================

function blocks = scopeCheck(lqn, fork)
bad = {};
nidx = lqn.nidx;
tshift = lqn.tshift;
ashift = lqn.ashift;

for cidx = 1:lqn.ncalls
    ct = callTypeOf(lqn, cidx);
    if ct ~= CallType.SYNC
        if ct == CallType.ASYNC
            kind = 'asynchronous';
        else
            kind = 'forwarding';
        end
        bad{end+1} = sprintf('%s call: %s', kind, callName(lqn, cidx)); %#ok<AGROW>
    end
end

if isfield(lqn, 'arrival') && iscell(lqn.arrival)
    for eidx = 1:numel(lqn.arrival)
        if ~isempty(lqn.arrival{eidx})
            bad{end+1} = sprintf('open arrival at entry %s', elemName(lqn, eidx)); %#ok<AGROW>
        end
    end
end

for idx = 1:nidx
    r = vecField(lqn, 'repl', idx, 1.0);
    if isnan(r)
        r = 1.0;
    end
    if r > 1
        bad{end+1} = sprintf('replication of %s (repl=%g)', elemName(lqn, idx), r); %#ok<AGROW>
    end
end

if isfield(lqn, 'actphase') && ~isempty(lqn.actphase)
    ph = full(lqn.actphase(:));
    for a = 1:lqn.nacts
        % actphase is indexed by the activity-local index aidx - ashift
        if a <= numel(ph) && ph(a) > 1
            bad{end+1} = sprintf('phase-2 activity %s', elemName(lqn, ashift + a)); %#ok<AGROW>
        end
    end
end

if isfield(lqn, 'hassetup') && ~isempty(lqn.hassetup)
    hs = full(lqn.hassetup(:));
    for t = 1:lqn.ntasks
        if tshift + t <= numel(hs) && hs(tshift + t)
            bad{end+1} = sprintf('setup time on task %s', elemName(lqn, tshift + t)); %#ok<AGROW>
        end
    end
end

if isfield(lqn, 'iscache') && ~isempty(lqn.iscache)
    ic = full(lqn.iscache(:));
    for t = 1:lqn.ntasks
        if tshift + t <= numel(ic) && ic(tshift + t)
            bad{end+1} = sprintf('cache task %s', elemName(lqn, tshift + t)); %#ok<AGROW>
        end
    end
end

% Concurrency. Under fork='refuse' every AND marking is named and declined;
% under fork='exp' a well-formed block is carried and only what cannot be read
% as one is named.
[blocks, forkbad] = forkBlocks(lqn, fork);
bad = [bad, forkbad];

if isfield(lqn, 'lincon') && ~isempty(lqn.lincon)
    for idx = 1:size(lqn.lincon, 1)
        if ~isempty(lqn.lincon{idx, 1})
            bad{end+1} = sprintf('admission region on %s', elemName(lqn, idx)); %#ok<AGROW>
        end
    end
end

% An activity in two entry blocks has no single entry throughput to be a
% multiple of, so its flow relation is not expressible here.
for a = 1:lqn.nacts
    aidx = ashift + a;
    owners = [];
    tidx = parentOf(lqn, aidx);
    if tidx >= 1 && tidx <= numel(lqn.entriesof)
        for e = lqn.entriesof{tidx}
            if any(lqn.actsof{e} == aidx)
                owners(end+1) = e; %#ok<AGROW>
            end
        end
    end
    if numel(owners) > 1
        onames = arrayfun(@(e) elemName(lqn, e), owners, 'UniformOutput', false);
        bad{end+1} = sprintf('activity %s shared by entries %s', elemName(lqn, aidx), ...
            strjoin(onames, ', ')); %#ok<AGROW>
    elseif isempty(owners)
        bad{end+1} = sprintf('activity %s bound to no entry', elemName(lqn, aidx)); %#ok<AGROW>
    end
end

refs = [];
for t = 1:lqn.ntasks
    if isRef(lqn, tshift + t)
        refs(end+1) = tshift + t; %#ok<AGROW>
    end
end
if isempty(refs)
    bad{end+1} = 'no reference task: nothing drives the model';
end
for tidx = refs
    ents = lqn.entriesof{tidx};
    if numel(ents) ~= 1
        bad{end+1} = sprintf('reference task %s has %d entries, expected 1', ...
            elemName(lqn, tidx), numel(ents)); %#ok<AGROW>
    end
end

if ~isempty(bad)
    nlpError(['cannot express this model as linear constraints plus a nonlinear ' ...
        'objective:' newline '  ' strjoin(bad, [newline '  '])]);
end
end

% ========================================================================
% AND-fork blocks
% ========================================================================

function v = atv(v, i)
if i >= 1 && i <= numel(v)
    v = full(v(i));
else
    v = 0;
end
end

function v = vecOf(lqn, fname)
if isfield(lqn, fname) && ~isempty(lqn.(fname))
    v = full(lqn.(fname)(:));
else
    v = zeros(0, 1);
end
end

function [blocks, bad] = forkBlocks(lqn, fork)
% The AND-fork/join blocks of the model, and every AND marking outside one.
% A fork is marked on its BRANCH HEADS (actposttype = POST_AND) and a join on
% its JOINED PREDECESSORS (actpretype = PRE_AND), with the quorum on the join
% TARGET, so a block is recovered by grouping heads that share a predecessor
% and following each to where the branches reconverge.
blocks = struct('entry', {}, 'join', {}, 'tails', {}, 'branches', {}, 'quorum', {}, 'label', {});
bad = {};
ashift = lqn.ashift;
nacts = lqn.nacts;
POST_AND = ActivityPrecedenceType.POST_AND;
PRE_AND = ActivityPrecedenceType.PRE_AND;
post = vecOf(lqn, 'actposttype');
pre = vecOf(lqn, 'actpretype');
quo = vecOf(lqn, 'actquorum');
allacts = ashift + (1:nacts);
marked = [];
for a = allacts
    if atv(post, a) == POST_AND || atv(pre, a) == PRE_AND
        marked(end+1) = a; %#ok<AGROW>
    end
end
if isempty(marked)
    return
end
if ~strcmp(fork, 'exp')
    for a = marked
        bad{end+1} = sprintf(['AND-fork or AND-join at activity %s (pass fork=''exp'' to ' ...
            'carry it under the exponential-branch closure)'], elemName(lqn, a)); %#ok<AGROW>
    end
    return
end

G = graphOf(lqn);
placed = [];
for t = 1:lqn.ntasks
    tidx = lqn.tshift + t;
    for eidx = sort(lqn.entriesof{tidx}(:))'
        A = intersect(lqn.actsof{eidx}(:)', allacts);   % sorted
        if isempty(A)
            continue
        end
        succ = cell(lqn.nidx, 1);
        prd = cell(lqn.nidx, 1);
        for a = A
            succ{a} = A(G(a, A) ~= 0);
            prd{a} = A(G(A, a)' ~= 0);
        end
        heads = A(arrayfun(@(a) atv(post, a) == POST_AND, A));
        keys = {};
        groups = {};
        keystr = {};
        for h = heads
            key = sort(prd{h});
            ks = sprintf('%010d,', key);
            pos = find(strcmp(keystr, ks), 1);
            if isempty(pos)
                keys{end+1} = key; %#ok<AGROW>
                keystr{end+1} = ks; %#ok<AGROW>
                groups{end+1} = h; %#ok<AGROW>
            else
                groups{pos}(end+1) = h; %#ok<AGROW>
            end
        end
        [~, ord] = sort(keystr);
        for gi = ord(:)'
            key = keys{gi};
            H = groups{gi};
            [blk, why] = readBlock(lqn, A, H, key, succ, prd, post, pre, quo);
            if ~isempty(why)
                bad{end+1} = why; %#ok<AGROW>
                continue
            end
            blk.entry = eidx;
            if isempty(key)
                src = elemName(lqn, eidx);
            else
                src = strjoin(arrayfun(@(a) elemName(lqn, a), key, 'UniformOutput', false), '+');
            end
            blk.label = sprintf('%s -> %s', src, elemName(lqn, blk.join));
            blocks(end+1) = blk; %#ok<AGROW>
            placed = union(placed, union(H, blk.tails));
        end
    end
end
for a = marked
    if ~any(placed == a)
        bad{end+1} = sprintf(['AND marking at activity %s outside any well-formed ' ...
            'fork/join block'], elemName(lqn, a)); %#ok<AGROW>
    end
end
end

function s = reachOf(start, succ)
seen = [];
stack = start;
while ~isempty(stack)
    x = stack(end);
    stack(end) = [];
    if any(seen == x)
        continue
    end
    seen(end+1) = x; %#ok<AGROW>
    stack = [stack, succ{x}]; %#ok<AGROW>
end
s = sort(seen);
end

function [blk, why] = readBlock(lqn, A, H, srcs, succ, prd, post, pre, quo)
% One candidate fork/join block, or the reason it cannot be read as one.
POST_AND = ActivityPrecedenceType.POST_AND;
PRE_AND = ActivityPrecedenceType.PRE_AND;
blk = struct('entry', [], 'join', [], 'tails', [], 'branches', {{}}, 'quorum', [], 'label', '');
why = '';
nm = @(a) elemName(lqn, a);
lbl = strjoin(arrayfun(nm, sort(H), 'UniformOutput', false), '+');
if numel(H) < 2
    why = sprintf('AND-fork at %s has one branch', lbl);
    return
end
Rs = cell(1, numel(H));
for i = 1:numel(H)
    Rs{i} = reachOf(H(i), succ);
end
common = Rs{1};
for i = 2:numel(H)
    common = intersect(common, Rs{i});
end
if isempty(common)
    why = sprintf(['the AND-fork branches at %s never reconverge, so the entry ' ...
        'has no single completion'], lbl);
    return
end
cands = [];
for x = sort(common)
    if atv(quo, x) > 0 && all(ismember(common, reachOf(x, succ)))
        cands(end+1) = x; %#ok<AGROW>
    end
end
if numel(cands) ~= 1
    why = sprintf('the AND-fork branches at %s do not meet at one join target', lbl);
    return
end
j = cands(1);

tails = A(arrayfun(@(a) atv(pre, a) == PRE_AND && any(prd{j} == a), A));
if numel(tails) ~= numel(H)
    why = sprintf(['the join %s takes %d AND predecessors where the fork at %s ' ...
        'opens %d branches'], nm(j), numel(tails), lbl, numel(H));
    return
end
q = atv(quo, j);
if q < 1 || q > numel(H)
    why = sprintf(['quorum join at %s fires on %d of %d branches, which no ' ...
        'order statistic describes'], nm(j), q, numel(H));
    return
end
if q < numel(H) && numel(H) > 15
    % fj_ordstat_exp leaves its exact alternating sum for a genuine quorum over
    % more than MAXEXACT = 15 branches (fj_quorum_moments), which the program
    % could not differentiate by complex step
    why = sprintf(['quorum join at %s fires on %d of %d branches; the k-th order ' ...
        'statistic is exact only up to 15 branches'], nm(j), q, numel(H));
    return
end

branches = cell(1, numel(H));
for i = 1:numel(H)
    branches{i} = setdiff(Rs{i}, common);   % sorted
end
seen = [];
for i = 1:numel(H)
    br = branches{i};
    if isempty(br)
        why = sprintf('branch %s of the AND-fork at %s is empty', nm(H(i)), lbl);
        return
    end
    if any(ismember(seen, br))
        why = sprintf('the AND-fork branches at %s overlap, so they are not independent', lbl);
        return
    end
    seen = union(seen, br);
end
for i = 1:numel(H)
    br = branches{i};
    for a = br
        for b = prd{a}
            if ~any(br == b) && ~any(srcs == b)
                why = sprintf(['activity %s is inside a branch of the AND-fork at %s ' ...
                    'but is also entered from %s, so the branch is not a block'], ...
                    nm(a), lbl, nm(b));
                return
            end
        end
        if atv(post, a) == POST_AND && a ~= H(i)
            why = sprintf('AND-fork at %s nested inside a branch of the one at %s', nm(a), lbl);
            return
        end
        if atv(pre, a) == PRE_AND && ~any(tails == a)
            why = sprintf('AND-join at %s nested inside a branch of the fork at %s', nm(a), lbl);
            return
        end
    end
    work = false;
    for a = br
        if hostDemand(lqn, a) > 0 || any(lqn.callpair(1:lqn.ncalls, 1) == a)
            work = true;
            break
        end
    end
    if ~work
        why = sprintf(['branch %s of the AND-fork at %s has no host demand and ' ...
            'no call, so its completion time is identically zero'], nm(H(i)), lbl);
        return
    end
end
blk.join = j;
blk.tails = tails;
blk.branches = branches;
blk.quorum = q;
end

% ========================================================================
% parameter collection
% ========================================================================

function p = collect(lqn, name, fork)
blocks = scopeCheck(lqn, fork);

nhosts = lqn.nhosts;
ntasks = lqn.ntasks;
nentries = lqn.nentries;
nacts = lqn.nacts;
ncalls = lqn.ncalls;
hshift = 0;
if isfield(lqn, 'hshift') && ~isempty(lqn.hshift)
    hshift = lqn.hshift;
end
tshift = lqn.tshift;
eshift = lqn.eshift;
ashift = lqn.ashift;

hidx = hshift + (1:nhosts);
tidx = tshift + (1:ntasks);
eidx = eshift + (1:nentries);
aidx = ashift + (1:nacts);

visits = lqn_act_visits(lqn);

if isempty(name)
    name = 'lqn';
end
p = struct();
p.name = name;
p.hosts = arrayfun(@(i) elemName(lqn, i), hidx, 'UniformOutput', false);
p.host_mult = arrayfun(@(i) multOf(lqn, i), hidx);
p.host_maxmult = arrayfun(@(i) effMult(lqn, i), hidx);
p.host_inf = arrayfun(@(i) isInfStation(lqn, i), hidx);

p.tasks = arrayfun(@(i) elemName(lqn, i), tidx, 'UniformOutput', false);
p.task_host = arrayfun(@(i) parentOf(lqn, i) - hshift, tidx);
p.task_mult = arrayfun(@(i) multOf(lqn, i), tidx);
p.task_inf = arrayfun(@(i) isInfStation(lqn, i), tidx);
p.task_isref = arrayfun(@(i) isRef(lqn, i), tidx);
p.task_think = arrayfun(@(i) lqn_ref_thinktime(lqn, i), tidx);

p.entries = arrayfun(@(i) elemName(lqn, i), eidx, 'UniformOutput', false);
p.entry_task = arrayfun(@(i) parentOf(lqn, i) - tshift, eidx);

p.acts = arrayfun(@(i) elemName(lqn, i), aidx, 'UniformOutput', false);
p.act_task = arrayfun(@(i) parentOf(lqn, i) - tshift, aidx);
p.act_entry = arrayfun(@(i) entryOfActivity(lqn, i) - eshift, aidx);
p.act_demand = arrayfun(@(i) hostDemand(lqn, i), aidx);
p.act_visits = visits(aidx)';

p.calls = arrayfun(@(c) callName(lqn, c), 1:ncalls, 'UniformOutput', false);
p.call_act = zeros(1, ncalls);
p.call_entry = zeros(1, ncalls);
p.call_mean = zeros(1, ncalls);
for c = 1:ncalls
    p.call_act(c) = lqn.callpair(c, 1) - ashift;
    p.call_entry(c) = lqn.callpair(c, 2) - eshift;
    p.call_mean(c) = callMean(lqn, c);
end
p.call_caller_task = p.act_task(p.call_act);

% AND-fork blocks, in the program's own 1-based positions
p.fork_entry = arrayfun(@(b) b.entry - eshift, blocks);
p.fork_branches = cell(1, numel(blocks));
p.fork_label = cell(1, numel(blocks));
p.fork_quorum = arrayfun(@(b) b.quorum, blocks);
for b = 1:numel(blocks)
    p.fork_branches{b} = cellfun(@(br) br - ashift, blocks(b).branches, 'UniformOutput', false);
    p.fork_label{b} = blocks(b).label;
end

p.entry_order = entryOrder(p);
end

function y = callMean(lqn, cidx)
% Mean number of calls y(c). A missing or non-finite count is not a rate.
y = 1.0;
if isfield(lqn, 'callproc_mean') && cidx <= numel(lqn.callproc_mean)
    y = full(lqn.callproc_mean(cidx));
end
if ~isfinite(y) || y < 0
    nlpError(sprintf('call %s has a non-finite mean count %g', callName(lqn, cidx), y));
end
end

function order = entryOrder(p)
% Entries with every callee before its caller; a cycle is a call-path deadlock.
ne = numel(p.entries);
dep = cell(1, ne);
for c = 1:numel(p.calls)
    caller = p.act_entry(p.call_act(c));
    dep{caller} = union(dep{caller}, p.call_entry(c));
end
order = zeros(1, 0);
done = false(1, ne);
while numel(order) < ne
    progressed = false;
    for e = 1:ne
        if ~done(e) && all(done(dep{e}))
            done(e) = true;
            order(end+1) = e; %#ok<AGROW>
            progressed = true;
        end
    end
    if ~progressed
        nlpError(sprintf('cyclic call graph over entries: %s', strjoin(p.entries(~done), ', ')));
    end
end
end

% ========================================================================
% queue-dependent rates
% ========================================================================

function p = attachLld(p, lld, alpha)
alpha = double(alpha);
if ~isscalar(alpha) || ~isfinite(alpha) || alpha <= 0
    nlpError(sprintf('the softmin sharpness alpha must be finite and positive, got %s', reprOf(alpha)));
end
p.alpha = alpha;
p.host_lld = repmat({'1.0'}, 1, numel(p.hosts));
p.task_lld = repmat({'1.0'}, 1, numel(p.tasks));
p.host_lldf = cell(1, numel(p.hosts));
p.task_lldf = cell(1, numel(p.tasks));
if isempty(lld)
    return
end
if isstruct(lld)
    keys = fieldnames(lld)';
    getv = @(k) lld.(k);
elseif isa(lld, 'containers.Map')
    keys = lld.keys();
    getv = @(k) lld(k);
else
    nlpError(sprintf(['lld must be a struct or containers.Map of {station name: ' ...
        'expression in n}, got %s'], class(lld)));
end
keys = sort(keys);
bad = {};
for k = 1:numel(keys)
    key = keys{k};
    src = getv(key);
    if isnumeric(src) && numel(src) ~= 1
        bad{end+1} = sprintf(['%s: a tabulated lldscaling row is not smooth -- its interpolant ' ...
            'has a corner at every knot. Pass an expression in n instead.'], key); %#ok<AGROW>
        continue
    end
    if ~(ischar(src) || (isstring(src) && isscalar(src)) || isa(src, 'function_handle'))
        bad{end+1} = sprintf('%s: a queue-dependent rate is an expression in n, not %s', ...
            key, class(src)); %#ok<AGROW>
        continue
    end
    hw = find(strcmp(p.hosts, key));
    tw = find(strcmp(p.tasks, key));
    if isempty(hw) && isempty(tw)
        bad{end+1} = sprintf('%s: no processor or task by that name', key); %#ok<AGROW>
        continue
    end
    if numel(hw) + numel(tw) > 1
        bad{end+1} = sprintf('%s: names both a processor and a task', key); %#ok<AGROW>
        continue
    end
    if isstring(src)
        src = char(src);
    end
    [f, why] = lqn_nlp_lld(src);
    if ~isempty(why)
        bad{end+1} = sprintf('%s: %s', key, why); %#ok<AGROW>
        continue
    end
    if ~isempty(hw)
        p.host_lld{hw} = src;
        p.host_lldf{hw} = f;
    else
        p.task_lld{tw} = src;
        p.task_lldf{tw} = f;
    end
end
if ~isempty(bad)
    nlpError(['cannot use these queue-dependent rates:' newline '  ' strjoin(bad, [newline '  '])]);
end
end

function tf = isUnitLld(src)
tf = ischar(src) && strcmp(strtrim(src), '1.0');
end

function f = rateFunction(mult, inf, src, lldf, alpha)
% r(n): n at a delay, softmin(n, m) at an m-server station, times any multiplier
if inf || isinf(mult)
    f = @(n) n;
elseif isUnitLld(src)
    f = @(n) lqn_nlp_softmin(n, mult, alpha);
else
    f = @(n) lqn_nlp_softmin(n, mult, alpha) * lldf(n);
end
end

% ========================================================================
% the program
% ========================================================================

function P = buildProgram(p)
P = struct();
P.MODEL = p.name;
P.HOSTS = p.hosts;
P.HOST_MULT = p.host_mult;
P.HOST_MAXMULT = p.host_maxmult;
P.HOST_INF = p.host_inf;
P.TASKS = p.tasks;
P.TASK_HOST = p.task_host;
P.TASK_MULT = p.task_mult;
P.TASK_INF = p.task_inf;
P.TASK_ISREF = p.task_isref;
P.TASK_THINK = p.task_think;
P.ENTRIES = p.entries;
P.ENTRY_TASK = p.entry_task;
P.ENTRY_ORDER = p.entry_order;
P.ACTS = p.acts;
P.ACT_TASK = p.act_task;
P.ACT_ENTRY = p.act_entry;
P.ACT_DEMAND = p.act_demand;
P.ACT_VISITS = p.act_visits;
P.CALLS = p.calls;
P.CALL_ACT = p.call_act;
P.CALL_ENTRY = p.call_entry;
P.CALL_MEAN = p.call_mean;
P.CALL_CALLER_TASK = p.call_caller_task;
P.FORK_ENTRY = p.fork_entry;
P.FORK_BRANCHES = p.fork_branches;
P.FORK_LABEL = p.fork_label;
P.FORK_QUORUM = p.fork_quorum;
P.SOFTMIN_ALPHA = p.alpha;
P.HOST_LLD = p.host_lld;
P.TASK_LLD = p.task_lld;
P.HOST_RATE_CAPPED = cellfun(@isUnitLld, p.host_lld);
NH = numel(P.HOSTS); NT = numel(P.TASKS); NE = numel(P.ENTRIES);
NA = numel(P.ACTS); NC = numel(P.CALLS);
P.NH = NH; P.NT = NT; P.NE = NE; P.NA = NA; P.NC = NC;
P.HOST_RATE = cell(1, NH);
for h = 1:NH
    P.HOST_RATE{h} = rateFunction(P.HOST_MULT(h), P.HOST_INF(h), p.host_lld{h}, p.host_lldf{h}, p.alpha);
end
P.TASK_RATE = cell(1, NT);
for t = 1:NT
    P.TASK_RATE{t} = rateFunction(P.TASK_MULT(t), P.TASK_INF(t), p.task_lld{t}, p.task_lldf{t}, p.alpha);
end

% derived index sets
P.ACTS_OF_HOST = arrayfun(@(h) find(P.TASK_HOST(P.ACT_TASK) == h), 1:NH, 'UniformOutput', false);
P.ACTS_OF_ENTRY = arrayfun(@(e) find(P.ACT_ENTRY == e), 1:NE, 'UniformOutput', false);
P.CALLS_OF_ACT = arrayfun(@(a) find(P.CALL_ACT == a), 1:NA, 'UniformOutput', false);
P.CALLS_INTO_ENTRY = arrayfun(@(e) find(P.CALL_ENTRY == e), 1:NE, 'UniformOutput', false);
P.CALLS_INTO_TASK = arrayfun(@(t) find(P.ENTRY_TASK(P.CALL_ENTRY) == t), 1:NT, 'UniformOutput', false);
P.ENTRIES_OF_TASK = arrayfun(@(t) find(P.ENTRY_TASK == t), 1:NT, 'UniformOutput', false);
for k = {'ACTS_OF_HOST','ACTS_OF_ENTRY','CALLS_OF_ACT','CALLS_INTO_ENTRY','CALLS_INTO_TASK','ENTRIES_OF_TASK'}
    P.(k{1}) = cellfun(@(v) reshape(v, 1, []), P.(k{1}), 'UniformOutput', false);
end

P.NFORK = numel(P.FORK_ENTRY);
fa = [];
for b = 1:P.NFORK
    for i = 1:numel(P.FORK_BRANCHES{b})
        fa = [fa, P.FORK_BRANCHES{b}{i}]; %#ok<AGROW>
    end
end
P.FORK_ACTS = unique(fa);
P.BLOCKS_OF_ENTRY = arrayfun(@(e) find(P.FORK_ENTRY == e), 1:NE, 'UniformOutput', false);
P.BLOCKS_OF_ENTRY = cellfun(@(v) reshape(v, 1, []), P.BLOCKS_OF_ENTRY, 'UniformOutput', false);
P.SEQ_ACTS_OF_ENTRY = cellfun(@(A) A(~ismember(A, P.FORK_ACTS)), P.ACTS_OF_ENTRY, 'UniformOutput', false);

P.REF_TASKS = find(P.TASK_ISREF);
P.NR = numel(P.REF_TASKS);
P.REF_ENTRY = arrayfun(@(t) P.ENTRIES_OF_TASK{t}(1), P.REF_TASKS);

P.TASK_DELAY = P.TASK_INF | isinf(P.TASK_MULT);
P.HOST_DELAY = P.HOST_INF | isinf(P.HOST_MULT);
P.TASK_POP = P.TASK_MULT;

% the class at a station is the CALLER task, not the request
P.SIBLING_ACTS = cell(1, NA);
for a = 1:NA
    pool = P.ACTS_OF_HOST{P.TASK_HOST(P.ACT_TASK(a))};
    P.SIBLING_ACTS{a} = pool(P.ACT_TASK(pool) == P.ACT_TASK(a));
end
P.SIBLING_CALLS = cell(1, NC);
for c = 1:NC
    pool = P.CALLS_INTO_TASK{P.ENTRY_TASK(P.CALL_ENTRY(c))};
    P.SIBLING_CALLS{c} = pool(P.CALL_CALLER_TASK(pool) == P.CALL_CALLER_TASK(c));
end

P.QD_HOSTS = find(~P.HOST_DELAY & ~cellfun(@isempty, P.ACTS_OF_HOST));
P.QD_TASKS = find(~P.TASK_DELAY & ~cellfun(@isempty, P.CALLS_INTO_TASK));
P.GH_OF = zeros(1, NH);
P.GH_OF(P.QD_HOSTS) = 1:numel(P.QD_HOSTS);
P.GT_OF = zeros(1, NT);
P.GT_OF(P.QD_TASKS) = 1:numel(P.QD_TASKS);
P.NGH = numel(P.QD_HOSTS);
P.NGT = numel(P.QD_TASKS);

P.HOST_NTOT = zeros(1, NH);
for h = 1:NH
    P.HOST_NTOT(h) = totPop(P.TASK_POP(unique(P.ACT_TASK(P.ACTS_OF_HOST{h}))));
end
P.TASK_NTOT = zeros(1, NT);
for t = 1:NT
    P.TASK_NTOT(t) = totPop(P.TASK_POP(unique(P.CALL_CALLER_TASK(P.CALLS_INTO_TASK{t}))));
end
P.HOST_DELTA = arrayfun(@deltaOf, P.HOST_NTOT);
P.TASK_DELTA = arrayfun(@deltaOf, P.TASK_NTOT);

% variable layout
if P.NFORK > 0
    nsa = NE;
else
    nsa = 0;
end
P.BLOCKS = {'Xe', NE; 'Xa', NA; 'Xc', NC; 'W', NA; 'S', NE; 'R', NC; 'Q', NA; ...
    'Qt', NC; 'BC', NC; 'BR', P.NR; 'GH', P.NGH; 'GT', P.NGT; 'SA', nsa};
P.OFFSET = struct();
off = 0;
for k = 1:size(P.BLOCKS, 1)
    P.OFFSET.(P.BLOCKS{k, 1}) = off;
    off = off + P.BLOCKS{k, 2};
end
P.NVAR = off;

[P.AEQ, P.BEQ, P.AUB, P.BUB] = buildLinear(P);
[P.RES_LIN, P.RES_CONST, bil, nlt, mnl] = buildResiduals(P);
P.NRES = size(P.RES_LIN, 1);
P.BIL_K = bil(:, 1); P.BIL_I = bil(:, 2); P.BIL_J = bil(:, 3); P.BIL_C = bil(:, 4);
P.NL_K = cellfun(@(t) t{1}, nlt);
P.NL_F = cellfun(@(t) t{2}, nlt, 'UniformOutput', false);
P.NL_S = cellfun(@(t) t{3}, nlt);
P.NL_C = cellfun(@(t) t{4}, nlt);
P.NL_A = zeros(numel(nlt), P.NVAR);
for i = 1:numel(nlt)
    P.NL_A(i, :) = nlt{i}{5};
end
P.NL_K = P.NL_K(:); P.NL_S = P.NL_S(:); P.NL_C = P.NL_C(:);
P.MNL_K = cellfun(@(t) t{1}, mnl);
P.MNL_F = cellfun(@(t) t{2}, mnl, 'UniformOutput', false);
P.MNL_S = cellfun(@(t) t{3}, mnl);
P.MNL_C = cellfun(@(t) t{4}, mnl, 'UniformOutput', false);
P.MNL_A = cellfun(@(t) t{5}, mnl, 'UniformOutput', false);

% function handles, closed over the finished data
P0 = P;
P.col = @(block, i) P0.OFFSET.(block) + i;
P.var_names = @() varNames(P0);
P.residuals = @(x) residuals(P0, x(:));
P.jacobian = @(x) jacobian(P0, x(:));
P.objective = @(x) objective(P0, x(:));
P.initial_point = @(varargin) initialPoint(P0, varargin{:});
P.polish = @(x, varargin) polish(P0, x(:), varargin{:});
P.solved = @(x) solved(P0, x(:));
P.solve = @(varargin) solve(P0, varargin{:});
P.fallback = @(x0, varargin) lmFallback(P0, x0(:), varargin{:});
P.qbar_host = @(Q, h, a) qbarHost(P0, Q, h, a);
P.qbar_task = @(Qt, t, c) qbarTask(P0, Qt, t, c);
P.qd_pop_host = @(Q, h) qdPopHost(P0, Q, h);
P.qd_pop_task = @(Qt, t) qdPopTask(P0, Qt, t);
P.fj_max_exp = @lqn_nlp_fj_max_exp;
P.mgrad = @lqn_nlp_mgrad;
end

function tot = totPop(pops)
% The jobs that can ever be at a station at once
tot = 0.0;
for n = pops
    if isinf(n)
        tot = Inf;
        return
    end
    tot = tot + n;
end
end

function d = deltaOf(tot)
% The arrival estimate removes the arriving job's own share, 1/N of it
if isinf(tot)
    d = 1.0;
elseif tot > 0
    d = (tot - 1.0) / tot;
else
    d = 0.0;
end
end

function j = col(P, block, i)
j = P.OFFSET.(block) + i;
end

function j = sent(P, e)
% Column of the entry's THREAD-SECONDS per invocation
if P.NFORK > 0
    j = col(P, 'SA', e);
else
    j = col(P, 'S', e);
end
end

function out = varNames(P)
out = {};
for k = 1:size(P.BLOCKS, 1)
    nm = P.BLOCKS{k, 1};
    switch nm
        case {'Xe', 'S', 'SA'}
            labels = P.ENTRIES;
        case {'Xa', 'W', 'Q'}
            labels = P.ACTS;
        case {'Xc', 'R', 'Qt', 'BC'}
            labels = P.CALLS;
        case 'BR'
            labels = P.TASKS(P.REF_TASKS);
        case 'GH'
            labels = P.HOSTS(P.QD_HOSTS);
        case 'GT'
            labels = P.TASKS(P.QD_TASKS);
    end
    for i = 1:P.BLOCKS{k, 2}
        out{end+1} = sprintf('%s[%s]', nm, labels{i}); %#ok<AGROW>
    end
end
end

function terms = qbarHostTerms(P, h, a, g)
% g times the arrival-instant estimate at host H seen by activity A, as
% [column, coefficient] rows
terms = [arrayfun(@(ap) col(P, 'Q', ap), P.ACTS_OF_HOST{h})', g * ones(numel(P.ACTS_OF_HOST{h}), 1)];
pop = P.TASK_POP(P.ACT_TASK(a));
if ~isinf(pop) && pop > 0
    sib = P.SIBLING_ACTS{a};
    terms = [terms; arrayfun(@(ap) col(P, 'Q', ap), sib)', (-g / pop) * ones(numel(sib), 1)];
end
end

function terms = qbarTaskTerms(P, t, c, g)
terms = [arrayfun(@(cp) col(P, 'Qt', cp), P.CALLS_INTO_TASK{t})', g * ones(numel(P.CALLS_INTO_TASK{t}), 1)];
pop = P.TASK_POP(P.CALL_CALLER_TASK(c));
if ~isinf(pop) && pop > 0
    sib = P.SIBLING_CALLS{c};
    terms = [terms; arrayfun(@(cp) col(P, 'Qt', cp), sib)', (-g / pop) * ones(numel(sib), 1)];
end
end

function [c0, r] = qdArgHost(P, h)
r = zeros(1, P.NVAR);
for a = P.ACTS_OF_HOST{h}
    r(col(P, 'Q', a)) = r(col(P, 'Q', a)) + P.HOST_DELTA(h);
end
c0 = 1.0;
end

function [c0, r] = qdArgTask(P, t)
r = zeros(1, P.NVAR);
for c = P.CALLS_INTO_TASK{t}
    r(col(P, 'Qt', c)) = r(col(P, 'Qt', c)) + P.TASK_DELTA(t);
end
c0 = 1.0;
end

% ------------------------------------------------------------------------
% linear constraints
% ------------------------------------------------------------------------

function [Aeq, beq, Aub, bub] = buildLinear(P)
NV = P.NVAR;
Aeq = zeros(0, NV); beq = zeros(0, 1);
Aub = zeros(0, NV); bub = zeros(0, 1);

% call flow: a call inherits the rate of its dispatching activity
for c = 1:P.NC
    r = zeros(1, NV);
    r(col(P, 'Xc', c)) = 1.0;
    j = col(P, 'Xa', P.CALL_ACT(c));
    r(j) = r(j) - P.CALL_MEAN(c);
    Aeq(end+1, :) = r; beq(end+1, 1) = 0.0; %#ok<AGROW>
end

% entry flow: the requests an entry serves are the calls reaching it
for e = 1:P.NE
    if P.TASK_ISREF(P.ENTRY_TASK(e))
        continue
    end
    r = zeros(1, NV);
    r(col(P, 'Xe', e)) = 1.0;
    for c = P.CALLS_INTO_ENTRY{e}
        j = col(P, 'Xc', c);
        r(j) = r(j) - 1.0;
    end
    Aeq(end+1, :) = r; beq(end+1, 1) = 0.0; %#ok<AGROW>
end

% activity flow: v(a) executions per invocation of the entry
for a = 1:P.NA
    r = zeros(1, NV);
    r(col(P, 'Xa', a)) = 1.0;
    j = col(P, 'Xe', P.ACT_ENTRY(a));
    r(j) = r(j) - P.ACT_VISITS(a);
    Aeq(end+1, :) = r; beq(end+1, 1) = 0.0; %#ok<AGROW>
end

% an activity on a delay host never queues: its residence is the bare demand
for h = 1:P.NH
    if ~P.HOST_DELAY(h)
        continue
    end
    for a = P.ACTS_OF_HOST{h}
        r = zeros(1, NV);
        r(col(P, 'W', a)) = 1.0;
        Aeq(end+1, :) = r; beq(end+1, 1) = P.ACT_DEMAND(a); %#ok<AGROW>
    end
end

% entry composition (a forking entry moves to the residuals)
for e = 1:P.NE
    if ~isempty(P.BLOCKS_OF_ENTRY{e})
        continue
    end
    r = compositionRow(P, e, P.ACTS_OF_ENTRY{e}, 'S');
    Aeq(end+1, :) = r; beq(end+1, 1) = 0.0; %#ok<AGROW>
end

% thread-seconds: the same composition, always additive
if P.NFORK > 0
    for e = 1:P.NE
        r = compositionRow(P, e, P.ACTS_OF_ENTRY{e}, 'SA');
        Aeq(end+1, :) = r; beq(end+1, 1) = 0.0; %#ok<AGROW>
    end
end

% a call into a delay task never queues
for c = 1:P.NC
    if P.TASK_DELAY(P.ENTRY_TASK(P.CALL_ENTRY(c)))
        r = zeros(1, NV);
        r(col(P, 'R', c)) = 1.0;
        j = col(P, 'S', P.CALL_ENTRY(c));
        r(j) = r(j) - 1.0;
        Aeq(end+1, :) = r; beq(end+1, 1) = 0.0; %#ok<AGROW>
    end
end

% reference closure: thinking plus holding one of its own threads
for ri = 1:P.NR
    t = P.REF_TASKS(ri);
    r = zeros(1, NV);
    r(col(P, 'Xe', P.REF_ENTRY(ri))) = P.TASK_THINK(t);
    r(col(P, 'BR', ri)) = 1.0;
    Aeq(end+1, :) = r; beq(end+1, 1) = P.TASK_MULT(t); %#ok<AGROW>
end

% capacity: a processor cannot be busier than it has servers, while its rate
% is capped by its server count
for h = 1:P.NH
    if P.HOST_DELAY(h) || ~P.HOST_RATE_CAPPED(h)
        continue
    end
    r = zeros(1, NV);
    for a = P.ACTS_OF_HOST{h}
        j = col(P, 'Xa', a);
        r(j) = r(j) + P.ACT_DEMAND(a);
    end
    Aub(end+1, :) = r; bub(end+1, 1) = P.HOST_MULT(h); %#ok<AGROW>
end

% capacity: a task cannot hold more threads than its pool has
for t = 1:P.NT
    if P.TASK_ISREF(t) || P.TASK_DELAY(t) || isempty(P.CALLS_INTO_TASK{t})
        continue
    end
    r = zeros(1, NV);
    for c = P.CALLS_INTO_TASK{t}
        r(col(P, 'BC', c)) = 1.0;
    end
    Aub(end+1, :) = r; bub(end+1, 1) = P.TASK_MULT(t); %#ok<AGROW>
end

% population: a station holds no more jobs than can reach it
for h = 1:P.NH
    if P.HOST_DELAY(h) || isinf(P.HOST_NTOT(h)) || isempty(P.ACTS_OF_HOST{h})
        continue
    end
    r = zeros(1, NV);
    for a = P.ACTS_OF_HOST{h}
        r(col(P, 'Q', a)) = 1.0;
    end
    Aub(end+1, :) = r; bub(end+1, 1) = P.HOST_NTOT(h); %#ok<AGROW>
end
for t = 1:P.NT
    if P.TASK_DELAY(t) || isinf(P.TASK_NTOT(t)) || isempty(P.CALLS_INTO_TASK{t})
        continue
    end
    r = zeros(1, NV);
    for c = P.CALLS_INTO_TASK{t}
        r(col(P, 'Qt', c)) = 1.0;
    end
    Aub(end+1, :) = r; bub(end+1, 1) = P.TASK_NTOT(t); %#ok<AGROW>
end
end

function r = compositionRow(P, e, acts, block)
r = zeros(1, P.NVAR);
r(col(P, block, e)) = 1.0;
for a = acts
    j = col(P, 'W', a);
    r(j) = r(j) - P.ACT_VISITS(a);
    for c = P.CALLS_OF_ACT{a}
        j = col(P, 'R', c);
        r(j) = r(j) - P.ACT_VISITS(a) * P.CALL_MEAN(c);
    end
end
end

% ------------------------------------------------------------------------
% nonlinear residuals: const + lin*x + sum coef*x(i)*x(j) + s*f(c + a*x)
% ------------------------------------------------------------------------

function [L, const, bil, nlt, mnl] = buildResiduals(P)
NV = P.NVAR;
L = zeros(0, NV);
const = zeros(0, 1);
bil = zeros(0, 4);
nlt = {};
mnl = {};
k = 0;

% Little at a host
for a = 1:P.NA
    r = zeros(1, NV); r(col(P, 'Q', a)) = 1.0;
    k = k + 1; L(k, :) = r; const(k, 1) = 0.0;
    bil(end+1, :) = [k, col(P, 'Xa', a), col(P, 'W', a), -1.0]; %#ok<AGROW>
end

% Little at a task
for c = 1:P.NC
    r = zeros(1, NV); r(col(P, 'Qt', c)) = 1.0;
    k = k + 1; L(k, :) = r; const(k, 1) = 0.0;
    bil(end+1, :) = [k, col(P, 'Xc', c), col(P, 'R', c), -1.0]; %#ok<AGROW>
end

% busy threads of a callee, in thread-seconds
for c = 1:P.NC
    r = zeros(1, NV); r(col(P, 'BC', c)) = 1.0;
    k = k + 1; L(k, :) = r; const(k, 1) = 0.0;
    bil(end+1, :) = [k, col(P, 'Xc', c), sent(P, P.CALL_ENTRY(c)), -1.0]; %#ok<AGROW>
end

% busy threads of a reference task
for ri = 1:P.NR
    e = P.REF_ENTRY(ri);
    r = zeros(1, NV); r(col(P, 'BR', ri)) = 1.0;
    k = k + 1; L(k, :) = r; const(k, 1) = 0.0;
    bil(end+1, :) = [k, col(P, 'Xe', e), col(P, 'S', e), -1.0]; %#ok<AGROW>
end

% entry composition where the graph FORKS: E[max] under the closure
for e = 1:P.NE
    if isempty(P.BLOCKS_OF_ENTRY{e})
        continue
    end
    r = compositionRow(P, e, P.SEQ_ACTS_OF_ENTRY{e}, 'S');
    k = k + 1; L(k, :) = r; const(k, 1) = 0.0;
    for b = P.BLOCKS_OF_ENTRY{e}
        nb = numel(P.FORK_BRANCHES{b});
        A = zeros(nb, NV);
        for i = 1:nb
            for a = P.FORK_BRANCHES{b}{i}
                j = col(P, 'W', a);
                A(i, j) = A(i, j) + P.ACT_VISITS(a);
                for c = P.CALLS_OF_ACT{a}
                    j = col(P, 'R', c);
                    A(i, j) = A(i, j) + P.ACT_VISITS(a) * P.CALL_MEAN(c);
                end
            end
        end
        qb = P.FORK_QUORUM(b);
        mnl{end+1} = {k, @(m) lqn_nlp_fj_max_exp(m, qb), -1.0, zeros(nb, 1), A}; %#ok<AGROW>
    end
end

% host congestion: W(a)*G(h) = D(a)*(1 + Qbar(h,a))
for h = 1:P.NH
    if P.HOST_DELAY(h)
        continue
    end
    g = col(P, 'GH', P.GH_OF(h));
    for a = P.ACTS_OF_HOST{h}
        r = zeros(1, NV);
        terms = qbarHostTerms(P, h, a, -P.ACT_DEMAND(a));
        for q = 1:size(terms, 1)
            r(terms(q, 1)) = r(terms(q, 1)) + terms(q, 2);
        end
        k = k + 1; L(k, :) = r; const(k, 1) = -P.ACT_DEMAND(a);
        bil(end+1, :) = [k, col(P, 'W', a), g, 1.0]; %#ok<AGROW>
    end
end

% task congestion: R(c)*G(t) = S(e)*(1 + Qbar(t,c))
for c = 1:P.NC
    e = P.CALL_ENTRY(c);
    t = P.ENTRY_TASK(e);
    if P.TASK_DELAY(t)
        continue
    end
    r = zeros(1, NV); r(col(P, 'S', e)) = -1.0;
    k = k + 1; L(k, :) = r; const(k, 1) = 0.0;
    bil(end+1, :) = [k, col(P, 'R', c), col(P, 'GT', P.GT_OF(t)), 1.0]; %#ok<AGROW>
    terms = qbarTaskTerms(P, t, c, -1.0);
    for q = 1:size(terms, 1)
        bil(end+1, :) = [k, col(P, 'S', e), terms(q, 1), terms(q, 2)]; %#ok<AGROW>
    end
end

% the rate laws: G(i) = r_i(1 + delta_i*sum_j Q_j)
for h = P.QD_HOSTS
    r = zeros(1, NV); r(col(P, 'GH', P.GH_OF(h))) = 1.0;
    k = k + 1; L(k, :) = r; const(k, 1) = 0.0;
    [c0, arow] = qdArgHost(P, h);
    nlt{end+1} = {k, P.HOST_RATE{h}, -1.0, c0, arow}; %#ok<AGROW>
end
for t = P.QD_TASKS
    r = zeros(1, NV); r(col(P, 'GT', P.GT_OF(t))) = 1.0;
    k = k + 1; L(k, :) = r; const(k, 1) = 0.0;
    [c0, arow] = qdArgTask(P, t);
    nlt{end+1} = {k, P.TASK_RATE{t}, -1.0, c0, arow}; %#ok<AGROW>
end
end

% ------------------------------------------------------------------------
% evaluation
% ------------------------------------------------------------------------

function r = residuals(P, x)
r = P.RES_CONST + P.RES_LIN * x;
for q = 1:numel(P.BIL_K)
    k = P.BIL_K(q);
    r(k) = r(k) + P.BIL_C(q) * x(P.BIL_I(q)) * x(P.BIL_J(q));
end
u = P.NL_A * x + P.NL_C;
for i = 1:numel(P.NL_K)
    k = P.NL_K(i);
    r(k) = r(k) + P.NL_S(i) * real(P.NL_F{i}(u(i)));
end
for i = 1:numel(P.MNL_K)
    k = P.MNL_K(i);
    r(k) = r(k) + P.MNL_S(i) * real(P.MNL_F{i}(P.MNL_C{i} + P.MNL_A{i} * x));
end
end

function d = drate(f, n)
% derivative by COMPLEX STEP: exact to machine precision for an analytic f
d = imag(f(complex(n, 1e-20))) / 1e-20;
end

function J = jacobian(P, x)
J = P.RES_LIN;
for q = 1:numel(P.BIL_K)
    k = P.BIL_K(q); i = P.BIL_I(q); j = P.BIL_J(q); c = P.BIL_C(q);
    J(k, i) = J(k, i) + c * x(j);
    J(k, j) = J(k, j) + c * x(i);
end
u = P.NL_A * x + P.NL_C;
for i = 1:numel(P.NL_K)
    k = P.NL_K(i);
    J(k, :) = J(k, :) + P.NL_S(i) * drate(P.NL_F{i}, u(i)) * P.NL_A(i, :);
end
for i = 1:numel(P.MNL_K)
    k = P.MNL_K(i);
    A = P.MNL_A{i};
    J(k, :) = J(k, :) + P.MNL_S(i) * (lqn_nlp_mgrad(P.MNL_F{i}, P.MNL_C{i} + A * x) * A);
end
end

function o = objective(P, x)
r = residuals(P, x);
o = r' * r;
end

% ------------------------------------------------------------------------
% starting point
% ------------------------------------------------------------------------

function v = qdPopHost(P, Q, h)
v = 1.0 + P.HOST_DELTA(h) * sum(Q(P.ACTS_OF_HOST{h}));
end

function v = qdPopTask(P, Qt, t)
v = 1.0 + P.TASK_DELTA(t) * sum(Qt(P.CALLS_INTO_TASK{t}));
end

function v = qbarHost(P, Q, h, a)
pop = P.TASK_POP(P.ACT_TASK(a));
tot = sum(Q(P.ACTS_OF_HOST{h}));
own = sum(Q(P.SIBLING_ACTS{a}));
if ~isinf(pop) && pop > 0
    v = tot - own / pop;
else
    v = tot;
end
end

function v = qbarTask(P, Qt, t, c)
pop = P.TASK_POP(P.CALL_CALLER_TASK(c));
tot = sum(Qt(P.CALLS_INTO_TASK{t}));
own = sum(Qt(P.SIBLING_CALLS{c}));
if ~isinf(pop) && pop > 0
    v = tot - own / pop;
else
    v = tot;
end
end

function s = compose(P, acts, W, R)
s = 0.0;
for a = acts
    s = s + P.ACT_VISITS(a) * W(a);
    for c = P.CALLS_OF_ACT{a}
        s = s + P.ACT_VISITS(a) * P.CALL_MEAN(c) * R(c);
    end
end
end

function [W, S, SA, R, Xe, Xa, Xc] = sweep(P, Q, Qt)
% One pass of the QD-AMVA relations at the given queue lengths
W = zeros(P.NA, 1);
for h = 1:P.NH
    for a = P.ACTS_OF_HOST{h}
        if P.HOST_DELAY(h)
            W(a) = P.ACT_DEMAND(a);
        else
            W(a) = P.ACT_DEMAND(a) * (1.0 + qbarHost(P, Q, h, a)) ...
                / P.HOST_RATE{h}(qdPopHost(P, Q, h));
        end
    end
end
S = zeros(P.NE, 1);
SA = zeros(P.NE, 1);
R = zeros(P.NC, 1);
for e = P.ENTRY_ORDER
    SA(e) = compose(P, P.ACTS_OF_ENTRY{e}, W, R);
    if ~isempty(P.BLOCKS_OF_ENTRY{e})
        s = compose(P, P.SEQ_ACTS_OF_ENTRY{e}, W, R);
        for b = P.BLOCKS_OF_ENTRY{e}
            m = cellfun(@(br) compose(P, br, W, R), P.FORK_BRANCHES{b});
            s = s + lqn_nlp_fj_max_exp(m, P.FORK_QUORUM(b));
        end
        S(e) = s;
    else
        S(e) = SA(e);
    end
    t = P.ENTRY_TASK(e);
    for c = P.CALLS_INTO_ENTRY{e}
        if P.TASK_DELAY(t)
            R(c) = S(e);
        else
            R(c) = S(e) * (1.0 + qbarTask(P, Qt, t, c)) / P.TASK_RATE{t}(qdPopTask(P, Qt, t));
        end
    end
end
Xe = zeros(P.NE, 1);
Xa = zeros(P.NA, 1);
Xc = zeros(P.NC, 1);
for ri = 1:P.NR
    t = P.REF_TASKS(ri);
    e = P.REF_ENTRY(ri);
    cyc = P.TASK_THINK(t) + S(e);
    if cyc > 0
        Xe(e) = P.TASK_MULT(t) / cyc;
    end
end
for e = fliplr(P.ENTRY_ORDER)
    if ~P.TASK_ISREF(P.ENTRY_TASK(e))
        Xe(e) = sum(Xc(P.CALLS_INTO_ENTRY{e}));
    end
    for a = P.ACTS_OF_ENTRY{e}
        Xa(a) = P.ACT_VISITS(a) * Xe(e);
        for c = P.CALLS_OF_ACT{a}
            Xc(c) = P.CALL_MEAN(c) * Xa(a);
        end
    end
end
end

function x = initialPoint(P, warm)
% A point satisfying every LINEAR relation, after WARM fixed-point sweeps
if nargin < 2
    warm = 0;
end
warm = max(0, floor(warm));
Q = zeros(P.NA, 1);
Qt = zeros(P.NC, 1);
for it = 1:(warm + 1)
    [W, ~, ~, R, ~, Xa, Xc] = sweep(P, Q, Qt);
    Q = Xa .* W;
    Qt = Xc .* R;
end
[W, S, SA, R, Xe, Xa, Xc] = sweep(P, Q, Qt);

x = zeros(P.NVAR, 1);
x(P.OFFSET.Xe + (1:P.NE)) = Xe;
x(P.OFFSET.Xa + (1:P.NA)) = Xa;
x(P.OFFSET.Xc + (1:P.NC)) = Xc;
x(P.OFFSET.W + (1:P.NA)) = W;
x(P.OFFSET.S + (1:P.NE)) = S;
if P.NFORK > 0
    x(P.OFFSET.SA + (1:P.NE)) = SA;
end
x(P.OFFSET.R + (1:P.NC)) = R;
if warm > 0
    x(P.OFFSET.Q + (1:P.NA)) = Q;
    x(P.OFFSET.Qt + (1:P.NC)) = Qt;
end
for c = 1:P.NC
    x(col(P, 'BC', c)) = Xc(c) * SA(P.CALL_ENTRY(c));
end
for ri = 1:P.NR
    e = P.REF_ENTRY(ri);
    x(col(P, 'BR', ri)) = Xe(e) * S(e);
end
Qs = x(P.OFFSET.Q + (1:P.NA));
Qts = x(P.OFFSET.Qt + (1:P.NC));
for h = P.QD_HOSTS
    x(col(P, 'GH', P.GH_OF(h))) = P.HOST_RATE{h}(qdPopHost(P, Qs, h));
end
for t = P.QD_TASKS
    x(col(P, 'GT', P.GT_OF(t))) = P.TASK_RATE{t}(qdPopTask(P, Qts, t));
end
end

% ------------------------------------------------------------------------
% solve
% ------------------------------------------------------------------------

function dx = minNormStep(JF, rhs)
% minimum-norm least-squares solution, numpy lstsq semantics (rcond = eps*max(dim))
[U, Sg, V] = svd(JF, 'econ');
s = diag(Sg);
if isempty(s)
    dx = zeros(size(JF, 2), 1);
    return
end
tol = eps * max(size(JF)) * s(1);
keep = s > tol;
dx = V(:, keep) * ((U(:, keep)' * rhs) ./ s(keep));
end

function x = polish(P, x, iters)
% Newton on the square system [residuals; AEQ x - BEQ], keeping the best
% feasible point; the step is the minimum-norm least-squares one
if nargin < 3
    iters = 50;
end
best = x;
bobj = objective(P, x);
if isempty(x)
    scale = 1.0;
else
    scale = 1.0 + max(abs(x));
end
for it = 1:iters
    F = [residuals(P, x); P.AEQ * x - P.BEQ];
    JF = [jacobian(P, x); P.AEQ];
    dx = minNormStep(JF, -F);
    x = x + dx;
    if min(x) < -1e-6 * scale
        break
    end
    if ~isempty(P.AUB) && max(P.AUB * x - P.BUB) > 1e-6 * scale
        break
    end
    obj = objective(P, x);
    if obj < bobj
        best = x;
        bobj = obj;
    end
    if norm(dx) <= 1e-14 * (1.0 + norm(x))
        break
    end
end
x = max(best, 0.0);
end

function tf = solved(P, x)
% A root of the square system, feasible to the bounds and the inequalities
if isempty(x)
    scale = 1.0;
else
    scale = 1.0 + max(abs(x));
end
tf = false;
if ~isempty(x) && min(x) < -1e-9 * scale
    return
end
if ~isempty(P.AUB) && max(P.AUB * x - P.BUB) > 1e-7 * scale
    return
end
if ~isempty(P.AEQ) && max(abs(P.AEQ * x - P.BEQ)) > 1e-9 * scale
    return
end
if P.NRES > 0
    tf = max(abs(residuals(P, x))) <= 1e-10 * scale;
else
    tf = true;
end
end

function res = solve(P, warm, maxiter)
% Newton from an escalating warm-start ladder, then the LM fallback
if nargin < 2 || isempty(warm)
    warm = 0;
end
if nargin < 3 || isempty(maxiter)
    maxiter = 3000;
end
ladder = [max(0, floor(warm)), [5, 20, 100]];
ladder = [ladder(1), ladder([false, [5, 20, 100] > warm])];
bestX0 = [];
bestObj = Inf;
for w = ladder
    x0 = initialPoint(P, w);
    x = polish(P, x0);
    if solved(P, x)
        if w == 1
            plural = '';
        else
            plural = 's';
        end
        res = struct('x', x, 'message', sprintf(['Newton polish reached a feasible root ' ...
            'from %d warm sweep%s.'], w, plural), 'niter', 0, 'warm', w);
        return
    end
    obj = objective(P, x0);
    if obj < bestObj
        bestX0 = x0;
        bestObj = obj;
    end
end
res = lmFallback(P, bestX0, maxiter);
end

function [G, JG] = meritSystem(P, x)
viol = P.AUB * x - P.BUB;
act = viol > 0;
G = [residuals(P, x); P.AEQ * x - P.BEQ; max(0, viol)];
if nargout > 1
    Aact = P.AUB;
    Aact(~act, :) = 0;
    JG = [jacobian(P, x); P.AEQ; Aact];
end
end

function res = lmFallback(P, x0, maxiter)
% Projected Levenberg-Marquardt on phi = ||r||^2 + ||AEQ x-BEQ||^2 +
% ||max(0, AUB x-BUB)||^2 over x >= 0, then a Newton polish. Reached only
% when no rung of the warm-start ladder lands on a feasible root; python uses
% scipy's trust-constr there.
if nargin < 3 || isempty(maxiter)
    maxiter = 3000;
end
x = max(x0(:), 0);
[G, JG] = meritSystem(P, x);
phi = G' * G;
H = JG' * JG;
mu = 1e-3 * max(diag(H));
if ~(mu > 0)
    mu = 1e-3;
end
trace = phi;
it = 0;
while it < maxiter && phi > 1e-30
    it = it + 1;
    d = (H + mu * eye(P.NVAR)) \ (-(JG' * G));
    xn = max(x + d, 0);
    [Gn, JGn] = meritSystem(P, xn);
    phin = Gn' * Gn;
    if phin < phi
        x = xn; G = Gn; JG = JGn; phi = phin;
        H = JG' * JG;
        mu = mu / 3;
        trace(end+1) = phi; %#ok<AGROW>
    else
        mu = mu * 2;
    end
    if norm(d) <= 1e-14 * (1.0 + norm(x))
        break
    end
end
xlm = x;
x = polish(P, x);
res = struct('x', x, 'message', sprintf(['Newton polish after %d projected ' ...
    'Levenberg-Marquardt iterations (merit %.3e).'], it, phi), 'niter', it, ...
    'xlm', xlm, 'phi', trace);
end

% ========================================================================
% struct accessors
% ========================================================================

function G = graphOf(lqn)
n = lqn.nidx;
G = zeros(n, n);
g = full(lqn.graph);
m1 = min(n, size(g, 1));
m2 = min(n, size(g, 2));
G(1:m1, 1:m2) = g(1:m1, 1:m2);
end

function v = vecField(lqn, fname, idx, default)
v = default;
if isfield(lqn, fname) && ~isempty(lqn.(fname)) && idx <= numel(lqn.(fname))
    v = full(lqn.(fname)(idx));
end
end

function m = multOf(lqn, idx)
m = vecField(lqn, 'mult', idx, NaN);
end

function m = effMult(lqn, idx)
% Servers that can ACTUALLY be busy: lsn.maxmult, else the declared count
mm = vecField(lqn, 'maxmult', idx, NaN);
if isnan(mm) || mm <= 0
    m = multOf(lqn, idx);
else
    m = mm;
end
end

function tf = isInfStation(lqn, idx)
tf = isinf(multOf(lqn, idx)) || vecField(lqn, 'sched', idx, NaN) == SchedStrategy.INF;
end

function tf = isRef(lqn, tidx)
tf = logical(vecField(lqn, 'isref', tidx, 0));
end

function ct = callTypeOf(lqn, cidx)
ct = vecField(lqn, 'calltype', cidx, CallType.SYNC);
end

function p = parentOf(lqn, idx)
p = vecField(lqn, 'parent', idx, 0);
end

function d = hostDemand(lqn, aidx)
d = 0.0;
if ~isfield(lqn, 'hostdem') || aidx > numel(lqn.hostdem)
    return
end
h = lqn.hostdem{aidx};
if isempty(h)
    return
end
if isnumeric(h)
    d = double(h);
else
    d = h.getMean();
end
if isnan(d)
    d = 0.0;
end
end

function eidx = entryOfActivity(lqn, aidx)
% the first entry whose activity block contains the activity
eidx = 0;
tidx = parentOf(lqn, aidx);
if tidx < 1 || tidx > numel(lqn.entriesof)
    return
end
for e = lqn.entriesof{tidx}
    if any(lqn.actsof{e} == aidx)
        eidx = e;
        return
    end
end
end

function nm = elemName(lqn, idx)
if idx >= 1 && idx <= numel(lqn.names) && ~isempty(lqn.names{idx})
    nm = lqn.names{idx};
else
    nm = sprintf('#%d', idx);
end
end

function nm = callName(lqn, cidx)
% 'act=>entry' for every call type, as python names them; lqn.callnames spells
% an asynchronous call 'act->entry', which would make the label depend on type
nm = sprintf('%s=>%s', elemName(lqn, lqn.callpair(cidx, 1)), elemName(lqn, lqn.callpair(cidx, 2)));
end
