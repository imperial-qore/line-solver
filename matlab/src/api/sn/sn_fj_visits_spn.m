function [nodevisits, visits, status] = sn_fj_visits_spn(sn, method)
% SN_FJ_VISITS_SPN Fork-join visits from an auxiliary single-token Petri net
%
% [NODEVISITS, VISITS, STATUS] = SN_FJ_VISITS_SPN(SN) builds, for each chain,
% one net per closed set of parent states, carrying ONE parent token. The net
% follows a single job through the fork-join structure, so its place
% throughputs, read against the reference station, ARE the visits per parent
% cycle:
%
%   - a Place per (node, class); a routing probability is a mode rate
%   - a Fork is a Transition with one mode per fan-out REALISATION (which
%     branches fire, how many tasks each link carries); the mode also drops a
%     ticket naming the realisation
%   - siblings reaching the Join, in whatever class, wait in ONE place; the
%     Join consumes the ticket together with every sibling that realisation
%     emitted and releases the parent in the class it had at the Fork
%   - a quorum join is modelled as waiting for all siblings: the stragglers
%     still visit their stations, and a visit count does not depend on when
%     the join fires. A realisation emitting fewer siblings than the quorum
%     has no Join mode, so the net deadlocks and the chain says so
%   - a fork that no join closes: every sibling but one is absorbed at the Sink
%   - siblings move ONE AT A TIME under a control place, which keeps the state
%     space to a walker plus counters instead of every interleaving
%   - a class with a spawn (sn.classspawn) emits, on each departure from a
%     station, a token of the spawned class there. The spawned token walks
%     first; the trigger's continuation waits in a deferred place until every
%     surplus token has died, at the Sink or at a node it cannot leave (the
%     phase-2 end of LQN2QN), so the net stays finite while the spawned token
%     stands in for its trigger at a Join. A reply signal needs nothing: it is
%     routed in the chain of the call it answers
%
% Unlike the mean-flow rule (every visited station carries 1) this is exact
% under routing choices, loops and bypasses inside a branch, partial forks,
% random and per-link task counts, nesting and class switching.
%
% METHOD selects how the net is solved. 'marking' (default) enumerates the
% markings of the net and solves that chain with ctmc_solve. 'ctmc' hands the
% same net to SolverCTMC, which carries the enabling state of every transition
% beside the marking: the same visits, at many times the states (3212 against
% 119 on a random two-link fork), kept as a cross-check.
%
% Returns:
%   nodevisits - cell(1,nchains) of (nnodes x nclasses): ARRIVALS at each node
%                per parent cycle (a Join carries its task inflow)
%   visits     - cell(1,nchains) of (nstateful x nclasses): DEPARTURES per
%                parent cycle (a Join releases one parent)
%   status     - cell(1,nchains): 'ok', 'empty', or the reason the net of the
%                chain could not be solved
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2 || isempty(method)
    method = 'marking';
end
I = sn.nnodes;
K = sn.nclasses;
nchains = sn.nchains;
refstatchain = sn_get_refstat_chain(sn, sn.inchain);
rt = full(sn.rtnodes);
% a spawn fires on a SERVICE completion, so only at a station
spawn = -ones(K, 1);
if isfield(sn, 'classspawn') && ~isempty(sn.classspawn)
    spawn(1:numel(sn.classspawn)) = sn.classspawn(:); % 0-based, -1 none
end
isst = sn.nodeToStation(:)' > 0;

nodevisits = cell(1, nchains);
visits = cell(1, nchains);
status = cell(1, nchains);
for c = 1:nchains
    inchain = sn.inchain{c};
    nv = zeros(I, K);
    dep = zeros(I, K);
    status{c} = 'ok';
    anchor = sn.stationToNode(refstatchain(c));
    % one net per closed set of parent states: under parent-class release a
    % chain can split into classes that never exchange a parent
    covered = false(I, K);
    comps = {};
    for r = inchain(:)'
        x = [sn.stationToNode(sn.refstat(r)), r];
        if covered(x(1), x(2)) || sum(rt((x(1)-1)*K + x(2), :)) <= 0
            continue
        end
        seen = component(sn, rt, x, spawn, isst);
        fresh = seen & ~covered;
        w = 0;
        for q = inchain(:)'
            if fresh(sn.stationToNode(sn.refstat(q)), q) && isfinite(sn.njobs(q))
                w = w + sn.njobs(q);
            end
        end
        covered = covered | seen;
        comps{end+1} = struct('start', x, 'seen', seen, 'w', w); %#ok<AGROW>
    end
    if ~isempty(comps) && all(isfinite(sn.njobs(inchain))) && sum(sn.njobs(inchain)) <= 0
        % a closed chain with no job of its own (one fed only by classspawn)
        % has no parent to follow; its spawner's net walks it
        comps = {};
    end
    if isempty(comps)
        status{c} = 'empty';
    else
        wtot = sum(cellfun(@(s) s.w, comps));
        for k = 1:length(comps)
            if wtot > 0 && comps{k}.w <= 0
                continue % no job starts here: its share is zero
            end
            [nvk, depk, st] = solve_component(sn, rt, comps{k}.start, comps{k}.seen, anchor, inchain, method, spawn, isst);
            if ~strcmp(st, 'ok')
                status{c} = st;
                nv = zeros(I, K);
                dep = zeros(I, K);
                break
            end
            if wtot > 0
                share = comps{k}.w / wtot;
            else
                share = 1 / length(comps);
            end
            nv = nv + share * nvk;
            dep = dep + share * depk;
        end
    end
    nodevisits{c} = nv;
    visits{c} = dep(sn.statefulToNode, :);
end
end

function seen = component(sn, rt, start, spawn, isst)
% States (node, class) a parent token starting at START, and the tokens it
% spawns, can occupy
I = sn.nnodes;
K = sn.nclasses;
seen = false(I, K);
todo = start;
while ~isempty(todo)
    x = todo(end, :);
    todo(end, :) = [];
    if seen(x(1), x(2))
        continue
    end
    seen(x(1), x(2)) = true;
    for y = find(rt((x(1)-1)*K + x(2), :) > 0)
        todo(end+1, :) = [ceil(y / K), y - (ceil(y / K) - 1) * K]; %#ok<AGROW>
    end
    if spawn(x(2)) >= 0 && isst(x(1))
        todo(end+1, :) = [x(1), spawn(x(2)) + 1]; %#ok<AGROW>
    end
    if sn.nodetype(x(1)) == NodeType.Fork % the parent reappears at the Join in ITS class
        for jn = find(sn.fj(x(1), :) > 0)
            todo(end+1, :) = [jn, x(2)]; %#ok<AGROW>
        end
    end
end
end

function d = link_dist(sn, f, r, j)
% [ntasks, prob] rows for the link Fork f -> node j in class r
n = 1;
pr = 1.0;
base = [];
if ~isempty(sn.nodeparam) && length(sn.nodeparam) >= f && isstruct(sn.nodeparam{f})
    p = sn.nodeparam{f};
    if isfield(p, 'fanOutDist') && ~isempty(p.fanOutDist) && ~isempty(p.fanOutDist{j, r})
        dist = p.fanOutDist{j, r};
        pv = dist.getParam(1).paramValue;
        xv = dist.getParam(2).paramValue;
        keep = pv > 0;
        base = [round(xv(keep(:)')'), pv(keep(:)')'];
    elseif isfield(p, 'fanOutLink') && ~isempty(p.fanOutLink)
        n = round(p.fanOutLink(j, r));
    elseif isfield(p, 'fanOut') && ~isempty(p.fanOut)
        n = round(p.fanOut);
    end
    if isfield(p, 'fanOutProb') && ~isempty(p.fanOutProb)
        pr = p.fanOutProb(j, r);
    end
end
if isempty(base)
    base = [n, 1.0];
end
base(:, 2) = base(:, 2) * pr;
if pr < 1.0
    base(end+1, :) = [0, 1.0 - pr];
end
[u, ~, ic] = unique(base(:, 1));
d = [u, accumarray(ic, base(:, 2))];
end

function [nv, dep, status] = solve_component(sn, rt, start, seen, anchor, inchain, method, spawn, isst)
I = sn.nnodes;
K = sn.nclasses;
nv = zeros(I, K);
dep = zeros(I, K);
status = 'ok';
isjoin = @(i) sn.nodetype(i) == NodeType.Join;
    function s = inname(i, r)
        if isjoin(i)
            s = sprintf('A%d_%d', i, r);
        else
            s = sprintf('N%d_%d', i, r);
        end
    end
    function s = outname(i, r)
        if isjoin(i)
            s = sprintf('O%d_%d', i, r);
        else
            s = sprintf('N%d_%d', i, r);
        end
    end
placeNames = {};
    function addPlace(name)
        if ~any(strcmp(placeNames, name))
            placeNames{end+1} = name;
        end
    end
% a transition is struct(name, modes); a mode is struct(rate, ins, outs, inh)
% with ins/outs cell rows {placeName, count}
trans = {};
tickets = {}; % rows {joinNode, ticketName, ntot, class}
pend = {};    % rows {pendingName, targetName}
defer = {};   % rows {deferredName, targetName}: continuations of a spawn
kill = false;
[si, sr] = find(seen);
states = sortrows([si, sr]);
for s = 1:size(states, 1)
    addPlace(inname(states(s, 1), states(s, 2)));
    addPlace(outname(states(s, 1), states(s, 2)));
end
mkmode = @(rate, ins, outs, inh) struct('rate', rate, 'ins', {ins}, 'outs', {outs}, 'inh', inh);
for s = 1:size(states, 1)
    i = states(s, 1);
    r = states(s, 2);
    ys = find(rt((i-1)*K + r, :) > 0);
    dj = ceil(ys / K);
    ds = ys - (dj - 1) * K;
    dp = rt((i-1)*K + r, ys);
    if isjoin(i) % an arrival in class r joins the common waiting place
        addPlace(sprintf('W%d', i));
        addPlace('Ctl');
        trans{end+1} = struct('name', sprintf('TA%d_%d', i, r), 'modes', ...
            {{mkmode(1.0, {inname(i, r), 1}, {sprintf('W%d', i), 1; 'Ctl', 1}, false)}}); %#ok<AGROW>
    end
    if sn.nodetype(i) ~= NodeType.Fork
        if ~isempty(ys) && spawn(r) >= 0 && isst(i)
            % the spawned token walks; the continuation is deferred until the
            % surplus token it adds (Kill) has died
            sp = inname(i, spawn(r) + 1);
            addPlace('Kill');
            kill = true;
            modes = cell(1, length(ys));
            for k = 1:length(ys)
                tgt = inname(dj(k), ds(k));
                dn = ['D', tgt];
                addPlace(dn);
                if isempty(defer) || ~any(strcmp(defer(:, 1), dn))
                    defer(end+1, :) = {dn, tgt}; %#ok<AGROW>
                end
                modes{k} = mkmode(dp(k), {outname(i, r), 1}, {sp, 1; dn, 1; 'Kill', 1}, false);
            end
            trans{end+1} = struct('name', ['T', outname(i, r)], 'modes', {modes}); %#ok<AGROW>
        elseif ~isempty(ys)
            modes = cell(1, length(ys));
            for k = 1:length(ys)
                % inh marks the Sink's wrap to the Source, held back while a
                % sibling of a join-less fork is still to be absorbed
                modes{k} = mkmode(dp(k), {outname(i, r), 1}, {inname(dj(k), ds(k)), 1}, sn.nodetype(i) == NodeType.Sink);
            end
            trans{end+1} = struct('name', ['T', outname(i, r)], 'modes', {modes}); %#ok<AGROW>
        end
        continue
    end
    jn = find(sn.fj(i, :) > 0);
    if length(jn) > 1
        status = 'fork with several joins';
        return
    end
    dists = cell(1, length(ys));
    sizes = zeros(1, length(ys));
    for k = 1:length(ys)
        dists{k} = link_dist(sn, i, r, dj(k));
        sizes(k) = size(dists{k}, 1);
    end
    modes = {};
    nreal = prod(sizes);
    for q = 0:(nreal - 1)
        % the q-th realisation: one (count, prob) row per link
        rem_ = q;
        prob = 1.0;
        ntot = 0;
        outs = cell(0, 2);
        for k = 1:length(ys)
            row = mod(rem_, sizes(k)) + 1;
            rem_ = floor(rem_ / sizes(k));
            n = dists{k}(row, 1);
            prob = prob * dists{k}(row, 2);
            ntot = ntot + n;
            if n > 0
                % CONTROL: siblings wait in a pending place and move one at a
                % time (Ctl + tokens in motion = 1)
                tgt = inname(dj(k), ds(k));
                pn = ['P', tgt];
                addPlace(pn);
                outs(end+1, :) = {pn, n}; %#ok<AGROW>
                if isempty(pend) || ~any(strcmp(pend(:, 1), pn))
                    pend(end+1, :) = {pn, tgt}; %#ok<AGROW>
                end
            end
        end
        addPlace('Ctl');
        outs(end+1, :) = {'Ctl', 1}; %#ok<AGROW>
        if ~isempty(jn)
            tk = sprintf('K%d_%d_%d', i, r, q);
            addPlace(tk);
            tickets(end+1, :) = {jn(1), tk, ntot, r}; %#ok<AGROW>
            outs(end+1, :) = {tk, 1}; %#ok<AGROW>
        elseif ntot > 1
            % no join closes this fork: all siblings but one die at the Sink
            addPlace('Kill');
            kill = true;
            outs(end+1, :) = {'Kill', ntot - 1}; %#ok<AGROW>
        end
        if prob > 0
            modes{end+1} = mkmode(prob, {outname(i, r), 1}, outs, false); %#ok<AGROW>
        end
    end
    trans{end+1} = struct('name', ['T', outname(i, r)], 'modes', {modes}); %#ok<AGROW>
end
if ~isempty(tickets)
    for jnode = unique(cell2mat(tickets(:, 1)))'
        addPlace(sprintf('W%d', jnode));
        modes = {};
        for t = find(cell2mat(tickets(:, 1)) == jnode)'
            ntot = tickets{t, 3};
            r = tickets{t, 4};
            req = -1;
            if ~isempty(sn.nodeparam) && isstruct(sn.nodeparam{jnode}) && isfield(sn.nodeparam{jnode}, 'joinRequired') ...
                    && ~isempty(sn.nodeparam{jnode}.joinRequired) && ~isempty(sn.nodeparam{jnode}.joinRequired{r})
                req = sn.nodeparam{jnode}.joinRequired{r};
            end
            if ntot < max(req, 1) % the join can never fire on this realisation
                continue
            end
            addPlace(sprintf('O%d_%d', jnode, r));
            modes{end+1} = mkmode(1.0, {tickets{t, 2}, 1; 'Ctl', 1; sprintf('W%d', jnode), ntot}, ...
                {sprintf('O%d_%d', jnode, r), 1}, false); %#ok<AGROW>
        end
        trans{end+1} = struct('name', sprintf('TJ%d', jnode), 'modes', {modes}); %#ok<AGROW>
    end
end
if kill
    % a surplus token dies at the Sink or at a node it cannot leave
    isend = false(size(states, 1), 1);
    for s = 1:size(states, 1)
        nt = sn.nodetype(states(s, 1));
        isend(s) = nt == NodeType.Sink || (nt ~= NodeType.Fork && nt ~= NodeType.Join ...
            && sum(rt((states(s, 1)-1)*K + states(s, 2), :)) <= 0);
    end
    ends = states(isend, :);
    if isempty(ends)
        status = 'surplus tokens with no Sink or end node to die at';
        return
    end
    addPlace('Ctl');
    modes = cell(1, size(ends, 1));
    for k = 1:size(ends, 1)
        modes{k} = mkmode(1.0, {outname(ends(k, 1), ends(k, 2)), 1; 'Kill', 1}, {'Ctl', 1}, false);
    end
    trans{end+1} = struct('name', 'TKill', 'modes', {modes});
end
for k = 1:size(pend, 1)
    trans{end+1} = struct('name', ['TP', pend{k, 1}], 'modes', ...
        {{mkmode(1.0, {pend{k, 1}, 1; 'Ctl', 1}, {pend{k, 2}, 1}, false)}}); %#ok<AGROW>
end
for k = 1:size(defer, 1)
    trans{end+1} = struct('name', ['T', defer{k, 1}], 'modes', ...
        {{mkmode(1.0, {defer{k, 1}, 1; 'Ctl', 1}, {defer{k, 2}, 1}, true)}}); %#ok<AGROW>
end

startName = outname(start(1), start(2));
if ~strcmp(method, 'ctmc')
    [names, tput, status] = token_game(trans, placeNames, startName, kill);
    if ~strcmp(status, 'ok')
        return
    end
else
% build the net
model = Network('fj_spn_aux');
pl = containers.Map();
for k = 1:length(placeNames)
    pl(placeNames{k}) = Place(model, placeNames{k});
end
jobclass = ClosedClass(model, 'Tok', 1, pl(startName));
arcs = cell(0, 2); % {from, to} node handles
for t = 1:length(trans)
    if isempty(trans{t}.modes)
        continue
    end
    T = Transition(model, trans{t}.name);
    for k = 1:length(trans{t}.modes)
        md = trans{t}.modes{k};
        mode = T.addMode(sprintf('m%d', k));
        T.setDistribution(mode, Exp(md.rate));
        for a = 1:size(md.ins, 1)
            T.setEnablingConditions(mode, jobclass, pl(md.ins{a, 1}), md.ins{a, 2});
            T.setFiringOutcome(mode, jobclass, pl(md.ins{a, 1}), -md.ins{a, 2});
            arcs(end+1, :) = {pl(md.ins{a, 1}), T}; %#ok<AGROW>
        end
        if md.inh && kill
            T.setInhibitingConditions(mode, jobclass, pl('Kill'), 1);
            arcs(end+1, :) = {pl('Kill'), T}; %#ok<AGROW>
        end
        for b = 1:size(md.outs, 1)
            T.setFiringOutcome(mode, jobclass, pl(md.outs{b, 1}), md.outs{b, 2});
            arcs(end+1, :) = {T, pl(md.outs{b, 1})}; %#ok<AGROW>
        end
    end
end
R = model.initRoutingMatrix();
for a = 1:size(arcs, 1)
    R{1,1}(arcs{a, 1}, arcs{a, 2}) = 1;
end
model.link(R);
for k = 1:length(placeNames)
    pl(placeNames{k}).setState(double(strcmp(placeNames{k}, startName)));
end

try
    options = SolverCTMC.defaultOptions;
    options.verbose = 0;
    avg = SolverCTMC(model, options).getAvgTable();
catch ME
    status = sprintf('%s', ME.message);
    return
end
names = string(avg.Station);
tput = avg.Tput;
end
    function v = tp(name)
        row = find(names == name, 1);
        if isempty(row)
            v = 0;
        else
            v = tput(row);
        end
    end
ref = 0;
for r = inchain(:)'
    if seen(anchor, r)
        ref = ref + tp(outname(anchor, r));
    end
end
if ~isfinite(ref) || ref < 1e-12
    status = 'deadlock';
    return
end
for s = 1:size(states, 1)
    i = states(s, 1);
    r = states(s, 2);
    nv(i, r) = tp(inname(i, r)) / ref;
    dep(i, r) = tp(outname(i, r)) / ref;
end
end

function [names, tput, status] = token_game(trans, placeNames, startName, kill)
% Stationary place throughputs of the net, from its marking graph.
names = string(placeNames(:));
P = length(placeNames);
tput = zeros(P, 1);
status = 'ok';
maxstates = 10000;
rate = []; In = zeros(0, P); Out = zeros(0, P); inh = [];
for t = 1:length(trans)
    for k = 1:length(trans{t}.modes)
        md = trans{t}.modes{k};
        if md.rate <= 0
            continue
        end
        vin = zeros(1, P); vout = zeros(1, P);
        for a = 1:size(md.ins, 1)
            j = find(names == md.ins{a, 1}, 1);
            vin(j) = vin(j) + md.ins{a, 2};
        end
        for b = 1:size(md.outs, 1)
            j = find(names == md.outs{b, 1}, 1);
            vout(j) = vout(j) + md.outs{b, 2};
        end
        rate(end+1, 1) = md.rate; %#ok<AGROW>
        In(end+1, :) = vin; %#ok<AGROW>
        Out(end+1, :) = vout; %#ok<AGROW>
        inh(end+1, 1) = md.inh && kill; %#ok<AGROW>
    end
end
kidx = find(names == "Kill", 1);
M = zeros(64, P);
M(1, names == startName) = 1;
n = 1;
edges = zeros(0, 3); % from, to, mode
h = 1;
while h <= n
    mk = M(h, :);
    for q = 1:length(rate)
        if inh(q) && mk(kidx) >= 1
            continue
        end
        if any(mk < In(q, :))
            continue
        end
        nx = mk - In(q, :) + Out(q, :);
        [found, at] = ismember(nx, M(1:n, :), 'rows');
        if ~found
            if n >= maxstates
                status = sprintf('more than %d markings (unbounded net?)', maxstates);
                return
            end
            n = n + 1;
            if n > size(M, 1)
                M(2*size(M, 1), P) = 0;
            end
            M(n, :) = nx;
            at = n;
        end
        edges(end+1, :) = [h, at, q]; %#ok<AGROW>
    end
    h = h + 1;
end
Q = zeros(n, n);
for e = 1:size(edges, 1)
    a = edges(e, 1); b = edges(e, 2); r = rate(edges(e, 3));
    Q(a, b) = Q(a, b) + r;
    Q(a, a) = Q(a, a) - r;
end
if any(diag(Q) == 0)
    % A dead marking is absorbing, so the chain has no unique stationary
    % vector and ctmc_solve refuses it. The token starts in marking 1, so the
    % limit from there is the one meant: a chain that always dies gives zero
    % throughput everywhere and the caller reports 'deadlock'.
    pi0 = zeros(1, n);
    pi0(1) = 1;
    pie = ctmc_solve_reducible(Q, pi0);
else
    pie = ctmc_solve(Q);
end
for e = 1:size(edges, 1)
    tput = tput + pie(edges(e, 1)) * rate(edges(e, 3)) * In(edges(e, 3), :)';
end
end
