function lowered = lal_mam_lower(comp)
% LOWERED = LAL_MAM_LOWER(COMP) lower an embedded LINE network to the agents SolverMAM reads
%
% MATLAB port of line_solver.lal.mam_lowering.lower. SolverMAM's composition
% methods (finite and infinite QBDs, Jackson, parallel QBDs, the source
% decomposition and marked thinning) recognize a level agent whose states
% count the jobs of a queue, and source agents whose states are the phases
% of a MAP or MMAP. An embedded Network is lowered to exactly those agents
% (LALRecords) when its structure allows it, so that the matrix-analytic
% methods solve the network itself rather than its truncated enumeration:
%   * every station is a Queue visited by ONE open class, with exponential
%     service on c servers, or phase-type service on one server (a separate
%     service clock whose completions are the departures), FCFS, LCFS, SIRO
%     or PS scheduling, and an infinite or finite capacity;
%   * a finite capacity under LINE's DROP rule loses the arriving job, a
%     self-event of the full queue; under a blocking rule the arrival is
%     blocked;
%   * routing is sn.rtnodes between Queue nodes and to a Sink, with no class
%     switching; a Source contributes its Exp, MAP/PH or marked-MAP arrival
%     process, each class going to a single queue;
%   * hand agents may inject arrivals of a queue's class; a hand observer of a
%     node event is not lowered.
% The lowered transitions keep route-specific names (Q.to_Q2, Q.out), so the
% raw rows stay distinct per route, which getQueueTable needs; LOWERED
% carries in lalLabels_ the map 'agent.action' -> node-event label
% (Q.DEP[Jobs], the service clock's phase moves as Q.PHASE[Jobs], a Source's
% emissions as Src.DEP[cls]) used to present the action table as SolverCTMC
% does. A network outside this structure is refused by name
% (LINE:unsupported:Model) and SolverCTMC remains the method for it. COMP
% itself is returned when it embeds no model.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if isempty(comp.embedded)
    lowered = comp;
    return
end
if ~isempty(comp.ext_syncs)
    refuse('a hand agent observes or gates a node event; only injected arrivals are lowered.');
end
if numel(comp.embedded) ~= 1
    refuse('it embeds more than one LINE model.');
end
part = comp.embedded{1};
if ~isa(part, 'EmbeddedNetwork')
    refuse(sprintf('a %s has no queue structure for the matrix-analytic methods.', class(part)));
end
[agents, syncs, relabel] = lower_network(part, comp);
lowered = Composition(comp.agents{:}, agents{:});
kept = comp.syncs;
injection = arrayfun(@(s) any(cellfun(@(n) strcmp(n.part, part.name), s.nodes)), kept);
lowered.setLowered_(comp, [kept(~injection), syncs], comp.min_syncs, comp.hidden, comp.rewards, relabel);
end

function refuse(message)
error('LINE:unsupported:Model', 'SolverMAM cannot lower the embedded network: %s', message);
end

function [agents, syncs, relabel] = lower_network(part, comp)
network = part.network;
sn = network.getStruct();
K = sn.nclasses;
names = reshape(sn.nodenames, 1, []);
cnames = reshape(sn.classnames, 1, []);
nodes = network.getNodes();
classes = network.getClasses();
if any(isfinite(sn.njobs(:)))
    refuse('it has a closed class.');
end
rt = full(sn.rtnodes);
nn = numel(nodes);
isQueue = false(1, nn); isSource = false(1, nn);
for ind = 1:nn
    node = nodes{ind};
    if isa(node, 'Queue')
        isQueue(ind) = true;
    elseif isa(node, 'Source')
        isSource(ind) = true;
    elseif ~isa(node, 'Sink')
        refuse(sprintf('node %s is a %s; only Source, Queue and Sink are lowered.', names{ind}, class(node)));
    end
end
queues = find(isQueue);
if isempty(queues)
    refuse('it has no Queue node.');
end
% the class of each queue, from the routing that reaches it
visits = cell(1, nn);
for i = 1:nn
    for r = 1:K
        for j = queues
            for s = 1:K
                if rt((i-1)*K + r, (j-1)*K + s) > 0
                    if r ~= s
                        refuse('it switches class.');
                    end
                    visits{j} = union(visits{j}, s);
                end
            end
        end
    end
end
injected = cell(1, nn);
for k = 1:numel(comp.syncs)
    sy = comp.syncs(k);
    for n = 1:numel(sy.nodes)
        if ~strcmp(sy.nodes{n}.part, part.name)
            continue
        end
        key = sy.nodes{n}.key;
        if key.event ~= EventType.ARV
            refuse(sprintf('%s is injected, but only arrivals are.', key.label()));
        end
        q = find(strcmp(names, key.node), 1);
        if isempty(q)
            refuse(sprintf('%s is injected, but %s has no node %s.', key.label(), part.name, key.node));
        end
        if ~isQueue(q)
            refuse(sprintf('%s is injected, but only queues are lowered.', key.node));
        end
        if isempty(key.index)
            refuse(sprintf('%s is injected without a class; name the class of the arrival.', key.label()));
        end
        r = find(strcmp(cnames, key.index), 1);
        if isempty(r)
            refuse(sprintf('%s is injected, but %s has no class %s.', key.label(), part.name, key.index));
        end
        visits{q} = union(visits{q}, r);
        injected{q}{end+1} = struct('active', sy.active);
    end
end
qclass = zeros(1, nn);
for q = 1:nn
    if isempty(visits{q}) && ~isQueue(q)
        continue
    end
    if numel(visits{q}) ~= 1
        refuse(sprintf('queue %s is visited by %d classes; each queue must serve one class.', names{q}, numel(visits{q})));
    end
    qclass(q) = visits{q};
end

arrivals = cell(1, nn);
routes = cell(1, nn);   % struct array label / prob / dest (0 = leaves the network)
for q = queues
    r = qclass(q);
    out = struct('label', {}, 'prob', {}, 'dest', {});
    for j = 1:nn
        p = rt((q-1)*K + r, (j-1)*K + r);
        if p <= 0
            continue
        end
        if isQueue(j)
            out(end+1) = struct('label', ['to_' names{j}], 'prob', p, 'dest', j); %#ok<AGROW>
            arrivals{j}{end+1} = ['from_' names{q}];
        elseif isa(nodes{j}, 'Sink')
            o = find(strcmp({out.label}, 'out'), 1);
            if isempty(o)
                out(end+1) = struct('label', 'out', 'prob', p, 'dest', 0); %#ok<AGROW>
            else
                out(o).prob = out(o).prob + p;
            end
        else
            refuse(sprintf('queue %s routes to %s.', names{q}, names{j}));
        end
    end
    if isempty(out)
        out = struct('label', 'out', 'prob', 1.0, 'dest', 0);
    end
    routes{q} = out;
end
for q = 1:nn
    for k = 1:numel(injected{q})
        arrivals{q}{end+1} = sprintf('in%d', k - 1);
    end
end
for s = find(isSource)
    node = nodes{s};
    for r = 1:K
        dests = queues(arrayfun(@(j) rt((s-1)*K + r, (j-1)*K + r) > 0, queues));
        if isempty(dests) || ~emits(node, r)
            continue
        end
        if numel(dests) ~= 1 || abs(rt((s-1)*K + r, (dests(1)-1)*K + r) - 1.0) > 1e-12
            refuse(sprintf('source %s splits class %s over several queues.', names{s}, cnames{r}));
        end
        arrivals{dests(1)}{end+1} = sprintf('src_%s_%s', names{s}, cnames{r});
    end
end

agents = {};
syncs = struct('active', {}, 'passives', {}, 'nodes', {});
relabel = containers.Map('KeyType', 'char', 'ValueType', 'char');
for q = queues
    node = nodes{q};
    r = qclass(q);
    ist = sn.nodeToStation(q);
    qname = names{q}; cname = cnames{r};
    sched = upper(SchedStrategy.toText(sn.sched(ist)));
    if ~any(strcmp(sched, {'FCFS', 'LCFS', 'SIRO', 'PS'}))
        refuse(sprintf('queue %s uses %s scheduling.', qname, sched));
    end
    servers = sn.nservers(ist);
    if ~isfinite(servers)
        refuse(sprintf('queue %s has infinitely many servers.', qname));
    end
    cap = sn.cap(ist);
    if isfinite(cap), capacity = cap; else, capacity = []; end
    dist = node.getService(classes{r});
    initial = 0;
    isf = sn.nodeToStateful(q);
    if iscell(sn.state) && numel(sn.state) >= isf && ~isempty(sn.state{isf})
        ni = State.toMarginal(sn, q, sn.state{isf});
        initial = round(ni(1));
    end
    out = routes{q};
    routeCell = [reshape({out.label}, [], 1), reshape(num2cell([out.prob]), [], 1)];
    routeLabels = {out.label};
    dep = sprintf('%s.DEP[%s]', qname, cname);
    myArrivals = arrivals{q};
    if isempty(myArrivals), myArrivals = {}; end
    if isa(dist, 'Exp')
        agent = LALRecords.queue(qname, 'capacity', capacity, 'serviceRate', dist.getRate(), 'servers', servers, ...
            'arrivals', myArrivals, 'departures', routeCell, 'initial', initial);
    elseif ~lal_mam_marked_law(dist) && (isa(dist, 'PH') || ismethod(dist, 'getInitProb'))
        if servers ~= 1
            refuse(sprintf('queue %s has phase-type service on %d servers.', qname, servers));
        end
        alpha = reshape(dist.getInitProb(), 1, []);
        T = full(double(dist.D(0)));
        clock = LALRecords.phService([qname '_service'], alpha, T, 'completion', routeCell);
        inputs = cellfun(@(a) ['svc_' a], routeLabels, 'UniformOutput', false);
        ct = clock.getTransitions();
        hasPhase = any(strcmp({ct.action}, '_phase'));
        if hasPhase, servicePhase = 'svc_phase'; else, servicePhase = []; end
        agent = LALRecords.queue(qname, 'capacity', capacity, 'serviceRate', [], 'arrivals', myArrivals, ...
            'initial', initial, 'serviceInputs', inputs, 'servicePhase', servicePhase);
        for k = 1:numel(ct)
            if any(strcmp(routeLabels, ct(k).action))
                relabel([clock.name '.' ct(k).action]) = dep;
            else
                relabel([clock.name '.' ct(k).action]) = sprintf('%s.PHASE[%s]', qname, cname);
            end
        end
        agents{end+1} = clock; %#ok<AGROW>
        for k = 1:numel(out)
            passives = {[qname '.svc_' out(k).label]};
            if out(k).dest > 0
                passives{end+1} = [names{out(k).dest} '.from_' qname]; %#ok<AGROW>
            end
            syncs(end+1) = struct('active', [clock.name '.' out(k).label], 'passives', {passives}, 'nodes', {{}}); %#ok<AGROW>
        end
        if hasPhase
            syncs(end+1) = struct('active', [clock.name '._phase'], 'passives', {{[qname '.svc_phase']}}, 'nodes', {{}}); %#ok<AGROW>
        end
    else
        refuse(sprintf('queue %s has a %s service.', qname, class(dist)));
    end
    rules = node.dropRule(node.dropRule ~= 0);
    if ~isempty(capacity) && (isempty(rules) || rules(1) == DropStrategy.DROP)
        % LINE loses a job that finds the queue full: a self-event of n_K
        fullState = sprintf('n_%d', capacity);
        for k = 1:numel(myArrivals)
            agent.appendRaw_(lal_transition(fullState, myArrivals{k}, 'passive', 1.0, fullState));
        end
    end
    at = agent.getTransitions();
    for k = 1:numel(at)
        if strcmp(at(k).role, 'active') && any(strcmp(routeLabels, at(k).action))
            relabel([qname '.' at(k).action]) = dep;
        end
    end
    if ~isempty(agent.queueTemplate_)
        agent.queueTemplate_ = {agent.states, agent.initial, agent.transitions_};
    end
    if ~isempty(agent.unboundedTemplate_)
        agent.unboundedTemplate_ = {agent.states, agent.initial, agent.transitions_};
    end
    agents{end+1} = agent; %#ok<AGROW>
    if isa(dist, 'Exp')
        for k = 1:numel(out)
            if out(k).dest > 0
                syncs(end+1) = struct('active', [qname '.' out(k).label], ...
                    'passives', {{[names{out(k).dest} '.from_' qname]}}, 'nodes', {{}}); %#ok<AGROW>
            end
        end
    end
    for k = 1:numel(injected{q})
        inj = injected{q}{k};
        syncs(end+1) = struct('active', inj.active, ...
            'passives', {{sprintf('%s.in%d', qname, k - 1)}}, 'nodes', {{}}); %#ok<AGROW>
    end
end

for s = find(isSource)
    node = nodes{s};
    sname = names{s};
    routed = zeros(1, K);
    for r = 1:K
        j = queues(arrayfun(@(jj) rt((s-1)*K + r, (jj-1)*K + r) > 0, queues));
        if ~isempty(j)
            routed(r) = j(1);
        end
    end
    if ~isempty(node.markedProcess)
        marked = reshape(node.markedClasses, 1, []);
        labels = arrayfun(@(k) sprintf('m%d', k - 1), 1:numel(marked), 'UniformOutput', false);
        agent = LALRecords.fromMarkedMap(sname, node.markedProcess, labels);
        at = agent.getTransitions();
        for k = 1:numel(at)
            m = find(strcmp(labels, at(k).action), 1);
            if isempty(m)
                relabel([sname '.' at(k).action]) = [sname '.PHASE'];
            else
                relabel([sname '.' at(k).action]) = sprintf('%s.DEP[%s]', sname, cnames{marked(m)});
            end
        end
        agents{end+1} = agent; %#ok<AGROW>
        for k = 1:numel(marked)
            r = marked(k);
            if routed(r) > 0
                syncs(end+1) = struct('active', [sname '.' labels{k}], ...
                    'passives', {{sprintf('%s.src_%s_%s', names{routed(r)}, sname, cnames{r})}}, 'nodes', {{}}); %#ok<AGROW>
            end
        end
        continue
    end
    for r = find(routed > 0)
        dist = [];
        if numel(node.arrivalProcess) >= r
            dist = node.arrivalProcess{r};
        end
        if isempty(dist) || isa(dist, 'Disabled')
            continue
        end
        aname = sprintf('%s_%s', sname, cnames{r});
        if isa(dist, 'Exp')
            agent = LALRecords.mmap(aname, -dist.getRate(), {'arrival', dist.getRate()});
        elseif lal_mam_marked_law(dist)
            % classified before the D() test, which a marked law also answers
            refuse(sprintf('source %s declares a marked process per class; use setMarkedArrival.', sname));
        elseif isa(dist, 'MAP') || isa(dist, 'PH') || ismethod(dist, 'D')
            agent = LALRecords.mmap(aname, full(dist.D(0)), {'arrival', full(dist.D(1))});
        else
            refuse(sprintf('source %s has a %s arrival process.', sname, class(dist)));
        end
        at = agent.getTransitions();
        for k = 1:numel(at)
            if strcmp(at(k).action, 'arrival')
                relabel([aname '.' at(k).action]) = sprintf('%s.DEP[%s]', sname, cnames{r});
            else
                relabel([aname '.' at(k).action]) = sprintf('%s.PHASE[%s]', sname, cnames{r});
            end
        end
        agents{end+1} = agent; %#ok<AGROW>
        syncs(end+1) = struct('active', [aname '.arrival'], ...
            'passives', {{sprintf('%s.src_%s_%s', names{routed(r)}, sname, cnames{r})}}, 'nodes', {{}}); %#ok<AGROW>
    end
end
end

function tf = emits(node, r)
% True when the Source releases class r (a live arrival law or a mark).
if ~isempty(node.markedProcess)
    tf = any(node.markedClasses == r);
    return
end
tf = false;
if numel(node.arrivalProcess) >= r
    dist = node.arrivalProcess{r};
    tf = ~isempty(dist) && ~isa(dist, 'Disabled');
end
end

function tf = lal_mam_marked_law(dist)
% A marked law (MarkedMAP and its MPH and BMAP subclasses, MarkedMMPP): its
% marks select classes, which a per-class Source or a queue service cannot
% carry, and it answers D() and getInitProb, so it is classified before any
% MAP/PH test (Python mam_lowering marked_laws).
tf = isa(dist, 'MarkedMAP') || isa(dist, 'MarkedMMPP');
end
