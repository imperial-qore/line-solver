classdef EmbeddedNetwork < handle
    % EMBEDDEDNETWORK A LINE Network embedded in a LAL composition, one agent per node
    %
    % MATLAB port of line_solver.lal.embed.EmbeddedNetwork. The joint
    % behaviour of the nodes is not re-derived: SolverCTMC's own state-space
    % preparation and sync-action generator run on the network, and their
    % per-event arcs are collected after the vanishing-row purge, before any
    % solve (options.lal_collect in solver_ctmc). The embedded agents therefore
    % reproduce LINE's generator exactly, including vanishing states, true BAS
    % blocking, Petri-net mode firings (sn.gsync) and fork firings
    % (sn.fjsync).
    %
    % Node actions use LINE's own event vocabulary: a key is the triple a
    % synchronization record carries, (node, EventType, class | mode)
    % (LALNodeEvent), rendered 'Node.EVENT[index]'. Each event of the network
    % carries the keys of ALL its participants, so a departure is reported at
    % its source node and the arrival it causes at its destination as two
    % rows of the same rate. A DEP->ARV event is split over the routing paths
    % it takes through non-stateful nodes (sn.rtnodes), each sub-event
    % carrying the ARV/DEP keys of the nodes it crosses; a path through a Sink
    % ends there (the Source ARV that closes it in sn.rt is LINE's
    % bookkeeping for the job leaving, so its key is dropped), and a cycle
    % among non-stateful nodes is refused.
    %
    % The record seen by the LAL core holds the network's GLOBAL states (row
    % indices of LINE's enumerated space); node agents are projections of it,
    % used for the state table, the state views and injection. The
    % enumeration is lazy: it is built on first use and rebuilt after
    % invalidate() (Composition.refresh) or a change of the injected classes.
    % An injected class whose Source arrival is Disabled is enumerated with a
    % placeholder Exp(1) arrival, temporarily set on the network and restored
    % afterwards, and the placeholder's own emissions are dropped: the hand
    % agent drives those arrivals.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (SetAccess = private)
        network     % the LINE Network
        prefix = '' % embedding prefix ('' when none was given)
        cutoff = [] % SolverCTMC cutoff of the open classes ([] = SolverCTMC default)
    end
    properties
        name        % part name: the prefix, else the network name
    end
    properties (Access = private)
        built_ = false
        injected_ = {}
        sn_ = []
        hashed_ = []
        nstates_ = 0
        vanishing_ = false(0, 1)
        initial_ = []
        globalHash_ = []
        nodeNames_ = {}
        classNames_ = {}
        statefulNodes_ = []
        labels_ = {}
        keys_ = {}
        rtnodes_ = []
        arcStart_ = []
        arcTo_ = []
        arcLab_ = {}
        arcRate_ = []
        arcImm_ = []
    end

    methods
        function self = EmbeddedNetwork(network, prefix, cutoff)
            % SELF = EMBEDDEDNETWORK(NETWORK, PREFIX, CUTOFF)
            if nargin < 2 || isempty(prefix), prefix = ''; end
            if nargin < 3, cutoff = []; end
            lal_check_network(network);
            self.network = network;
            self.prefix = char(prefix);
            if isempty(self.prefix)
                self.name = network.getName();
            else
                self.name = self.prefix;
            end
            self.cutoff = cutoff;
        end

        function invalidate(self)
            % INVALIDATE() drop the enumeration; it is rebuilt on next use
            self.built_ = false;
            self.sn_ = []; self.hashed_ = []; self.nstates_ = 0; self.vanishing_ = false(0, 1);
            self.initial_ = []; self.globalHash_ = []; self.labels_ = {}; self.keys_ = {};
            self.arcStart_ = []; self.arcTo_ = []; self.arcLab_ = {}; self.arcRate_ = []; self.arcImm_ = [];
        end

        function setInjected(self, classes)
            % SETINJECTED(CLASSES) record the classes hand agents inject
            % (names); a change invalidates the enumeration
            classes = unique(cellfun(@char, classes, 'UniformOutput', false));
            if isempty(classes), classes = {}; end
            if ~isequal(reshape(classes, 1, []), reshape(self.injected_, 1, []))
                self.injected_ = reshape(classes, 1, []);
                if self.built_
                    self.invalidate();
                end
            end
        end

        function L = getLabels(self)
            % L = GETLABELS() the node-event labels of the network's events
            self.ensure_();
            L = self.labels_;
        end

        function K = getKeys(self)
            % K = GETKEYS() the LALNodeEvent of each label, aligned with GETLABELS
            self.ensure_();
            K = self.keys_;
        end

        function s = getInitial(self)
            % S = GETINITIAL() global index of the initial state
            self.ensure_();
            s = self.initial_;
        end

        function n = getNumberOfStates(self)
            self.ensure_();
            n = self.nstates_;
        end

        function tf = hasVanishing(self)
            self.ensure_();
            tf = any(self.vanishing_);
        end

        function tf = isVanishing(self, s)
            self.ensure_();
            tf = self.vanishing_(s);
        end

        function v = vanishingStates(self)
            % V = VANISHINGSTATES() logical mask over the global states
            self.ensure_();
            v = self.vanishing_;
        end

        function sn = getStruct(self)
            % SN = GETSTRUCT() the struct of the enumerated network
            self.ensure_();
            sn = self.sn_;
        end

        function h = getHashed(self)
            % H = GETHASHED() hashed state space (global state x stateful node)
            self.ensure_();
            h = self.hashed_;
        end

        function y = lookupGlobal(self, row)
            % Y = LOOKUPGLOBAL(ROW) global state of a hashed row, [] when none
            self.ensure_();
            k = sprintf('%d,', row);
            if isKey(self.globalHash_, k)
                y = self.globalHash_(k);
            else
                y = [];
            end
        end

        function [ns, lid, rate, imm] = outgoing(self, s)
            % [NS, LID, RATE, IMM] = OUTGOING(S) arcs leaving global state S:
            % targets, local label indices (cell), rates and immediate flags
            self.ensure_();
            idx = self.arcStart_(s):(self.arcStart_(s+1) - 1);
            ns = self.arcTo_(idx);
            lid = self.arcLab_(idx);
            rate = self.arcRate_(idx);
            imm = self.arcImm_(idx);
        end

        function [ns, p] = inject(self, s, key)
            % [NS, P] = INJECT(S, KEY) passive response of a node to an
            % injected arrival in global state S. An empty result blocks the
            % injection (no successor within LINE's enumerated space, e.g. at
            % the cutoff).
            self.ensure_();
            node = find(strcmp(self.nodeNames_, key.node), 1);
            cls = find(strcmp(self.classNames_, key.index), 1);
            isf = self.sn_.nodeToStateful(node);
            row = self.hashed_(s, isf);
            [outhash, ~, outprob] = State.afterEventHashed(self.sn_, node, row, EventType.ARV, cls);
            ns = zeros(1, 0); p = zeros(1, 0);
            for i = 1:numel(outhash)
                h = outhash(i);
                if h <= 0
                    continue
                end
                target = self.hashed_(s, :);
                target(isf) = h;
                k = sprintf('%d,', target);
                if ~isKey(self.globalHash_, k)
                    continue
                end
                pi = 1.0;
                if i <= numel(outprob)
                    pi = outprob(i);
                end
                if pi > 0
                    ns(end+1) = self.globalHash_(k); %#ok<AGROW>
                    p(end+1) = pi; %#ok<AGROW>
                end
            end
        end

        function checkInjection(self, key)
            % CHECKINJECTION(KEY) refuse an injection a hand agent cannot drive
            if key.event ~= EventType.ARV
                error('LINE:input:Model', 'only ARV node actions can be driven by a hand agent, not %s', key.label());
            end
            if isempty(key.index)
                error('LINE:input:Model', 'an injected arrival needs a job class: %s', key.label());
            end
            sn = self.network.getStruct();
            node = find(strcmp(sn.nodenames, key.node), 1);
            if ~sn.isstateful(node)
                error('LINE:input:Model', '%s is not a stateful node and cannot receive an injected arrival', key.node);
            end
            cls = find(strcmp(sn.classnames, key.index), 1);
            if isfinite(sn.njobs(cls))
                error('LINE:input:Model', ['cannot inject arrivals of closed class %s into %s: it would ' ...
                    'break the population of the chain LINE enumerates.'], key.index, key.node);
            end
        end

        function key = resolve(self, node, event, jobclass, mode)
            % KEY = RESOLVE(NODE, EVENT, JOBCLASS, MODE) the key of a node
            % action, validating names against the network
            if nargin < 4, jobclass = []; end
            if nargin < 5, mode = []; end
            nodes = self.network.getNodes();
            classes = self.network.getClasses();
            nodeNames = cellfun(@(n) n.getName(), nodes, 'UniformOutput', false);
            classNames = cellfun(@(c) c.getName(), classes, 'UniformOutput', false);
            nname = EmbeddedNetwork.nameOf(node);
            if ~any(strcmp(nodeNames, nname))
                error('LINE:input:Model', 'network %s has no node ''%s''', self.name, nname);
            end
            event = EmbeddedNetwork.asEvent(event);
            if ~isempty(mode) && ~isempty(jobclass)
                error('LINE:input:Model', 'give jobclass or mode, not both');
            end
            if ~isempty(mode)
                index = EmbeddedNetwork.nameOf(mode);
            elseif ~isempty(jobclass)
                index = EmbeddedNetwork.nameOf(jobclass);
                if ~any(strcmp(classNames, index))
                    error('LINE:input:Model', 'network %s has no class ''%s''', self.name, index);
                end
            else
                index = '';
            end
            key = LALNodeEvent(self.prefix, nname, event, index);
        end

        function [sn, ind, row] = nodeRow(self, s, node)
            % [SN, IND, ROW] = NODEROW(S, NODE) state row of a stateful node in global state S
            self.ensure_();
            nname = EmbeddedNetwork.nameOf(node);
            ind = find(strcmp(self.nodeNames_, nname), 1);
            if isempty(ind)
                error('LINE:input:Model', 'network %s has no node ''%s''', self.name, nname);
            end
            isf = self.sn_.nodeToStateful(ind);
            if isnan(isf) || isf <= 0
                error('LINE:input:Model', '%s is not a stateful node', nname);
            end
            sn = self.sn_;
            row = self.sn_.space{isf}(self.hashed_(s, isf), :);
        end

        function list = nodeStates(self)
            % LIST = NODESTATES() Nx2 cell {node name, isf} of the stateful node agents
            self.ensure_();
            list = cell(numel(self.statefulNodes_), 2);
            for isf = 1:numel(self.statefulNodes_)
                list(isf, :) = {self.nodeNames_{self.statefulNodes_(isf)}, isf};
            end
        end

        function label = nodeStateLabel(self, s, isf)
            % LABEL = NODESTATELABEL(S, ISF) '[v1 v2 ...]' of a node's state row
            self.ensure_();
            space = self.sn_.space{isf};
            r = self.hashed_(s, isf);
            if r >= 1 && r <= size(space, 1)
                vec = space(r, :);
            else
                vec = [];
            end
            parts = arrayfun(@(v) sprintf('%g', v), vec, 'UniformOutput', false);
            label = ['[' strjoin(parts, ' ') ']'];
        end
    end

    methods (Access = private)
        function ensure_(self)
            if ~self.built_
                self.build_();
            end
        end

        function build_(self)
            [placeholders, restoreArrivals] = self.placeholders_(); %#ok<ASGLU>
            if isempty(self.cutoff)
                solver = SolverCTMC(self.network);
            else
                solver = SolverCTMC(self.network, 'cutoff', self.cutoff);
            end
            opts = solver.getOptions();
            opts.lang = 'matlab';
            sink = containers.Map('KeyType', 'char', 'ValueType', 'any');
            opts.lal_collect = sink;
            try
                solver.runAnalyzer(opts);
            catch err
                if ~strcmp(err.identifier, 'LINE:internal:LALCollected')
                    rethrow(err);
                end
            end
            clear restoreArrivals
            if ~isKey(sink, 'events')
                error('LINE:unsupported:Model', ['LAL could not embed network %s: SolverCTMC did not build its ' ...
                    'generator through the sync-action builder for this model.'], self.name);
            end
            sn = sink('sn');
            self.sn_ = sn;
            self.hashed_ = sink('state_space_hashed');
            self.nstates_ = size(self.hashed_, 1);
            van = false(self.nstates_, 1);
            van(sink('vanishing')) = true;
            self.vanishing_ = van;
            if isempty(sink('initial_index'))
                error('LINE:input:Model', ['LAL could not locate the initial state of network %s in its ' ...
                    'enumerated state space; check the initial state and the cutoff.'], self.name);
            end
            self.initial_ = sink('initial_index');
            self.globalHash_ = containers.Map('KeyType', 'char', 'ValueType', 'double');
            for s = 1:self.nstates_
                self.globalHash_(sprintf('%d,', self.hashed_(s, :))) = s;
            end
            self.nodeNames_ = reshape(sn.nodenames, 1, []);
            self.classNames_ = reshape(sn.classnames, 1, []);
            % Native fork-join: SolverCTMC solves a tag-augmented struct whose
            % auxiliary sibling classes (A_f1_b0_t0, ...) are copies of an
            % original class. Name each auxiliary class after its original, as
            % SolverCTMC folds its metrics back (sn_fj_foldback), so an action
            % key reads the user's class; the list keeps the augmented length
            % for sn indexing (fjclassmap is 0 for an original class).
            if isKey(sink, 'fjclassmap')
                fjclassmap = sink('fjclassmap');
                for a = 1:min(numel(fjclassmap), numel(self.classNames_))
                    if fjclassmap(a) > 0
                        self.classNames_{a} = self.classNames_{fjclassmap(a)};
                    end
                end
            end
            self.statefulNodes_ = reshape(sn.statefulToNode, 1, []);
            if isfield(sn, 'rtnodes') && ~isempty(sn.rtnodes)
                self.rtnodes_ = full(sn.rtnodes);
            else
                self.rtnodes_ = [];
            end
            labels = {}; keys = {};
            lmap = containers.Map('KeyType', 'char', 'ValueType', 'double');
            from = []; to = []; rates = []; imms = []; labs = {};
            events = sink('events');
            for e = 1:numel(events)
                ev = events(e);
                if ~isempty(placeholders) && numel(ev.actives) == 1 && isa(ev.actives{1}, 'Event') && ...
                        ev.actives{1}.event == EventType.DEP && ...
                        any(placeholders(:, 1) == ev.actives{1}.node & placeholders(:, 2) == ev.actives{1}.class)
                    continue   % the placeholder Source emission; the hand agent drives these arrivals
                end
                [fractions, keysets] = self.split_(ev.actives, ev.passives);
                [r, c, v] = find(ev.matrix);
                pos = v > 0;
                r = r(pos); c = c(pos); v = v(pos);
                for f = 1:numel(fractions)
                    lid = zeros(1, numel(keysets{f}));
                    for k = 1:numel(keysets{f})
                        lab = keysets{f}{k}.label();
                        if ~isKey(lmap, lab)
                            labels{end+1} = lab; %#ok<AGROW>
                            keys{end+1} = keysets{f}{k}; %#ok<AGROW>
                            lmap(lab) = numel(labels);
                        end
                        lid(k) = lmap(lab);
                    end
                    n = numel(v);
                    from = [from; r(:)]; %#ok<AGROW>
                    to = [to; c(:)]; %#ok<AGROW>
                    rates = [rates; v(:) * fractions(f)]; %#ok<AGROW>
                    imms = [imms; repmat(logical(ev.immediate), n, 1)]; %#ok<AGROW>
                    labs = [labs; repmat({lid}, n, 1)]; %#ok<AGROW>
                end
            end
            [from, order] = sort(from);
            self.arcTo_ = reshape(to(order), 1, []);
            self.arcRate_ = reshape(rates(order), 1, []);
            self.arcImm_ = reshape(logical(imms(order)), 1, []);
            self.arcLab_ = reshape(labs(order), 1, []);
            counts = accumarray([from; self.nstates_ + 1], 1, [self.nstates_ + 1, 1]);
            counts(end) = counts(end) - 1;
            self.arcStart_ = [1; 1 + cumsum(counts(1:self.nstates_))];
            if isempty(self.arcTo_)
                self.arcTo_ = zeros(1, 0);
                self.arcRate_ = zeros(1, 0);
                self.arcImm_ = false(1, 0);
                self.arcLab_ = cell(1, 0);
            end
            self.labels_ = labels;
            self.keys_ = keys;
            self.built_ = true;
        end

        function [placeholders, restore] = placeholders_(self)
            % Give each injected class whose Source arrival is Disabled a
            % placeholder Exp(1) law, so that LINE enumerates the space it
            % would build if the class arrived; RESTORE (an onCleanup) puts the
            % original laws back. PLACEHOLDERS lists [node index, class index].
            placeholders = zeros(0, 2);
            restore = [];
            if isempty(self.injected_)
                return
            end
            nodes = self.network.getNodes();
            classes = self.network.getClasses();
            classNames = cellfun(@(c) c.getName(), classes, 'UniformOutput', false);
            saved = {};
            for ind = 1:numel(nodes)
                node = nodes{ind};
                if ~isa(node, 'Source')
                    continue
                end
                for k = 1:numel(self.injected_)
                    r = find(strcmp(classNames, self.injected_{k}), 1);
                    law = [];
                    if numel(node.arrivalProcess) >= r
                        law = node.arrivalProcess{r};
                    end
                    if isempty(law) || isa(law, 'Disabled')
                        saved(end+1, :) = {node, classes{r}, law}; %#ok<AGROW>
                        node.setArrival(classes{r}, Exp(1.0));
                        placeholders(end+1, :) = [ind, r]; %#ok<AGROW>
                    end
                end
            end
            if ~isempty(placeholders)
                self.network.resetStruct();
                net = self.network;
                restore = onCleanup(@() EmbeddedNetwork.restoreArrivals(net, saved));
            end
        end

        function [fractions, keysets] = split_(self, actives, passives)
            % Split one event over the routing paths it takes through
            % non-stateful nodes; FRACTIONS sum to one, KEYSETS{f} is the cell
            % of LALNodeEvent keys of sub-event f.
            %
            % Under a finite capacity region an arc can also carry region
            % records (ctmc_region_arrival): a PARKED passive is a job the
            % region refused (WAITQ) or destroyed (DROP), which crossed the
            % routing path but arrived nowhere, so its own ARV key is dropped
            % as a Sink's is; a RELEASED record is a head-of-line job the arc
            % let into the region, whose ARV key is appended. A BMAP batch
            % arc repeats the Source DEP once per job, each paired with its
            % own passive (a lost job's record parked): the split is the
            % product of the per-job splits, and a key repeated in a sub-event
            % counts once per copy.
            isRel = cellfun(@(r) EmbeddedNetwork.regionFlag(r, 'released'), passives);
            extra = {};
            relRecs = passives(isRel);
            for k = 1:numel(relRecs)
                key = self.key_(relRecs{k});
                if ~isempty(key)
                    extra{end+1} = key; %#ok<AGROW>
                end
            end
            passives = passives(~isRel);
            if numel(actives) > 1 && numel(actives) == numel(passives)
                fractions = 1.0; keysets = {{}};
                for j = 1:numel(actives)
                    [f2, k2] = self.split_(actives(j), passives(j));
                    nf = zeros(1, numel(fractions) * numel(f2)); nk = cell(1, numel(nf));
                    c = 0;
                    for i1 = 1:numel(fractions)
                        for i2 = 1:numel(f2)
                            c = c + 1;
                            nf(c) = fractions(i1) * f2(i2);
                            nk{c} = [keysets{i1}, k2{i2}];
                        end
                    end
                    fractions = nf; keysets = nk;
                end
                for f = 1:numel(keysets)
                    keysets{f} = [keysets{f}, extra];
                end
                return
            end
            parked = numel(passives) == 1 && EmbeddedNetwork.regionFlag(passives{1}, 'parked');
            base = {};
            recs = reshape(actives, 1, []);
            if ~parked
                recs = [recs, reshape(passives, 1, [])];
            end
            for k = 1:numel(recs)
                key = self.key_(recs{k});
                if ~isempty(key)
                    base{end+1} = key; %#ok<AGROW>
                end
            end
            fractions = 1.0; keysets = {[base, extra]};
            if numel(actives) ~= 1 || numel(passives) ~= 1 || ~isa(actives{1}, 'Event') || ...
                    ~(isa(passives{1}, 'Event') || parked) || actives{1}.event ~= EventType.DEP || ...
                    passives{1}.event ~= EventType.ARV || isempty(self.rtnodes_)
                return
            end
            a = actives{1}; p = passives{1};
            paths = self.paths_(a.node, a.class, p.node, p.class);
            if isempty(paths)
                return
            end
            total = sum(cellfun(@(x) x.prob, paths));
            if total <= 0
                return
            end
            akey = self.key_(a); pkey = self.key_(p);
            fractions = zeros(1, numel(paths)); keysets = cell(1, numel(paths));
            for k = 1:numel(paths)
                ks = [{akey}, paths{k}.hops];
                if ~paths{k}.viaSink && ~parked
                    ks{end+1} = pkey; %#ok<AGROW>
                end
                ks = [ks, extra]; %#ok<AGROW>
                ks = ks(~cellfun(@isempty, ks));
                fractions(k) = paths{k}.prob / total;
                keysets{k} = ks;
            end
        end

        function out = paths_(self, nodeA, classA, nodeP, classP)
            % Acyclic routing paths from (nodeA, classA) to (nodeP, classP),
            % each a struct prob / hops (keys of the crossed nodes) / viaSink.
            K = numel(self.classNames_);
            rt = self.rtnodes_;
            sn = self.sn_;
            out = {};
            walk(nodeA, classA, 1.0, {}, zeros(0, 2));
            for k = 1:numel(out)
                h = out{k}.hops;
                out{k}.hops = h(cellfun(@(x) isa(x, 'LALNodeEvent'), h));
            end

            function walk(node, cls, prob, hops, seen)
                row = rt((node - 1) * K + cls, :);
                for col = find(row > 0)
                    nxt = floor((col - 1) / K) + 1;
                    ncls = mod(col - 1, K) + 1;
                    q = prob * row(col);
                    if sn.isstateful(nxt)
                        if ~isempty(hops) && EmbeddedNetwork.isSinkHop(hops)
                            if nxt == nodeP && ncls == classP
                                out{end+1} = struct('prob', q, 'hops', {hops}, 'viaSink', true); %#ok<AGROW>
                            end
                            continue
                        end
                        if nxt == nodeP && ncls == classP
                            out{end+1} = struct('prob', q, 'hops', {self.close_(hops, ncls)}, 'viaSink', false); %#ok<AGROW>
                        end
                        continue
                    end
                    if ~isempty(seen) && any(seen(:, 1) == nxt & seen(:, 2) == ncls)
                        error('LINE:unsupported:Model', ['LAL cannot embed network %s: the routing cycles among ' ...
                            'non-stateful nodes through %s.'], self.name, self.nodeNames_{nxt});
                    end
                    hop = self.close_(hops, ncls);
                    hop{end+1} = LALNodeEvent(self.prefix, self.nodeNames_{nxt}, EventType.ARV, self.classNames_{ncls}); %#ok<AGROW>
                    if sn.nodetype(nxt) == NodeType.Sink
                        hop{end+1} = struct('sink', nxt); %#ok<AGROW>
                    end
                    walk(nxt, ncls, q, hop, [seen; nxt, ncls]);
                end
            end
        end

        function hops = close_(self, hops, cls)
            % Append the DEP of the last crossed node, leaving it in class CLS.
            if ~isempty(hops) && isa(hops{end}, 'LALNodeEvent') && hops{end}.event == EventType.ARV
                hops{end+1} = LALNodeEvent(self.prefix, hops{end}.node, EventType.DEP, self.classNames_{cls});
            end
        end

        function key = key_(self, rec)
            % Translate a sync Event, a gsync ModeEvent or a fork-firing entry
            % (sn.fjsync) into a LALNodeEvent; [] for a record with no key.
            key = [];
            if isstruct(rec) && isfield(rec, 'fork')
                key = LALNodeEvent(self.prefix, self.nodeNames_{rec.fork}, EventType.DEP, self.classNames_{rec.class});
                return
            end
            nn = numel(self.nodeNames_);
            K = numel(self.classNames_);
            if isa(rec, 'ModeEvent')
                if rec.event == EventType.LOCAL
                    return
                end
                if rec.event == EventType.ENABLE || rec.event == EventType.FIRE
                    if rec.node > nn, return; end
                    key = LALNodeEvent(self.prefix, self.nodeNames_{rec.node}, rec.event, ...
                        self.modeName_(rec.node, rec.mode));
                    return
                end
                % place arcs (PRE/POST) carry a (node, class) linear index
                [node, cls] = ind2sub([nn, K], rec.node);
                key = LALNodeEvent(self.prefix, self.nodeNames_{node}, rec.event, self.classNames_{cls});
                return
            end
            node = rec.node;
            if node > nn || rec.event == EventType.LOCAL
                return
            end
            if rec.event == EventType.PHASE && self.sn_.nodetype(node) == NodeType.Transition
                key = LALNodeEvent(self.prefix, self.nodeNames_{node}, rec.event, self.modeName_(node, rec.class));
                return
            end
            cls = rec.class;
            index = '';
            if ~isempty(cls) && ~isnan(cls) && cls >= 1 && cls <= K
                index = self.classNames_{cls};
            end
            key = LALNodeEvent(self.prefix, self.nodeNames_{node}, rec.event, index);
        end

        function m = modeName_(self, node, mode)
            names = {};
            if iscell(self.sn_.nodeparam) && numel(self.sn_.nodeparam) >= node && ...
                    isstruct(self.sn_.nodeparam{node}) && isfield(self.sn_.nodeparam{node}, 'modenames')
                names = self.sn_.nodeparam{node}.modenames;
            end
            if iscell(names) && mode >= 1 && mode <= numel(names) && ~isempty(names{mode})
                m = char(names{mode});
            else
                m = sprintf('mode%d', mode - 1);
            end
        end
    end

    methods (Static, Hidden)
        function tf = isSinkHop(hops)
            tf = ~isempty(hops) && isstruct(hops{end}) && isfield(hops{end}, 'sink');
        end

        function tf = regionFlag(rec, flag)
            % TF = REGIONFLAG(REC, FLAG) true when REC is a region arrival
            % record (ctmc_region_arrival) whose FLAG ('parked' or
            % 'released') is set
            tf = isstruct(rec) && isfield(rec, flag) && logical(rec.(flag));
        end

        function restoreArrivals(net, saved)
            for k = 1:size(saved, 1)
                law = saved{k, 3};
                if isempty(law)
                    law = Disabled.getInstance();
                end
                saved{k, 1}.setArrival(saved{k, 2}, law);
            end
            net.resetStruct();
        end

        function n = nameOf(obj)
            % N = NAMEOF(OBJ) the name of a node, class or mode, or the text itself
            if ischar(obj)
                n = obj;
            elseif isstring(obj) && isscalar(obj)
                n = char(obj);
            elseif ismethod(obj, 'getName')
                n = obj.getName();
            elseif isprop(obj, 'name')
                n = obj.name;
            else
                error('LINE:input:Model', 'cannot resolve the name of a %s', class(obj));
            end
            n = char(n);
        end

        function e = asEvent(event)
            % E = ASEVENT(EVENT) an EventType id from an id or its name
            if (ischar(event) || isstring(event))
                e = lal_constant('EventType', upper(char(event)));
                return
            end
            if isnumeric(event) && isscalar(event) && event == round(event)
                text = '';
                try
                    text = EventType.toText(event);
                catch
                end
                if ~isempty(text)
                    e = double(event);
                    return
                end
            end
            error('LINE:input:Model', 'expected an EventType member');
        end
    end
end
