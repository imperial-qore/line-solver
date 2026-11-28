classdef EmbeddedEnvironment < handle
    % EMBEDDEDENVIRONMENT A LINE Environment embedded as a stage agent plus its stage models
    %
    % MATLAB port of line_solver.lal.embed.EmbeddedEnvironment. The joint
    % state is (clock, x): CLOCK is the stage together with the phases of its
    % running stage clocks, X a global state of that stage's network. In stage
    % e the network evolves with stage e's own arcs (the EmbeddedNetwork of
    % that stage, so the semantics is SolverCTMC's); a stage clock ringing
    % moves to the destination stage, starts its clocks afresh, and carries
    % the network state across under the arc's reset policy:
    %   'keep'       every node's state row is matched in the destination
    %                stage's space;
    %   queue reset  a resetFun q -> f(q) other than the identity moves to the
    %                destination state with queue lengths f(q), keeping the
    %                service phases where such a state exists;
    %   state reset  a resetStateFun other than the identity gives the entry
    %                law of the exit state as the image of its unit vector
    %                (over the tangible states, as SolverENV's statevec
    %                analyzer reads them).
    % Competing arcs (addTransition) are racing phase-type clocks; kernel arcs
    % (addKernelTransition) draw the destination on entry and then run that
    % arc's sojourn clock. Stage changes carry the key Env.STAGE[from->to],
    % with 0-based stage numbers as in the Python reference. Injection into an
    % embedded Environment is refused.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (SetAccess = private)
        env         % the LINE Environment
        prefix      % embedding prefix (the environment name when none was given)
        cutoff = []
    end
    properties
        name
    end
    properties (Access = private)
        built_ = false
        nets_ = {}
        stages_ = {}
        clocks_ = {}
        clockIndex_ = []
        entry_ = {}
        resets_ = {}
        labels_ = {}
        keys_ = {}
        netMap_ = {}
        stageLabel_ = []
        stateList_ = zeros(0, 2)
        stateIndex_ = []
        initial_ = []
        qmemo_ = []
    end

    methods
        function self = EmbeddedEnvironment(env, prefix, cutoff)
            % SELF = EMBEDDEDENVIRONMENT(ENV, PREFIX, CUTOFF)
            if nargin < 2, prefix = ''; end
            if nargin < 3, cutoff = []; end
            self.env = env;
            if isempty(prefix)
                prefix = lal_identifier_or(env.name, 'Env');
            end
            self.prefix = char(prefix);
            self.name = self.prefix;
            self.cutoff = cutoff;
        end

        function invalidate(self)
            % INVALIDATE() drop the stage models and the enumeration
            self.built_ = false;
            self.nets_ = {};
            self.qmemo_ = [];
            self.stateList_ = zeros(0, 2);
            self.stateIndex_ = [];
        end

        function key = resolve(self, node, event, jobclass, mode)
            % KEY = RESOLVE(NODE, EVENT, JOBCLASS, MODE) the key of a node
            % action of the stage models, or of a stage change (EventType.STAGE,
            % JOBCLASS then names the change 'e->h')
            if nargin < 4, jobclass = []; end
            if nargin < 5, mode = []; end
            event = EmbeddedNetwork.asEvent(event);
            if event == EventType.STAGE
                index = '';
                if ~isempty(jobclass)
                    index = char(string(jobclass));
                end
                key = LALNodeEvent(self.prefix, 'Env', EventType.STAGE, index);
                return
            end
            nets = self.stageNets_();
            key = nets{1}.resolve(node, event, jobclass, mode);
        end

        function checkInjection(~, ~)
            error('LINE:unsupported:Synchronization', ['injection into an embedded Environment is not supported: ' ...
                'its stage models are re-entered with reset policies that an external arrival stream does not carry.']);
        end

        function L = getLabels(self)
            self.ensure_();
            L = self.labels_;
        end

        function K = getKeys(self)
            self.ensure_();
            K = self.keys_;
        end

        function s = getInitial(self)
            self.ensure_();
            s = self.initial_;
        end

        function tf = hasVanishing(self)
            nets = self.stageNets_();
            tf = any(cellfun(@(n) n.hasVanishing(), nets));
        end

        function tf = isVanishing(self, s)
            self.ensure_();
            c = self.stateList_(s, 1); x = self.stateList_(s, 2);
            tf = self.nets_{self.clocks_{c}.stage}.isVanishing(x);
        end

        function [ns, lid, rate, imm] = outgoing(self, s)
            % [NS, LID, RATE, IMM] = OUTGOING(S) arcs leaving the joint state S
            self.ensure_();
            c = self.stateList_(s, 1); x = self.stateList_(s, 2);
            clk = self.clocks_{c};
            e = clk.stage;
            net = self.nets_{e};
            [nns, nlid, nrate, nimm] = net.outgoing(x);
            ns = zeros(1, 0); lid = cell(1, 0); rate = zeros(1, 0); imm = false(1, 0);
            map = self.netMap_{e};
            for m = 1:numel(nns)
                add(self.state_(c, nns(m)), map(nlid{m}), nrate(m), nimm(m));
            end
            st = self.stages_{e};
            if isempty(st.arcs)
                return
            end
            if st.kernel
                k = clk.phases(1); ph = clk.phases(2);
                arc = st.arcs(k);
                for j = 1:size(arc.D0, 1)
                    if j ~= ph && arc.D0(ph, j) > 0
                        add(self.state_(self.clockIndex_(EmbeddedEnvironment.clockKey(e, [k, j])), x), ...
                            zeros(1, 0), arc.D0(ph, j), false);
                    end
                end
                done = sum(arc.D1(ph, :));
                if done > 0
                    fire(arc.h, done);
                end
                return
            end
            for k = 1:numel(st.arcs)
                arc = st.arcs(k);
                ph = clk.phases(k);
                for j = 1:size(arc.D0, 1)
                    if j ~= ph && arc.D0(ph, j) > 0
                        nxt = clk.phases; nxt(k) = j;
                        add(self.state_(self.clockIndex_(EmbeddedEnvironment.clockKey(e, nxt)), x), ...
                            zeros(1, 0), arc.D0(ph, j), false);
                    end
                end
                done = sum(arc.D1(ph, :));
                if done > 0
                    fire(arc.h, done);
                end
            end

            function fire(h, r)
                entry = self.entry_{h};
                total = sum(entry(:, 2));
                [ys, pys] = self.carry_(x, e, h, self.resets_{e, h});
                for yi = 1:numel(ys)
                    for q = 1:size(entry, 1)
                        add(self.state_(entry(q, 1), ys(yi)), self.stageLabel_(e, h), ...
                            r * pys(yi) * entry(q, 2) / total, false);
                    end
                end
            end

            function add(target, labels, r, isImm)
                ns(end+1) = target;
                lid{end+1} = reshape(labels, 1, []);
                rate(end+1) = r;
                imm(end+1) = logical(isImm);
            end
        end

        function list = nodeStates(self)
            nets = self.stageNets_();
            list = nets{1}.nodeStates();
        end

        function [sn, ind, row] = nodeRow(self, s, node)
            self.ensure_();
            c = self.stateList_(s, 1); x = self.stateList_(s, 2);
            [sn, ind, row] = self.nets_{self.clocks_{c}.stage}.nodeRow(x, node);
        end

        function label = nodeStateLabel(self, s, isf)
            self.ensure_();
            c = self.stateList_(s, 1); x = self.stateList_(s, 2);
            label = self.nets_{self.clocks_{c}.stage}.nodeStateLabel(x, isf);
        end

        function e = stageOf(self, s)
            % E = STAGEOF(S) the stage (1-based) of the joint state S
            self.ensure_();
            e = self.clocks_{self.stateList_(s, 1)}.stage;
        end

        function names = stageNames(self)
            % NAMES = STAGENAMES() the name of each stage model
            ens = self.env.getEnsemble();
            names = cell(1, numel(ens));
            for e = 1:numel(ens)
                names{e} = '';
                try
                    names{e} = ens{e}.getName();
                catch
                end
                if isempty(names{e})
                    names{e} = sprintf('stage%d', e - 1);
                end
            end
        end
    end

    methods (Access = private)
        function nets = stageNets_(self)
            if isempty(self.nets_)
                ens = self.env.getEnsemble();
                self.nets_ = cell(1, numel(ens));
                for e = 1:numel(ens)
                    self.nets_{e} = EmbeddedNetwork(ens{e}, self.prefix, self.cutoff);
                end
            end
            nets = self.nets_;
        end

        function ensure_(self)
            if ~self.built_
                self.build_();
            end
        end

        function build_(self)
            env = self.env;
            nets = self.stageNets_();
            E = numel(nets);
            stages = cell(1, E);
            for e = 1:E
                kernel = env.isKernelStage(e);
                arcs = struct('h', {}, 'D0', {}, 'D1', {}, 'alpha', {}, 'prob', {});
                for h = 1:E
                    d = [];
                    if e <= size(env.env, 1) && h <= size(env.env, 2)
                        d = env.env{e, h};
                    end
                    if isempty(d) || isa(d, 'Disabled')
                        continue
                    end
                    D0 = full(double(d.D(0)));
                    D1 = full(double(d.D(1)));
                    alpha = reshape(map_pie({D0, D1}), 1, []);
                    prob = [];
                    if kernel
                        prob = env.kernelProb(e, h);
                    end
                    arcs(end+1) = struct('h', h, 'D0', D0, 'D1', D1, 'alpha', alpha, 'prob', prob); %#ok<AGROW>
                end
                stages{e} = struct('kernel', kernel, 'arcs', arcs);
            end
            clocks = {}; entry = cell(1, E);
            clockIndex = containers.Map('KeyType', 'char', 'ValueType', 'double');
            for e = 1:E
                arcs = stages{e}.arcs;
                if isempty(arcs)
                    entry{e} = [addClock(e, zeros(1, 0)), 1.0];
                    continue
                end
                laws = zeros(0, 2);
                if stages{e}.kernel
                    for k = 1:numel(arcs)
                        for ph = 1:size(arcs(k).D0, 1)
                            idx = addClock(e, [k, ph]);
                            if arcs(k).alpha(ph) > 0
                                laws(end+1, :) = [idx, arcs(k).prob * arcs(k).alpha(ph)]; %#ok<AGROW>
                            end
                        end
                    end
                else
                    dims = arrayfun(@(a) size(a.D0, 1), arcs);
                    combos = lal_cartesian(dims);
                    for q = 1:size(combos, 1)
                        phases = combos(q, :);
                        idx = addClock(e, phases);
                        w = 1.0;
                        for k = 1:numel(arcs)
                            w = w * arcs(k).alpha(phases(k));
                        end
                        if w > 0
                            laws(end+1, :) = [idx, w]; %#ok<AGROW>
                        end
                    end
                end
                entry{e} = laws;
            end
            labels = {}; keys = {};
            lmap = containers.Map('KeyType', 'char', 'ValueType', 'double');
            netMap = cell(1, E);
            for e = 1:E
                nl = nets{e}.getLabels();
                nk = nets{e}.getKeys();
                netMap{e} = zeros(1, numel(nl));
                for l = 1:numel(nl)
                    if ~isKey(lmap, nl{l})
                        labels{end+1} = nl{l}; %#ok<AGROW>
                        keys{end+1} = nk{l}; %#ok<AGROW>
                        lmap(nl{l}) = numel(labels);
                    end
                    netMap{e}(l) = lmap(nl{l});
                end
            end
            stageLabel = zeros(E, E);
            resets = cell(E, E);
            for e = 1:E
                for a = 1:numel(stages{e}.arcs)
                    h = stages{e}.arcs(a).h;
                    key = LALNodeEvent(self.prefix, 'Env', EventType.STAGE, sprintf('%d->%d', e - 1, h - 1));
                    lab = key.label();
                    if ~isKey(lmap, lab)
                        labels{end+1} = lab; %#ok<AGROW>
                        keys{end+1} = key; %#ok<AGROW>
                        lmap(lab) = numel(labels);
                    end
                    stageLabel(e, h) = lmap(lab);
                    resets{e, h} = self.resetKind_(e, h);
                end
            end
            self.stages_ = stages;
            self.clocks_ = clocks;
            self.clockIndex_ = clockIndex;
            self.entry_ = entry;
            self.resets_ = resets;
            self.labels_ = labels;
            self.keys_ = keys;
            self.netMap_ = netMap;
            self.stageLabel_ = stageLabel;
            self.stateList_ = zeros(0, 2);
            self.stateIndex_ = containers.Map('KeyType', 'char', 'ValueType', 'double');
            self.qmemo_ = containers.Map('KeyType', 'char', 'ValueType', 'any');
            [~, best] = max(entry{1}(:, 2));
            self.built_ = true;
            self.initial_ = self.state_(entry{1}(best, 1), nets{1}.getInitial());

            function idx = addClock(stage, phases)
                clocks{end+1} = struct('stage', stage, 'phases', phases);
                idx = numel(clocks);
                clockIndex(EmbeddedEnvironment.clockKey(stage, phases)) = idx;
            end
        end

        function i = state_(self, c, x)
            k = sprintf('%d,%d', c, x);
            if isKey(self.stateIndex_, k)
                i = self.stateIndex_(k);
            else
                self.stateList_(end+1, :) = [c, x];
                i = size(self.stateList_, 1);
                self.stateIndex_(k) = i;
            end
        end

        function kind = resetKind_(self, e, h)
            % Classify the reset of arc e->h: keep, queues (q -> f(q)) or
            % states (resetStateFun). MATLAB declares identity resets by
            % default, so an identity function is a keep, as an absent one is
            % in the Python reference.
            env = self.env;
            nets = self.nets_;
            stateFun = [];
            if ~isempty(env.resetStateFun) && e <= size(env.resetStateFun, 1) && h <= size(env.resetStateFun, 2)
                stateFun = env.resetStateFun{e, h};
            end
            if ~isempty(stateFun)
                n = sum(~nets{e}.vanishingStates());
                probe = 1:n;
                identity = false;
                try
                    out = stateFun(probe);
                    identity = isequal(reshape(double(out), 1, []), probe);
                catch
                end
                if ~identity
                    kind = struct('how', 'states', 'fun', stateFun);
                    return
                end
            end
            fun = [];
            if ~isempty(env.resetFun) && e <= size(env.resetFun, 1) && h <= size(env.resetFun, 2)
                fun = env.resetFun{e, h};
            end
            if isempty(fun)
                kind = struct('how', 'keep', 'fun', []);
                return
            end
            sn = nets{e}.getStruct();
            M = sn.nstations; K = sn.nclasses;
            probe = reshape(1:M*K, M, K);
            % the probe has the shape of the queue-length map it stands for,
            % so a Source row reads 0 here as it does in queueLengths_
            probe(sn.nodetype(sn.stationToNode) == NodeType.Source, :) = 0;
            out = EmbeddedEnvironment.applyQueueReset(fun, probe);
            if isequal(out, probe)
                kind = struct('how', 'keep', 'fun', []);
            else
                kind = struct('how', 'queues', 'fun', fun);
            end
        end

        function [q, kir] = queueLengths_(self, e, x)
            % Station-by-class queue lengths of global state x of stage e (memoized).
            % A Source station's queue length is 0, as LINE's QN table
            % reports it and as SolverENV passes q to resetFun: toMarginal
            % gives it the +Inf sentinel of an infinite job pool, which no
            % reset image can match, so 'clear' could not leave an open stage.
            k = sprintf('%d,%d', e, x);
            if isKey(self.qmemo_, k)
                v = self.qmemo_(k);
                q = v{1}; kir = v{2};
                return
            end
            net = self.nets_{e};
            sn = net.getStruct();
            hashed = net.getHashed();
            q = zeros(sn.nstations, sn.nclasses);
            kir = cell(1, sn.nstations);
            for ist = 1:sn.nstations
                ind = sn.stationToNode(ist);
                isf = sn.nodeToStateful(ind);
                row = sn.space{isf}(hashed(x, isf), :);
                [~, nir, ~, ki] = State.toMarginal(sn, ind, row);
                if sn.nodetype(ind) ~= NodeType.Source
                    q(ist, :) = nir(1, :);
                end
                kir{ist} = reshape(ki, 1, []);
            end
            self.qmemo_(k) = {q, kir};
        end

        function [ys, ps] = carry_(self, x, e, h, kind)
            % Entry law (YS, PS) in stage h of exit state x of stage e under the reset.
            src = self.nets_{e}; dst = self.nets_{h};
            switch kind.how
                case 'keep'
                    ssn = src.getStruct(); dsn = dst.getStruct();
                    shash = src.getHashed();
                    target = zeros(1, ssn.nstateful);
                    ok = true;
                    for isf = 1:ssn.nstateful
                        row = ssn.space{isf}(shash(x, isf), :);
                        idx = -1;
                        if isf <= numel(dsn.space) && size(dsn.space{isf}, 2) == numel(row)
                            idx = matchrow(dsn.space{isf}, row);
                        end
                        if idx <= 0
                            ok = false;
                            break
                        end
                        target(isf) = idx;
                    end
                    if ok
                        y = dst.lookupGlobal(target);
                        if ~isempty(y)
                            ys = y; ps = 1.0;
                            return
                        end
                    end
                    error('LINE:unsupported:Model', ['Environment stage %d->%d: the network state of stage %d ' ...
                        'has no counterpart in the state space of stage %d, so the keep policy cannot carry it.'], ...
                        e - 1, h - 1, e - 1, h - 1);
                case 'states'
                    srcT = find(~src.vanishingStates());
                    dstT = find(~dst.vanishingStates());
                    pos = find(srcT == x, 1);
                    if isempty(pos)
                        error('LINE:unsupported:Model', ['Environment arc %d->%d: a resetStateFun cannot be ' ...
                            'applied in a vanishing state.'], e - 1, h - 1);
                    end
                    pex = zeros(1, numel(srcT)); pex(pos) = 1.0;
                    pin = reshape(double(kind.fun(pex)), 1, []);
                    if numel(pin) ~= numel(dstT) || any(pin < -1e-12) || sum(pin) <= 0
                        error('LINE:input:Model', ['Environment arc %d->%d: resetStateFun must return a ' ...
                            'nonnegative vector over the %d states of stage %d.'], e - 1, h - 1, numel(dstT), h - 1);
                    end
                    pin = max(pin, 0) / sum(max(pin, 0));
                    nz = find(pin > 0);
                    ys = reshape(dstT(nz), 1, []); ps = pin(nz);
                case 'queues'
                    [q, kir] = self.queueLengths_(e, x);
                    target = EmbeddedEnvironment.applyQueueReset(kind.fun, q);
                    if any(abs(target(:) - round(target(:))) > 1e-9) || any(target(:) < 0)
                        error('LINE:input:Model', ['Environment arc %d->%d: the reset function must return ' ...
                            'nonnegative integer queue lengths.'], e - 1, h - 1);
                    end
                    target = round(target);
                    fallback = [];
                    for y = 1:dst.getNumberOfStates()
                        [qy, ky] = self.queueLengths_(h, y);
                        if ~isequal(qy, target)
                            continue
                        end
                        same = true;
                        for i = 1:numel(ky)
                            if i > numel(kir) || ~isequal(ky{i}, kir{i})
                                same = false;
                                break
                            end
                        end
                        if same
                            ys = y; ps = 1.0;
                            return
                        end
                        if isempty(fallback)
                            fallback = y;
                        end
                    end
                    if ~isempty(fallback)
                        ys = fallback; ps = 1.0;
                        return
                    end
                    error('LINE:unsupported:Model', ['Environment arc %d->%d: stage %d has no state with the queue ' ...
                        'lengths the reset produces (closed populations are conserved, and open classes are ' ...
                        'bounded by the cutoff).'], e - 1, h - 1, h - 1);
            end
        end
    end

    methods (Static, Hidden)
        function k = clockKey(e, phases)
            k = sprintf('%d|%s', e, sprintf('%d,', phases));
        end

        function out = applyQueueReset(fun, q)
            % Apply q -> f(q) to an (M, K) matrix, accepting the vector form too.
            try
                out = double(fun(q));
                if numel(out) == numel(q)
                    out = reshape(out, size(q));
                    return
                end
            catch
            end
            out = reshape(double(fun(q(:))), size(q));
        end
    end
end

function v = lal_identifier_or(name, fallback)
if (ischar(name) || (isstring(name) && isscalar(name))) && ...
        ~isempty(regexp(char(name), '^[A-Za-z_][A-Za-z_0-9]*$', 'once'))
    v = char(name);
else
    v = fallback;
end
end
