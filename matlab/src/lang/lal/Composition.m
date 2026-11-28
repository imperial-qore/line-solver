classdef Composition < handle
    % COMPOSITION A collection of Markovian LAL parts with atomic synchronizations
    %
    % MATLAB port of line_solver.lal.builder.Composition. A part is either a
    % hand-declared Agent or an embedded LINE model (Network, Environment,
    % LayeredNetwork, MarkovProcess, MarkovChain or Workflow), which
    % contributes one agent per node, with node actions keyed by LINE's
    % EventType (LALNodeEvent). Parts are mixed freely. Agent changes are
    % reflected on the next call to getStruct; no derived matrices are
    % cached. SolverCTMC and SolverSSA interpret every construct; SolverAG
    % and SolverMAM accept the timed hand-declared subset, and SolverMAM also
    % lowers an embedded open queueing network.
    %
    % Python -> MATLAB names:
    %   Composition(*parts)           Composition(p1, p2, ...) or Composition({p1, p2})
    %   Composition(name, *parts)     Composition('name', p1, ...)
    %   add(model, prefix=, cutoff=)  add(model, 'prefix', P, 'cutoff', C)
    %   action(node, event, cls,      action(node, event, cls, 'mode', M, 'part', P)
    %          mode=, part=)
    %   synchronize(active, *passive) synchronize(activeRef, passiveRef1, ...)
    %   synchronize_min(*a, passives) synchronizeMin(ref1, ref2, ..., 'passives', {refs})
    %   hide(*actions)                hide(action1, ...)  (a cell {node, event, cls} names a node action)
    %   setReward(name, fn)           setReward(name, fn)  (fn of an LALStateView)
    %   refresh()                     refresh()
    %   _model()                      getModel()
    %   get_struct()                  getStruct()
    %   from_string / from_file       Composition.fromString / Composition.fromFile
    %
    % Synchronization forms:
    %   synchronize(agent.action(a), other.action(p), ...)   hand agents;
    %   synchronize(agent.action(a), comp.action(node, EventType.ARV, cls))
    %       the hand action injects an arrival of an open class at the node;
    %   synchronize(comp.action(node, event, cls), agent.action(p), ...)
    %       the hand passives join every network event carrying that node
    %       key, and block it while they are disabled.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (SetAccess = private)
        agents      % 1xA cell of hand-declared Agent handles
        syncs       % struct array: active ('A.x'), passives (cellstr 'B.y'), nodes (cell of struct part/key)
        min_syncs   % struct array: active (cellstr), passives (cellstr)
        ext_syncs   % struct array: part (char), key (LALNodeEvent pattern), passives (cellstr)
        embedded    % 1xE cell of EmbeddedNetwork / EmbeddedEnvironment handles
        hidden      % cellstr of hidden labels ('X[*]' hides a family)
        rewards     % struct array: name, fn
        network     % LINE Network owning the composition name
    end

    properties
        % Carried for SolverAG and SolverMAM provenance (empty otherwise)
        source_state_space = []
        source_event_order = {}
        source_sync = []
        source_truncated = []
    end

    properties (Hidden)
        lalLowered_ = false   % true for the composition SolverMAM lowered
        lalLabels_ = []       % containers.Map 'agent.action' -> node-event label
        lalSource_ = []       % the composition a lowered one came from
    end

    methods
        function self = Composition(varargin)
            % COMPOSITION(P1, P2, ...) or COMPOSITION({P1, P2, ...})
            % COMPOSITION(NAME, P1, ...) names the composition (default 'LAL').
            % Each part is an Agent or a LINE model to embed (see ADD).
            name = 'LAL';
            if ~isempty(varargin) && (ischar(varargin{1}) || (isstring(varargin{1}) && isscalar(varargin{1})))
                name = char(varargin{1});
                varargin = varargin(2:end);
            end
            if numel(varargin) == 1 && iscell(varargin{1})
                list = reshape(varargin{1}, 1, []);
            else
                list = varargin;
            end
            isAgent = cellfun(@(a) isa(a, 'Agent') && isscalar(a), list);
            hand = list(isAgent);
            names = cellfun(@(a) a.name, hand, 'UniformOutput', false);
            if numel(unique(names)) ~= numel(names)
                error('LINE:input:Model', 'Agent names must be unique within a composition');
            end
            self.agents = reshape(hand, 1, []);
            self.network = Network(name);
            self.syncs = Composition.emptySyncs_();
            self.min_syncs = struct('active', {}, 'passives', {});
            self.ext_syncs = struct('part', {}, 'key', {}, 'passives', {});
            self.embedded = {};
            self.hidden = {};
            self.rewards = struct('name', {}, 'fn', {});
            for k = find(~isAgent)
                self.add(list{k});
            end
        end

        function self = add(self, model, varargin)
            % ADD(MODEL, 'prefix', P, 'cutoff', C) add a part to the composition
            %
            % MODEL is a Network, MarkovProcess, MarkovChain, Workflow,
            % Environment or LayeredNetwork (each node of a network becomes an
            % agent of the composition, its actions named by
            % action(node, EventType.X, jobclass)), a LAL Agent, or another
            % Composition (nested: its parts and synchronizations are merged).
            % PREFIX names the embedded part (required when two parts would
            % share node names); CUTOFF bounds open classes as in SolverCTMC.
            % The model must be Markovian (LINE:unsupported:NonMarkovian).
            o = lal_nv(varargin, {'prefix', 'cutoff'}, {});
            prefix = lal_getfield(o, 'prefix', []);
            cutoff = lal_getfield(o, 'cutoff', []);
            if isa(model, 'Composition')
                if ~isempty(prefix) || ~isempty(cutoff)
                    error('LINE:input:Model', 'prefix and cutoff apply to embedded LINE models, not to compositions');
                end
                mine = [cellfun(@(a) a.name, self.agents, 'UniformOutput', false), self.embeddedNames_()];
                theirs = [cellfun(@(a) a.name, model.agents, 'UniformOutput', false), model.embeddedNames_()];
                common = intersect(mine, theirs);
                if ~isempty(common)
                    error('LINE:input:Model', 'nested composition repeats part names: %s', strjoin(sort(common), ', '));
                end
                if ~isempty(self.embedded) && ~isempty(model.embedded) && ...
                        (any(cellfun(@(p) isempty(p.prefix), self.embedded)) || ...
                        any(cellfun(@(p) isempty(p.prefix), model.embedded)))
                    error('LINE:input:Model', 'several embedded models need distinct prefix= values');
                end
                self.agents = [self.agents, model.agents];
                self.embedded = [self.embedded, model.embedded];
                self.syncs = [self.syncs, model.syncs];
                self.min_syncs = [self.min_syncs, model.min_syncs];
                self.ext_syncs = [self.ext_syncs, model.ext_syncs];
                self.hidden = unique([self.hidden, model.hidden], 'stable');
                for k = 1:numel(model.rewards)
                    self.setReward(model.rewards(k).name, model.rewards(k).fn);
                end
                return
            end
            if isa(model, 'Agent')
                if ~isempty(prefix) || ~isempty(cutoff)
                    error('LINE:input:Model', 'prefix and cutoff apply to embedded LINE models, not to agents');
                end
                if self.hasPart_(model.name)
                    error('LINE:input:Model', 'Agent names must be unique within a composition');
                end
                self.agents{end+1} = model;
                return
            end
            part = lal_embed_part(model, prefix, cutoff);
            if isa(part, 'Agent')
                if self.hasPart_(part.name)
                    error('LINE:input:Model', 'a part named %s is already in the composition; give a prefix', part.name);
                end
                self.agents{end+1} = part;
                return
            end
            lal_identifier(part.name, 'embedded model name (give prefix= when the model name is not an identifier)');
            if self.hasPart_(part.name)
                error('LINE:input:Model', 'a part named %s is already in the composition; give a distinct prefix', part.name);
            end
            if ~isempty(self.embedded) && isempty(part.prefix)
                error('LINE:input:Model', 'several embedded models need distinct prefix= values');
            end
            if ~isempty(self.embedded) && any(cellfun(@(p) isempty(p.prefix), self.embedded))
                error('LINE:input:Model', 'several embedded models need distinct prefix= values');
            end
            self.embedded{end+1} = part;
        end

        function self = hide(self, varargin)
            % HIDE(ACTION1, ...) make actions internal: they still occur, but
            % leave the action tables. Each action is named as in getAvgAct (a
            % label, an agent action, a node action, or a cell
            % {node, event[, class]}); an open class hides the whole family.
            for k = 1:numel(varargin)
                action = varargin{k};
                if iscell(action)
                    args = action;
                else
                    args = {action};
                end
                [label, family] = lal_resolve_labels(self, args, []);
                if family
                    label = [label '[*]'];
                end
                if ~any(strcmp(self.hidden, label))
                    self.hidden{end+1} = label;
                end
            end
        end

        function self = setReward(self, name, fn)
            % SETREWARD(NAME, FN) declare a state reward FN(view), read back
            % with solver.getAvgReward(). VIEW is an LALStateView: view(agent)
            % is an agent's local state, view.node(part, node) the state row
            % of a node of an embedded LINE model.
            if isstring(name) && isscalar(name), name = char(name); end
            if ~ischar(name) || isempty(name)
                error('LINE:input:Model', 'a reward needs a nonempty name');
            end
            if ~isa(fn, 'function_handle')
                error('LINE:input:Model', 'a reward is a function handle of the joint-state view');
            end
            idx = find(strcmp({self.rewards.name}, name), 1);
            if isempty(idx)
                self.rewards(end+1) = struct('name', name, 'fn', fn);
            else
                self.rewards(idx).fn = fn;
            end
        end

        function self = refresh(self)
            % REFRESH() re-read every embedded LINE model after it was changed
            for k = 1:numel(self.embedded)
                self.embedded{k}.invalidate();
            end
        end

        function ref = action(self, node, event, varargin)
            % REF = ACTION(NODE, EVENT, JOBCLASS, 'mode', M, 'part', P)
            %
            % Reference to a node action of an embedded LINE model. NODE is
            % the LINE node object or its name, EVENT an EventType member
            % (EventType.ARV, DEP, PHASE, READ, ENABLE, FIRE, PRE, POST,
            % RENEGE, RETRY, SWITCH, FAILURE, REPAIR, STAGE) or its name,
            % JOBCLASS a class object or name, and M a Petri-net mode name for
            % ENABLE/FIRE. Leaving the class out matches every class. P names
            % the embedded part when there are several.
            jobclass = [];
            if mod(numel(varargin), 2) == 1
                jobclass = varargin{1};
                varargin = varargin(2:end);
            end
            o = lal_nv(varargin, {'mode', 'part'}, {});
            mode = lal_getfield(o, 'mode', []);
            part = lal_getfield(o, 'part', []);
            if isempty(self.embedded)
                error('LINE:input:Model', 'the composition embeds no LINE model');
            end
            names = self.embeddedNames_();
            if isempty(part)
                if numel(self.embedded) > 1
                    error('LINE:input:Model', 'several embedded models: give part=<prefix>');
                end
                part = names{1};
            end
            part = char(part);
            idx = find(strcmp(names, part), 1);
            if isempty(idx)
                error('LINE:input:Model', 'no embedded model named %s', part);
            end
            ref = LALNodeRef(part, self.embedded{idx}.resolve(node, event, jobclass, mode));
        end

        function self = synchronize(self, active, varargin)
            % SYNCHRONIZE(ACTIVEREF, PASSIVEREF1, PASSIVEREF2, ...)
            %
            % ACTIVEREF is an agent action (LALActionRef) or a node action
            % (LALNodeRef); see the class help for the three forms.
            passives = varargin;
            if isempty(passives)
                error('LINE:input:Model', 'Synchronization requires at least one passive endpoint');
            end
            if isa(active, 'LALNodeRef')
                if any(~cellfun(@(p) isa(p, 'LALActionRef'), passives))
                    error('LINE:input:Model', 'a node action can be synchronized only with hand-agent passive actions');
                end
                if any(~cellfun(@(p) self.owns_(p), passives))
                    error('LINE:input:Model', 'Synchronization endpoints must belong to the composition');
                end
                partners = cellfun(@(p) p.endpoint(), passives, 'UniformOutput', false);
                entry = struct('part', active.part, 'key', active.key, 'passives', {partners});
                self.getModel(self.syncs, [self.ext_syncs, entry]);
                self.ext_syncs(end+1) = entry;
                return
            end
            if ~isa(active, 'LALActionRef') || ...
                    any(~cellfun(@(p) isa(p, 'LALActionRef') || isa(p, 'LALNodeRef'), passives))
                error('LINE:input:Model', 'Synchronization endpoints must be agent or node action references');
            end
            if ~self.owns_(active) || any(cellfun(@(p) isa(p, 'LALActionRef') && ~self.owns_(p), passives))
                error('LINE:input:Model', 'Synchronization endpoints must belong to the composition');
            end
            activeKey = active.endpoint();
            hand = {}; nodes = {}; owners = {strtok(activeKey, '.')};
            for k = 1:numel(passives)
                p = passives{k};
                if isa(p, 'LALActionRef')
                    hand{end+1} = p.endpoint(); %#ok<AGROW>
                    owners{end+1} = p.agent.name; %#ok<AGROW>
                else
                    nodes{end+1} = struct('part', p.part, 'key', p.key); %#ok<AGROW>
                    owners{end+1} = p.part; %#ok<AGROW>
                end
            end
            if numel(unique(owners)) ~= numel(owners)
                error('LINE:input:Model', 'Synchronization requires distinct agents');
            end
            usedActive = arrayfun(@(s) s.active, self.syncs, 'UniformOutput', false);
            for k = 1:numel(self.min_syncs)
                usedActive = [usedActive, reshape(self.min_syncs(k).active, 1, [])]; %#ok<AGROW>
            end
            usedPassive = {};
            for k = 1:numel(self.syncs)
                usedPassive = [usedPassive, reshape(self.syncs(k).passives, 1, [])]; %#ok<AGROW>
            end
            if any(strcmp(usedActive, activeKey)) || any(strcmp(usedPassive, activeKey)) || ...
                    any(ismember(hand, usedActive))
                error('LINE:input:Model', 'An endpoint can participate in only one synchronization');
            end
            sync = struct('active', activeKey, 'passives', {hand}, 'nodes', {nodes});
            % lal_validate_model checks roles; other passive actions may be
            % connected later, so the unconnected-passive rule waits for the
            % full composition
            self.getModel([self.syncs, sync], self.ext_syncs);
            self.syncs(end+1) = sync;
        end

        function self = synchronizeMin(self, varargin)
            % SYNCHRONIZEMIN(REF1, REF2, ..., 'passives', {PREF1, ...})
            %
            % Synchronize active actions at the minimum enabled total rate.
            % Each participant's enabled transition is sampled proportionally
            % to its local rate or passive weight. All updates occur atomically;
            % any disabled participant blocks the event. The first active
            % action names the event.
            actives = varargin;
            passives = {};
            for k = 1:numel(varargin)
                if (ischar(varargin{k}) || isstring(varargin{k})) && strcmpi(char(varargin{k}), 'passives')
                    if k ~= numel(varargin) - 1
                        error('LINE:input:Argument', 'passives must be the last name-value pair');
                    end
                    actives = varargin(1:k-1);
                    passives = varargin{k+1};
                    if isa(passives, 'LALActionRef')
                        passives = num2cell(passives);
                    elseif ~iscell(passives)
                        error('LINE:input:Model', 'minimum synchronization requires at least two active action references');
                    end
                    passives = reshape(passives, 1, []);
                    break
                end
            end
            refs = [actives, passives];
            if numel(actives) < 2 || any(~cellfun(@(r) isa(r, 'LALActionRef'), refs))
                error('LINE:input:Model', 'minimum synchronization requires at least two active action references');
            end
            if any(~cellfun(@(r) self.owns_(r), refs))
                error('LINE:input:Model', 'Synchronization endpoints must belong to the composition');
            end
            activeKeys = cellfun(@(r) r.endpoint(), actives, 'UniformOutput', false);
            passiveKeys = cellfun(@(r) r.endpoint(), passives, 'UniformOutput', false);
            if isempty(passiveKeys), passiveKeys = cell(1, 0); end
            endpoints = [activeKeys, passiveKeys];
            if numel(unique(lal_endpoint_agents(endpoints))) ~= numel(endpoints)
                error('LINE:input:Model', 'Synchronization requires distinct agents');
            end
            used = self.usedEndpoints_();
            if any(ismember(endpoints, used))
                error('LINE:input:Model', 'An endpoint can participate in only one synchronization');
            end
            candidate = self.getModel();
            roles = [repmat({'active'}, 1, numel(activeKeys)), repmat({'passive'}, 1, numel(passiveKeys))];
            Composition.checkRoles_(candidate, endpoints, roles);
            self.min_syncs(end+1) = struct('active', {activeKeys}, 'passives', {passiveKeys});
        end

        function model = getModel(self, syncs, extSyncs)
            % MODEL = GETMODEL() the model record
            %
            % Fields: agents (struct array of records, see lal_agent_record:
            % the hand agents, then one record per embedded part), syncs,
            % min_syncs, ext_syncs, hidden and rewards. Embedded parts are
            % told which classes hand agents inject before their records are
            % taken.
            validate = nargin >= 2;
            if nargin < 2, syncs = self.syncs; end
            if nargin < 3, extSyncs = self.ext_syncs; end
            if isempty(self.agents) && isempty(self.embedded)
                error('LINE:input:Model', 'Composition requires one or more agents');
            end
            names = cell(1, numel(self.agents));
            for i = 1:numel(self.agents)
                names{i} = lal_identifier(self.agents{i}.name, 'agent name');
            end
            if numel(unique(names)) ~= numel(names)
                error('LINE:input:Model', 'Agent names must be unique within a composition');
            end
            recs = cellfun(@(a) a.record(), self.agents, 'UniformOutput', false);
            for k = 1:numel(self.embedded)
                part = self.embedded{k};
                if isa(part, 'EmbeddedNetwork')
                    injected = {};
                    for s = 1:numel(syncs)
                        for n = 1:numel(syncs(s).nodes)
                            if strcmp(syncs(s).nodes{n}.part, part.name)
                                injected{end+1} = syncs(s).nodes{n}.key.index; %#ok<AGROW>
                            end
                        end
                    end
                    part.setInjected(injected);
                end
            end
            for k = 1:numel(self.embedded)
                part = self.embedded{k};
                recs{end+1} = lal_agent_record(part.name, {}, '', lal_empty_transitions(), [], false, [], [], part); %#ok<AGROW>
            end
            agentsRec = [recs{:}];
            model = struct('agents', {agentsRec}, 'syncs', {syncs}, 'min_syncs', {self.min_syncs}, ...
                'ext_syncs', {extSyncs}, 'hidden', {self.hidden}, 'rewards', {self.rewards});
            if validate
                try
                    lal_validate_model(model, true);
                catch err
                    if isempty(strfind(err.message, 'Unconnected passive action')) %#ok<STREMP>
                        rethrow(err);
                    end
                end
            end
        end

        function C = getStruct(self, varargin)
            % C = GETSTRUCT() finite CTMC states, generator and labelled event matrices
            %
            % Optional name-value pairs are those of lal_compile_model
            % ('reachableOnly', 'maxStates', 'maxDenseBytes').
            model = self.getModel();
            lal_validate_model(model);
            C = lal_compile_model(model, varargin{:});
        end

        function a = getAgent(self, name)
            % A = GETAGENT(NAME) the hand-declared agent of the given name
            for i = 1:numel(self.agents)
                if strcmp(self.agents{i}.name, name)
                    a = self.agents{i};
                    return
                end
            end
            error('LINE:input:Model', 'Unknown agent %s', name);
        end
    end

    methods (Hidden)
        function tf = owns_(self, ref)
            tf = false;
            for i = 1:numel(self.agents)
                if self.agents{i} == ref.agent
                    tf = true;
                    return
                end
            end
        end

        function tf = hasPart_(self, name)
            tf = any(cellfun(@(a) strcmp(a.name, name), self.agents)) || any(strcmp(self.embeddedNames_(), name));
        end

        function names = embeddedNames_(self)
            names = cellfun(@(p) p.name, self.embedded, 'UniformOutput', false);
            if isempty(names), names = cell(1, 0); end
        end

        function used = usedEndpoints_(self)
            used = {};
            for k = 1:numel(self.syncs)
                used = [used, {self.syncs(k).active}, reshape(self.syncs(k).passives, 1, [])]; %#ok<AGROW>
            end
            for k = 1:numel(self.min_syncs)
                used = [used, reshape(self.min_syncs(k).active, 1, []), ...
                    reshape(self.min_syncs(k).passives, 1, [])]; %#ok<AGROW>
            end
        end

        function setLowered_(self, source, syncs, minSyncs, hidden, rewards, labels)
            % Install the synchronizations of a composition SolverMAM lowered
            % (lal_mam_lower); SOURCE is the composition it came from.
            self.syncs = syncs;
            self.min_syncs = minSyncs;
            self.hidden = hidden;
            self.rewards = rewards;
            self.lalLowered_ = true;
            self.lalLabels_ = labels;
            self.lalSource_ = source;
            self.source_truncated = source.source_truncated;
        end
    end

    methods (Static, Hidden)
        function s = emptySyncs_()
            s = struct('active', {}, 'passives', {}, 'nodes', {});
        end

        function checkRoles_(candidate, endpoints, roles)
            names = {candidate.agents.name};
            for e = 1:numel(endpoints)
                [agentName, rest] = strtok(endpoints{e}, '.');
                actionName = rest(2:end);
                rec = candidate.agents(strcmp(names, agentName));
                t = rec.transitions;
                sel = strcmp({t.action}, actionName);
                if ~any(sel) || any(~strcmp({t(sel).role}, roles{e}))
                    error('LINE:input:Model', '(''%s'', ''%s'') must have only %s transitions', ...
                        agentName, actionName, roles{e});
                end
            end
        end

        function r = refOf_(list, names, key)
            [agentName, rest] = strtok(key, '.');
            r = list{strcmp(names, agentName)}.action(rest(2:end));
        end
    end

    methods (Static)
        function comp = fromString(source)
            % COMP = FROMSTRING(SOURCE) parse a LAL declaration into a Composition
            record = lal_parse(source);
            n = numel(record.agents);
            list = cell(1, n);
            for i = 1:n
                v = record.agents(i);
                agent = Agent(v.name, 'states', v.states, 'initial', v.initial);
                agent.setRaw_(v.transitions, v.initial_distribution, v.unbounded_queue, ...
                    v.unbounded_initial, v.queue_info);
                list{i} = agent;
            end
            comp = Composition(list);
            names = {record.agents.name};
            ref = @(key) Composition.refOf_(list, names, key);
            for k = 1:numel(record.syncs)
                s = record.syncs(k);
                partners = cellfun(ref, s.passives, 'UniformOutput', false);
                comp.synchronize(ref(s.active), partners{:});
            end
            for k = 1:numel(record.min_syncs)
                s = record.min_syncs(k);
                acts = cellfun(ref, s.active, 'UniformOutput', false);
                pas = cellfun(ref, s.passives, 'UniformOutput', false);
                comp.synchronizeMin(acts{:}, 'passives', pas);
            end
        end

        function comp = fromFile(path)
            % COMP = FROMFILE(PATH) load a LAL declaration from a UTF-8 text file
            comp = Composition.fromString(fileread(path));
        end
    end
end
