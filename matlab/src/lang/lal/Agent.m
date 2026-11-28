classdef Agent < handle
    % AGENT Markovian LAL agent with active, weighted passive and immediate transitions
    %
    % MATLAB port of the native Python line_solver.lal.builder.Agent (LINE
    % Agent Language). An agent is declared in one of two ways:
    %
    %   * by NAMED STATES: Agent(name, 'states', S, 'initial', s0), with
    %     transitions added by active / passive / immediate;
    %   * by TYPED VARIABLES: Agent(name, 'vars', V, 'initial', v0), with
    %     guarded commands added by command; the local state is then the
    %     valuation of the variables, enumerated from the initial valuation.
    %
    % An ACTIVE transition carries a rate; a PASSIVE transition carries a
    % positive weight and fires only when an active partner it is
    % synchronized with fires (Composition.synchronize); an IMMEDIATE
    % transition fires in zero time with maximal progress: in a state where
    % any immediate event is enabled, only those of the highest priority fire,
    % chosen in proportion to their weights, and the vanishing states this
    % creates are eliminated by the solvers. A rate or weight may be a
    % function handle of the joint-state view (LALStateView), a FUNCTIONAL
    % rate. Embedded LINE models (Composition.add) are parts of their own.
    %
    % Name mapping to Python (line_solver.lal.builder):
    %   Agent(name,'states',S,'initial',s0)       Agent(name, states=S, initial=s0)
    %   Agent(name,'vars',V,'initial',v0)         Agent(name, vars=V, initial=v0)
    %   a.active(src,act,'rate',r,'target',t,     a.active(src, act, rate=r, target=t,
    %            'label',l,'priority',p)                   label=l, priority=p)
    %   a.passive(src,act,'target',t,'weight',w)  a.passive(src, act, target=t, weight=w)
    %   a.immediate(src,act,'target',t,'weight',w, a.immediate(src, act, target=t, weight=w,
    %            'priority',p,'label',l)                    priority=p, label=l)
    %   a.command(act,'role',r,'rate',x,'weight',w, a.command(act, role=r, rate=x, weight=w,
    %            'guard',g,'update',u,...)                  guard=g, update=u, ...)
    %   a.setInitialDistribution(p)               a.set_initial_distribution(p)
    %   Agent.array(proto, n)                     Agent.array(proto, n)
    %   a.action(name)                            a.action(name)
    %   a.record()                                a._record()
    %
    % Typed variables: V is a struct (field order) or an Nx2 cell
    % {name, domain}, each domain a numeric/logical vector or a cell of
    % distinct values; v0 is a struct giving every variable a value. A
    % command's guard(v) and update(v) take the struct of the agent's
    % variables, update returning a struct of the variables it changes; a
    % command is disabled where its guard is false or its update leaves a
    % domain. Its rate or weight is a number, a function handle f(v) of the
    % local variables, or f(v, view) that also reads other agents. The state
    % of a typed agent is named 'x=1,y=0'.
    %
    % The record constructors once exposed as Agent.queue, mmap, phService,
    % bufferedJoin, ... are private since 2026-11-15 (LALRecords): agents are
    % declared action by action or obtained by embedding LINE models.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (SetAccess = private)
        name
        states
        initial
    end
    properties (Hidden)
        transitions_
        initialDistribution_ = []
        queueInfo_ = []
        queueTemplate_ = []
        unboundedQueue_ = false
        unboundedInitial_ = []
        unboundedTemplate_ = []
        discrete_ = false     % discrete-time agent (an embedded MarkovChain)
        vars_ = []            % struct array name/values of a typed-variable agent
        initialVars_ = {}     % 1xv cell, initial valuation
        commands_ = []        % struct array of guarded commands
    end

    methods
        function self = Agent(name, varargin)
            % AGENT(NAME, 'states', S, 'initial', S0)
            % AGENT(NAME, 'vars', V, 'initial', V0)
            opts = lal_nv(varargin, {'states','initial','vars'}, {'initial'});
            self.name = lal_identifier(name, 'agent name');
            self.transitions_ = lal_empty_transitions();
            if isfield(opts, 'vars')
                if isfield(opts, 'states')
                    error('LINE:input:Model', 'declare states or vars, not both');
                end
                self.initVars_(opts.vars, opts.initial);
                return
            end
            if ~isfield(opts, 'states')
                error('LINE:input:Model', 'declare the agent states or its vars');
            end
            states = opts.states;
            if ischar(states)
                error('LINE:input:Model', 'states must be a collection of state names');
            end
            if isstring(states), states = cellstr(states); end
            if ~iscell(states)
                error('LINE:input:Model', 'states must be a collection of state names');
            end
            states = reshape(states, 1, []);
            for i = 1:numel(states)
                lal_identifier(states{i}, 'state name');
            end
            if isempty(states) || numel(unique(states)) ~= numel(states)
                error('LINE:input:Model', 'states must be nonempty and unique');
            end
            initial = opts.initial;
            if isstring(initial), initial = char(initial); end
            if ~ischar(initial) || ~any(strcmp(states, initial))
                error('LINE:input:Model', 'initial state must belong to the agent');
            end
            self.states = states;
            self.initial = initial;
        end

        function self = active(self, source, action, varargin)
            % ACTIVE(SOURCE, ACTION, 'rate', R, 'target', T, 'label', L, 'priority', P)
            %
            % A timed action at rate R (a number, or a function handle of the
            % joint-state view). PRIORITY orders the timed actions of this
            % agent: an action is disabled while one of the same agent with a
            % higher priority is enabled. LABEL renames the event in the
            % action tables (default 'Agent.action').
            opts = lal_nv(varargin, {'rate','target','label','priority'}, {'rate','target'});
            self.add_(source, action, opts.rate, opts.target, 'active', ...
                lal_getfield(opts, 'priority', 0), lal_getfield(opts, 'label', []));
        end

        function self = passive(self, source, action, varargin)
            % PASSIVE(SOURCE, ACTION, 'target', T, 'weight', W)  (W defaults to 1)
            opts = lal_nv(varargin, {'target','weight'}, {'target'});
            self.add_(source, action, lal_getfield(opts, 'weight', 1.0), opts.target, 'passive', 0, []);
        end

        function self = immediate(self, source, action, varargin)
            % IMMEDIATE(SOURCE, ACTION, 'target', T, 'weight', W, 'priority', P, 'label', L)
            %
            % A zero-time action. Immediate actions have maximal progress: in a
            % state where any is enabled, only those of the highest PRIORITY
            % fire, chosen in proportion to WEIGHT (default 1), and timed
            % actions wait. The vanishing states this creates are eliminated
            % by the solvers.
            opts = lal_nv(varargin, {'target','weight','priority','label'}, {'target'});
            self.add_(source, action, lal_getfield(opts, 'weight', 1.0), opts.target, 'immediate', ...
                lal_getfield(opts, 'priority', 0), lal_getfield(opts, 'label', []));
        end

        function self = command(self, action, varargin)
            % COMMAND(ACTION, 'role', R, 'rate', X, 'weight', W, 'guard', G, 'update', U, 'priority', P, 'label', L)
            %
            % A guarded command of a typed-variable agent. ROLE is 'active'
            % (default, needs RATE), 'passive' or 'immediate' (WEIGHT, default
            % 1). GUARD(v) and UPDATE(v) take the struct of the agent's
            % variables; UPDATE returns the struct of the variables it changes.
            if isempty(self.vars_)
                error('LINE:input:Model', 'command() applies to agents declared with vars; use active/passive/immediate');
            end
            opts = lal_nv(varargin, {'role','rate','weight','guard','update','priority','label'}, {});
            lal_identifier(action, 'action name');
            role = char(lal_getfield(opts, 'role', 'active'));
            if ~any(strcmp(role, {'active', 'passive', 'immediate'}))
                error('LINE:input:Model', 'role must be ''active'', ''passive'' or ''immediate''');
            end
            if strcmp(role, 'active')
                value = lal_getfield(opts, 'rate', []);
                if isempty(value)
                    error('LINE:input:Model', 'an active command needs a rate');
                end
            else
                value = lal_getfield(opts, 'weight', 1.0);
                if isempty(value), value = 1.0; end
            end
            priority = lal_getfield(opts, 'priority', 0);
            if ~lal_isint(priority)
                error('LINE:input:Model', 'priority must be an integer');
            end
            cmd = struct('action', char(action), 'role', role, 'value', {value}, ...
                'guard', {lal_getfield(opts, 'guard', [])}, 'update', {lal_getfield(opts, 'update', [])}, ...
                'priority', double(priority), 'label', {lal_getfield(opts, 'label', [])});
            if isempty(self.commands_)
                self.commands_ = cmd;
            else
                self.commands_(end+1) = cmd;
            end
        end

        function ref = action(self, name)
            % REF = ACTION(NAME) reference to an action of this agent
            lal_identifier(name, 'action name');
            name = char(name);
            known = any(strcmp({self.transitions_.action}, name));
            if ~known && ~isempty(self.commands_)
                known = any(strcmp({self.commands_.action}, name));
            end
            if ~known
                error('LINE:input:Model', 'Unknown action %s.%s', self.name, name);
            end
            ref = LALActionRef(self, name);
        end

        function self = setInitialDistribution(self, distribution)
            % SETINITIALDISTRIBUTION(P) start from a law over the states: a
            % struct or containers.Map state -> probability, or a vector in
            % state order.
            if ~isempty(self.vars_)
                error('LINE:input:Model', 'a typed-variable agent starts from its initial valuation');
            end
            if isstruct(distribution) || isa(distribution, 'containers.Map')
                [names, values] = lal_named_list(distribution, ...
                    sprintf('unknown state in the initial distribution of %s', self.name));
                if any(~ismember(names, self.states))
                    error('LINE:input:Model', 'unknown state in the initial distribution of %s', self.name);
                end
                p = zeros(1, numel(self.states));
                for k = 1:numel(names)
                    p(strcmp(self.states, names{k})) = double(values{k});
                end
            else
                p = reshape(double(distribution), 1, []);
            end
            if numel(p) ~= numel(self.states) || ~all(isfinite(p)) || any(p < 0) || abs(sum(p) - 1) > 1e-12
                error('LINE:input:Model', 'the initial distribution of %s must be a probability vector over its states', self.name);
            end
            self.initialDistribution_ = p;
            self.initial = self.states{find(p > 0, 1)};
        end

        function t = getTransitions(self)
            % T = GETTRANSITIONS() struct array (see lal_empty_transitions)
            t = self.transitions_;
        end

        function p = getInitialDistribution(self)
            p = self.initialDistribution_;
        end

        function rec = record(self)
            % REC = RECORD() immutable record used by the compiler and solvers
            %
            % See lal_agent_record for the fields. A typed-variable agent is
            % expanded here: its reachable valuations become its states and
            % its commands become transitions.
            if ~isempty(self.vars_)
                [names, values, labels, trans, initialLabel] = self.expandVars_();
                rec = lal_agent_record(self.name, labels, initialLabel, trans, [], false, [], [], [], ...
                    false, struct('names', {names}, 'values', {values}));
                return
            end
            current = {self.states, self.initial, self.transitions_};
            if self.unboundedQueue_ && ~isequal(current, self.unboundedTemplate_)
                error('LINE:input:Model', 'Unbounded queue transitions cannot be modified directly.');
            end
            qi = [];
            if ~isempty(self.queueInfo_) && isequal(current, self.queueTemplate_)
                qi = self.queueInfo_;
            end
            rec = lal_agent_record(self.name, self.states, self.initial, self.transitions_, ...
                self.initialDistribution_, self.unboundedQueue_, self.unboundedInitial_, qi, [], ...
                self.discrete_, []);
        end
    end

    methods (Static)
        function copies = array(prototype, n)
            % COPIES = ARRAY(PROTOTYPE, N) N copies of PROTOTYPE named
            % <name>_0 ... <name>_{N-1}; a transition or command label L
            % becomes L[i] in copy i.
            if ~isa(prototype, 'Agent') || ~isscalar(prototype)
                error('LINE:input:Model', 'array() replicates an Agent');
            end
            if ~lal_isint(n) || n < 1
                error('LINE:input:Model', 'n must be a positive integer');
            end
            copies = cell(1, n);
            for i = 1:n
                copies{i} = prototype.clone_(sprintf('%s_%d', prototype.name, i - 1), i - 1);
            end
        end
    end

    methods (Hidden)
        function add_(self, source, action, value, target, role, priority, label)
            lal_identifier(action, 'action name');
            if ~isempty(self.vars_)
                error('LINE:input:Model', 'a typed-variable agent declares guarded commands; use command');
            end
            source = char(source); target = char(target); action = char(action);
            if ~any(strcmp(self.states, source)) || ~any(strcmp(self.states, target))
                error('LINE:input:Model', 'Unknown state in %s', self.name);
            end
            if isstring(label) && isscalar(label), label = char(label); end
            if ~isempty(label) && ~ischar(label)
                error('LINE:input:Model', 'an action label must be a nonempty string');
            end
            if ischar(label) && isempty(label) && ~isnumeric(label)
                error('LINE:input:Model', 'an action label must be a nonempty string');
            end
            if isa(value, 'function_handle')
                % functional rate or weight: a function of the joint-state
                % view (LALStateView); its values are checked where evaluated
            elseif ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ~isfinite(value) || value <= 0
                error('LINE:input:Model', 'Rates and weights must be finite and positive');
            else
                value = double(value);
            end
            if ~lal_isint(priority)
                error('LINE:input:Model', 'priority must be an integer');
            end
            self.transitions_(end+1) = lal_transition(source, action, role, value, target, priority, label);
        end

        function appendRaw_(self, t)
            % Append transitions without the positivity check (zero-rate marks).
            for k = 1:numel(t)
                self.transitions_(end+1) = t(k);
            end
        end

        function setRaw_(self, transitions, initialDistribution, unbounded, unboundedInitial, queueInfo)
            % Used by Composition.fromString and the private record
            % constructors (LALRecords) to install a record's transitions.
            self.transitions_ = transitions;
            self.initialDistribution_ = initialDistribution;
            if nargin >= 4 && unbounded
                self.unboundedQueue_ = true;
                self.unboundedInitial_ = unboundedInitial;
                self.unboundedTemplate_ = {self.states, self.initial, self.transitions_};
            end
            if nargin >= 6 && ~isempty(queueInfo)
                self.queueInfo_ = queueInfo;
                self.queueTemplate_ = {self.states, self.initial, self.transitions_};
            end
        end

        function setInitialDistribution_(self, p)
            % Set the initial law without moving the initial state (records).
            self.initialDistribution_ = reshape(double(p), 1, []);
        end

        function setInitial_(self, s)
            % Set the initial state (records and embeddings).
            self.initial = char(s);
        end

        function clone = clone_(self, newName, index)
            % A deep copy under a new name; labels get the suffix [INDEX].
            if isempty(self.vars_)
                clone = Agent(newName, 'states', self.states, 'initial', self.initial);
            else
                clone = Agent(newName, 'states', {'s'}, 'initial', 's');
                clone.states = [];
                clone.initial = [];
                clone.vars_ = self.vars_;
                clone.initialVars_ = self.initialVars_;
            end
            t = self.transitions_;
            for k = 1:numel(t)
                t(k).label = Agent.suffixLabel_(t(k).label, index);
            end
            clone.transitions_ = t;
            clone.initialDistribution_ = self.initialDistribution_;
            clone.discrete_ = self.discrete_;
            c = self.commands_;
            for k = 1:numel(c)
                c(k).label = Agent.suffixLabel_(c(k).label, index);
            end
            clone.commands_ = c;
            % Python's Agent.array deep-copies the prototype, so the queue
            % record and the unbounded-queue template travel with the copy;
            % the templates keep the prototype's transitions, as there.
            clone.queueInfo_ = self.queueInfo_;
            clone.queueTemplate_ = self.queueTemplate_;
            clone.unboundedQueue_ = self.unboundedQueue_;
            clone.unboundedInitial_ = self.unboundedInitial_;
            clone.unboundedTemplate_ = self.unboundedTemplate_;
        end

        function initVars_(self, variables, initial)
            % Typed variables: names, finite domains and initial valuation.
            if isstruct(variables) && isscalar(variables)
                names = reshape(fieldnames(variables), 1, []);
                domains = reshape(struct2cell(variables), 1, []);
            elseif iscell(variables) && size(variables, 2) == 2
                names = reshape(variables(:, 1), 1, []);
                domains = reshape(variables(:, 2), 1, []);
            else
                error('LINE:input:Model', 'vars must map variable names to finite domains');
            end
            if isempty(names)
                error('LINE:input:Model', 'vars must map variable names to finite domains');
            end
            vars = struct('name', {}, 'values', {});
            for k = 1:numel(names)
                lal_identifier(names{k}, 'variable name');
                values = Agent.domainValues_(domains{k}, names{k});
                vars(end+1) = struct('name', char(names{k}), 'values', {values}); %#ok<AGROW>
            end
            if ~isstruct(initial) || ~isscalar(initial) || ...
                    ~isempty(setxor(fieldnames(initial), {vars.name}))
                error('LINE:input:Model', 'initial must give a value to every variable');
            end
            init = cell(1, numel(vars));
            for k = 1:numel(vars)
                init{k} = initial.(vars(k).name);
                if ~Agent.inDomain_(init{k}, vars(k).values)
                    error('LINE:input:Model', 'initial value of %s is outside its domain', vars(k).name);
                end
            end
            self.vars_ = vars;
            self.initialVars_ = init;
            self.commands_ = [];
            self.states = [];
            self.initial = [];
        end

        function [names, values, labels, trans, initialLabel] = expandVars_(self)
            % Enumerate the reachable valuations and expand the commands into
            % transitions, from the initial valuation (Python _expand_vars).
            names = {self.vars_.name};
            nv = numel(names);
            values = reshape(self.initialVars_, 1, nv);
            labels = {Agent.valuationLabel_(names, self.initialVars_)};
            initialLabel = labels{1};
            seen = containers.Map(labels{1}, 1);
            trans = lal_empty_transitions();
            cmds = self.commands_;
            k = 1;
            while k <= size(values, 1)
                v = cell2struct(reshape(values(k, :), [], 1), reshape(names, [], 1), 1);
                for c = 1:numel(cmds)
                    cmd = cmds(c);
                    if ~isempty(cmd.guard) && ~logical(cmd.guard(v))
                        continue
                    end
                    changes = struct();
                    if ~isempty(cmd.update)
                        changes = cmd.update(v);
                        if isempty(changes), changes = struct(); end
                    end
                    if ~isstruct(changes) || ~isscalar(changes) || any(~ismember(fieldnames(changes), names))
                        error('LINE:input:Model', 'the update of %s.%s must return a struct of its variables', ...
                            self.name, cmd.action);
                    end
                    nxt = values(k, :);
                    fn = fieldnames(changes);
                    for f = 1:numel(fn)
                        nxt{strcmp(names, fn{f})} = changes.(fn{f});
                    end
                    inside = true;
                    for f = 1:nv
                        if ~Agent.inDomain_(nxt{f}, self.vars_(f).values)
                            inside = false;
                            break
                        end
                    end
                    if ~inside
                        continue
                    end
                    val = cmd.value;
                    if isa(val, 'function_handle')
                        if abs(nargin(val)) >= 2
                            val = Agent.bindLocal_(val, v);
                        else
                            val = double(val(v));
                            if ~isscalar(val) || ~isfinite(val) || val < 0
                                error('LINE:input:Model', '%s.%s: rates and weights must be finite and nonnegative', ...
                                    self.name, cmd.action);
                            end
                            if val == 0
                                continue
                            end
                        end
                    else
                        val = double(val);
                    end
                    target = Agent.valuationLabel_(names, nxt);
                    if ~isKey(seen, target)
                        values(end+1, :) = nxt; %#ok<AGROW>
                        labels{end+1} = target; %#ok<AGROW>
                        seen(target) = numel(labels);
                    end
                    trans(end+1) = lal_transition(labels{k}, cmd.action, cmd.role, val, target, ...
                        cmd.priority, cmd.label); %#ok<AGROW>
                end
                k = k + 1;
            end
        end
    end

    methods (Static, Hidden)
        function label = suffixLabel_(label, index)
            if isempty(label)
                return
            end
            if iscell(label)
                % Python formats a tuple label as its repr: "('a', 'b')[i]"
                body = strjoin(cellfun(@(l) ['''' l ''''], label, 'UniformOutput', false), ', ');
                if isscalar(label), body = [body ',']; end
                label = sprintf('(%s)[%d]', body, index);
            else
                label = sprintf('%s[%d]', label, index);
            end
        end

        function f = bindLocal_(fn, local)
            % A functional rate f(v, view) with the local valuation bound.
            f = @(view) fn(local, view);
        end

        function values = domainValues_(domain, name)
            if isnumeric(domain) || islogical(domain)
                values = num2cell(reshape(domain, 1, []));
            elseif iscell(domain)
                values = reshape(domain, 1, []);
            elseif isstring(domain)
                values = cellstr(reshape(domain, 1, []));
            else
                error('LINE:input:Model', 'variable %s needs a nonempty domain of distinct values', name);
            end
            if isempty(values)
                error('LINE:input:Model', 'variable %s needs a nonempty domain of distinct values', name);
            end
            for i = 1:numel(values)
                for j = i+1:numel(values)
                    if isequal(values{i}, values{j})
                        error('LINE:input:Model', 'variable %s needs a nonempty domain of distinct values', name);
                    end
                end
            end
        end

        function tf = inDomain_(value, values)
            tf = false;
            for i = 1:numel(values)
                if isequal(values{i}, value)
                    tf = true;
                    return
                end
            end
        end

        function s = valuationLabel_(names, values)
            parts = cell(1, numel(names));
            for k = 1:numel(names)
                parts{k} = sprintf('%s=%s', names{k}, Agent.valueText_(values{k}));
            end
            s = strjoin(parts, ',');
        end

        function s = valueText_(v)
            if ischar(v)
                s = v;
            elseif isstring(v) && isscalar(v)
                s = char(v);
            elseif islogical(v) && isscalar(v)
                if v, s = 'true'; else, s = 'false'; end
            elseif isnumeric(v) && isscalar(v)
                s = sprintf('%.15g', v);
            else
                s = mat2str(v);
            end
        end
    end
end
