classdef LALStateView
    % LALSTATEVIEW Read-only view of a joint LAL state, for functional rates and rewards
    %
    % MATLAB twin of line_solver.lal.core.StateView. A functional rate or
    % weight (a function handle given to Agent.active/passive/immediate or
    % Agent.command) and a reward declared with Composition.setReward receive
    % one of these views:
    %   view.get(AGENT) or view(AGENT)  local state of AGENT: its state name
    %                                   (char), a struct of its variables for
    %                                   a typed-variable agent, or the global
    %                                   state index of an embedded LINE model
    %   view.has(AGENT)                 true when AGENT is a part of the view
    %   view.node(PART, NODE)           state row of a stateful node of an
    %                                   embedded LINE model, as in LINE's
    %                                   state space
    %   view.jobs(PART, NODE[, CLASS])  jobs at that node: total, or of one
    %                                   class (object or name)
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (Access = private)
        index_   % containers.Map agent name -> column of the joint state
        state_   % joint state row (local indices / global embedded indices)
        model_   % the model record (Composition.getModel)
    end

    methods
        function self = LALStateView(index, state, model)
            self.index_ = index;
            self.state_ = state;
            self.model_ = model;
        end

        function v = get(self, name)
            % V = GET(AGENT) local state of an agent
            name = char(name);
            if ~isKey(self.index_, name)
                error('LINE:input:Argument', 'the composition has no agent %s', name);
            end
            i = self.index_(name);
            a = self.model_.agents(i);
            s = self.state_(i);
            if ~isempty(a.embedded)
                v = s;
            elseif ~isempty(a.vars)
                v = cell2struct(reshape(a.vars.values(s, :), [], 1), reshape(a.vars.names, [], 1), 1);
            else
                v = a.states{s};
            end
        end

        function tf = has(self, name)
            % TF = HAS(AGENT)
            tf = isKey(self.index_, char(name));
        end

        function row = node(self, agent, node)
            % ROW = NODE(PART, NODE) state row of a node of an embedded LINE model
            emb = self.embedded_(agent);
            [~, ~, row] = emb.nodeRow(self.state_(self.index_(char(agent))), node);
        end

        function n = jobs(self, agent, node, jobclass)
            % N = JOBS(PART, NODE[, CLASS]) jobs at a node of an embedded LINE model
            emb = self.embedded_(agent);
            [sn, ind, row] = emb.nodeRow(self.state_(self.index_(char(agent))), node);
            [~, nir] = State.toMarginal(sn, ind, row);
            nir = nir(1, :);
            if nargin < 4 || isempty(jobclass)
                n = sum(nir);
                return
            end
            if ischar(jobclass) || isstring(jobclass)
                cname = char(jobclass);
            else
                cname = jobclass.getName();
            end
            r = find(strcmp(sn.classnames, cname), 1);
            if isempty(r)
                error('LINE:input:Argument', 'the embedded model %s has no class %s', char(agent), cname);
            end
            n = nir(r);
        end

        function varargout = subsref(self, s)
            % VIEW(AGENT) is VIEW.GET(AGENT)
            if strcmp(s(1).type, '()') && isscalar(s(1).subs) && ...
                    (ischar(s(1).subs{1}) || (isstring(s(1).subs{1}) && isscalar(s(1).subs{1})))
                out = self.get(s(1).subs{1});
                if numel(s) > 1
                    out = subsref(out, s(2:end));
                end
                varargout = {out};
            else
                [varargout{1:nargout}] = builtin('subsref', self, s);
            end
        end
    end

    methods (Access = private)
        function emb = embedded_(self, agent)
            agent = char(agent);
            if ~isKey(self.index_, agent)
                error('LINE:input:Argument', 'the composition has no part %s', agent);
            end
            emb = self.model_.agents(self.index_(agent)).embedded;
            if isempty(emb)
                error('LINE:input:Argument', '%s is not an embedded LINE model', agent);
            end
        end
    end
end
