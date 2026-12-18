classdef Matching < Queue
    % A stochastic matching node with first-come-first-matched (FCFM) policy.
    %
    % MATCH = MATCHING(MODEL, NAME) adds to MODEL a node where jobs of
    % different open classes are paired off. The node carries an undirected
    % compatibility graph G between classes, set with SETCOMPATIBILITY. On a
    % class-r arrival:
    %   - if jobs of some class s with G(r,s) = 1 are waiting, the OLDEST of
    %     them is matched with the arrival and both leave the node at once,
    %     each following the routing of its own class (usually to a Sink);
    %   - otherwise the arrival joins the ordered buffer, or is dropped when
    %     the buffer already holds the capacity set with SETCAP.
    % The waiting jobs therefore always form an independent set of G. A
    % waiting job may renege after a per-class patience time, set with
    % SETPATIENCE(CLASS, DIST) (ImpatienceType.RENEGING only).
    %
    % This is the non-bipartite FCFM matching model of Comte (2022). Without
    % patience it has the order-independent product form solved exactly by
    % SolverNC (QSYS_MATCH_FCFM). SolverCTMC and SolverSSA solve it with or
    % without patience (any phase-type law), on the ordered word of waiting
    % (class, patience phase) pairs; both require a finite SETCAP.
    % A Matching node has no service time: per-class SETSERVICE is refused.
    %
    % Average measures reported for the node:
    %   QLen  mean number of waiting class-r jobs
    %   RespT mean time a class-r job spends at the node (0 when it is
    %         matched on arrival), QLen / accepted arrival rate
    %   Tput  rate at which class-r jobs leave the node matched
    %   Util  0 (no server)
    %
    % Example:
    %   model = Network('K3');
    %   source = Source(model, 'Source');
    %   match = Matching(model, 'Match');
    %   sink = Sink(model, 'Sink');
    %   c1 = OpenClass(model, 'C1'); c2 = OpenClass(model, 'C2'); c3 = OpenClass(model, 'C3');
    %   source.setArrival(c1, Exp(1)); source.setArrival(c2, Exp(1)); source.setArrival(c3, Exp(1));
    %   match.setCompatibility([0 1 1; 1 0 1; 1 1 0]);
    %   model.link(Network.serialRouting(source, match, sink));
    %   AvgTable = NC(model).getAvgTable   % QLen = 0.5 for each class
    %
    % References:
    %   Comte (2022). Stochastic non-bipartite matching models and
    %   order-independent loss queues. Stochastic Models 38(1):1-36.
    %
    % See also QSYS_MATCH_FCFM, QUEUE.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties
        compatibility;   % R x R logical class compatibility graph ([] = none set)
    end

    methods
        function self = Matching(model, name)
            % SELF = MATCHING(MODEL, NAME)
            if model.isJavaNative()
                line_error('LINE:unsupported:SchedStrategy_FCFM', mfilename, ...
                    'The Matching node is currently supported only in the MATLAB-native codebase.');
            end
            self@Queue(model, name, SchedStrategy.FCFM);
            self.compatibility = false(0, 0);
        end

        function setCompatibility(self, a, b, value)
            % SETCOMPATIBILITY(CLASS1, CLASS2) makes CLASS1 and CLASS2
            % compatible (an undirected edge of the graph).
            % SETCOMPATIBILITY(CLASS1, CLASS2, FALSE) removes the edge.
            % SETCOMPATIBILITY(G) sets the whole graph from an R x R
            % symmetric 0/1 matrix with a zero diagonal, R the number of
            % classes of the model, in class index order.
            if nargin == 2
                G = a;
                if ~isnumeric(G) && ~islogical(G)
                    line_error('LINE:input:Argument', mfilename, 'setCompatibility(G) requires a numeric or logical matrix.');
                end
                G = full(G) ~= 0;
                if size(G, 1) ~= size(G, 2)
                    line_error('LINE:input:Argument', mfilename, 'The compatibility matrix must be square.');
                end
                if any(diag(G))
                    line_error('LINE:input:Argument', mfilename, 'A class cannot be compatible with itself (the diagonal of G must be zero).');
                end
                if ~isequal(G, G')
                    line_error('LINE:input:Argument', mfilename, 'The compatibility graph is undirected: G must be symmetric.');
                end
                self.compatibility = G;
            else
                if nargin < 4
                    value = true;
                end
                if ~isa(a, 'JobClass') || ~isa(b, 'JobClass')
                    line_error('LINE:input:Argument', mfilename, 'setCompatibility(CLASS1, CLASS2) requires two job classes.');
                end
                i = a.index; j = b.index;
                if i == j
                    line_error('LINE:input:Argument', mfilename, 'A class cannot be compatible with itself.');
                end
                n = max([size(self.compatibility, 1), i, j]);
                G = false(n);
                m = size(self.compatibility, 1);
                G(1:m, 1:m) = self.compatibility;
                G(i, j) = logical(value);
                G(j, i) = logical(value);
                self.compatibility = G;
            end
            self.model.setInitialized(false);
        end

        function G = getCompatibility(self, R)
            % G = GETCOMPATIBILITY() returns the compatibility graph as an
            % R x R logical matrix, R the number of classes of the model.
            if nargin < 2
                R = self.model.getNumberOfClasses();
            end
            G = false(R);
            m = min(size(self.compatibility, 1), R);
            G(1:m, 1:m) = self.compatibility(1:m, 1:m);
            if size(self.compatibility, 1) > R && any(any(self.compatibility(R+1:end, :)))
                line_error('LINE:input:Argument', mfilename, ...
                    'The compatibility graph of node %s refers to classes the model does not have.', self.name);
            end
        end

        function setService(self, varargin)
            % SETSERVICE is not available: a Matching node has no service time.
            line_error('LINE:input:Argument', mfilename, ...
                'A Matching node has no service time; jobs leave when they are matched. Use setCompatibility and, optionally, setPatience.');
        end
    end
end
