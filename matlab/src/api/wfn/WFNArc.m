classdef WFNArc < handle
    % WFNArc - An arc in a Workflow Net.
    %
    % WFNArc represents a directed arc between a place and a transition,
    % or between a transition and a place. Arcs have a weight (multiplicity).
    %
    % Properties:
    %   source    - Source node (WFNPlace or WFNTransition)
    %   target    - Target node (WFNPlace or WFNTransition)
    %   weight    - Arc weight/multiplicity
    %   workflowNet - Parent WorkflowNet
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties
        source;
        target;
        weight = 1;
    end

    properties (SetAccess = private)
        workflowNet;
    end

    methods
        function self = WFNArc(workflowNet, source, target, weight)
            % WFNArc Create a new WFNArc
            %
            % SELF = WFNArc(WORKFLOWNET, SOURCE, TARGET, WEIGHT)

            if nargin < 3
                line_error('LINE:input:Argument', mfilename, ...
                    'WorkflowNet, source, and target are required.');
            end

            self.workflowNet = workflowNet;
            self.source = source;
            self.target = target;

            if nargin >= 4
                if weight <= 0
                    line_error('LINE:input:Argument', mfilename, ...
                        'Arc weight must be positive.');
                end
                self.weight = weight;
            end
        end

        function setWeight(self, weight)
            % SETWEIGHT Set the arc weight
            %
            % SETWEIGHT(SELF, WEIGHT)

            if weight <= 0
                line_error('LINE:input:Argument', mfilename, ...
                    'Arc weight must be positive.');
            end
            self.weight = weight;
        end
    end
end
