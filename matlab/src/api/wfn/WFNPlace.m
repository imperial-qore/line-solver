classdef WFNPlace < handle
    % WFNPlace - A place in a Workflow Net.
    %
    % WFNPlace represents a place in a workflow net, which can hold tokens
    % that enable transitions to fire.
    %
    % Properties:
    %   name             - Place name
    %   initialMarking   - Initial token count
    %   index            - Internal index
    %   workflowNet      - Parent WorkflowNet
    %   networkPlace     - Corresponding Place in compiled Network (if any)
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties
        name;
        initialMarking = 0;
        index = 0;
    end

    properties (SetAccess = private)
        workflowNet;
    end

    properties (Hidden)
        networkPlace;
    end

    methods
        function self = WFNPlace(workflowNet, name, initialMarking)
            % WFNPlace Create a new WFNPlace
            %
            % SELF = WFNPlace(WORKFLOWNET, NAME, INITIALMARKING)

            if nargin < 2
                line_error('LINE:input:Argument', mfilename, ...
                    'WorkflowNet and name are required.');
            end
            if nargin < 3
                initialMarking = 0;
            end

            self.workflowNet = workflowNet;
            self.name = name;
            self.initialMarking = initialMarking;
        end

        function setInitialMarking(self, marking)
            % SETINITIALMARKING Set the initial marking
            %
            % SETINITIALMARKING(SELF, MARKING)

            if marking < 0
                line_error('LINE:input:Argument', mfilename, ...
                    'Initial marking cannot be negative.');
            end
            self.initialMarking = marking;
        end
    end
end
