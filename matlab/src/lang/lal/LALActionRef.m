classdef LALActionRef
    % LALACTIONREF A named action belonging to a particular Agent instance
    %
    % Returned by Agent.action(name); the MATLAB twin of the Python
    % line_solver.lal.builder.ActionRef. Used as an endpoint of
    % Composition.synchronize and Composition.synchronizeMin.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.
    properties (SetAccess = private)
        agent
        name
    end
    methods
        function self = LALActionRef(agent, name)
            self.agent = agent;
            self.name = name;
        end
        function key = endpoint(self)
            % KEY = ENDPOINT() endpoint key 'Agent.action'
            key = [self.agent.name '.' self.name];
        end
    end
end
