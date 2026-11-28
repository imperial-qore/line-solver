classdef LALNodeRef
    % LALNODEREF An action of a node of an embedded LINE model
    %
    % Returned by Composition.action(node, event, jobclass); the MATLAB twin
    % of line_solver.lal.builder.NodeRef. KEY is the LALNodeEvent
    % (node, EventType, class | mode) and PART the name of the embedded part
    % that owns the node. Used as an endpoint of Composition.synchronize and
    % to name an action in getAvgAct / getActAvg / hide.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.
    properties (SetAccess = private)
        part
        key
    end
    methods
        function self = LALNodeRef(part, key)
            self.part = char(part);
            self.key = key;
        end
        function s = label(self)
            % S = LABEL() the table label of the node action
            s = self.key.label();
        end
    end
end
