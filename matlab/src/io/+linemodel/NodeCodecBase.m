classdef NodeCodecBase
    % NODECODECBASE  Defaults of a node codec (see linemodel.NodeCodec): a node
    % type with nothing beyond the fields every node shares overrides only
    % classes(), types() and create().
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function nj = encode(~, nj, ~)
            % NJ = ENCODE(NODE, NJ, CTX) add the node type's own fields to NJ.
        end
        function link(~, ~, ~)
            % LINK(NODE, ND, CTX) restore node-to-node references, after every
            % node exists and before any class does. CTX.node_map, CTX.model.
        end
        function configure(~, ~, ~)
            % CONFIGURE(NODE, ND, CTX) restore the node type's own fields, after
            % classes and service processes. CTX.node_map, .class_map, .model.
        end
        function finish(~, ~, ~)
            % FINISH(NODE, ND, CTX) restore what needs every node's
            % configuration first (a Transition's modes). Same CTX.
        end
    end
end
