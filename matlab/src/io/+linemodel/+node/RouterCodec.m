classdef RouterCodec < linemodel.NodeCodecBase
    % ROUTERCODEC  model.json codec of Router, the routing-only node.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Router'}; end
        function c = types(), c = {'Router'}; end

        function node = create(model, nd, name)
            node = Router(model, name);
        end
    end
end
