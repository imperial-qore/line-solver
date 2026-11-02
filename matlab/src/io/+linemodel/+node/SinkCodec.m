classdef SinkCodec < linemodel.NodeCodecBase
    % SINKCODEC  model.json codec of Sink, the open-class exit.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Sink'}; end
        function c = types(), c = {'Sink'}; end

        function node = create(model, nd, name)
            node = Sink(model, name);
        end
    end
end
