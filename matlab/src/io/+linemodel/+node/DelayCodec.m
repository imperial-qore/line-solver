classdef DelayCodec < linemodel.NodeCodecBase
    % DELAYCODEC  model.json codec of Delay, the infinite-server station.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Delay'}; end
        function c = types(), c = {'Delay'}; end

        function node = create(model, nd, name)
            node = Delay(model, name);
        end
    end
end
