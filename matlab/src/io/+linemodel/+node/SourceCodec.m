classdef SourceCodec < linemodel.NodeCodecBase
    % SOURCECODEC  model.json codec of Source, the open-class arrival point.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Source'}; end
        function c = types(), c = {'Source'}; end

        function node = create(model, nd, name)
            node = Source(model, name);
        end
    end
end
