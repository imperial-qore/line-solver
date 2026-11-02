classdef DiscreteSamplerCodec
    % DISCRETESAMPLERCODEC  Codec of DiscreteSampler (pmf p over support x).
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'DiscreteSampler'}; end
        function c = types(), c = {'DiscreteSampler'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'DiscreteSampler';
            params = configureDictionary('string','cell');
            params{'p'} = dist.getParam(1).paramValue(:)';
            params{'x'} = dist.getParam(2).paramValue(:)';
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            dist = DiscreteSampler(d.params.p(:)', d.params.x(:)');
        end
    end
end
