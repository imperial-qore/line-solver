classdef DMAPCodec
    % DMAPCODEC  Codec of the discrete-time MAP. Distinct from MAP on the wire:
    % D0+D1 is stochastic, not an infinitesimal generator, so a reader must not
    % rebuild it as MAP.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'DMAP'}; end
        function c = types(), c = {'DMAP'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'DMAP';
            params = configureDictionary('string','cell');
            params{'D0'} = linemodel.mat2json(dist.getParam(1).paramValue);
            params{'D1'} = linemodel.mat2json(dist.getParam(2).paramValue);
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            dist = DMAP(linemodel.json2mat(d.params.D0), linemodel.json2mat(d.params.D1));
        end
    end
end
