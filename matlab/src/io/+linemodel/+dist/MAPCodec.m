classdef MAPCodec
    % MAPCODEC  Codec of MAP, carried in the "map" object (D0, D1).
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'MAP'}; end
        function c = types(), c = {'MAP'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'MAP';
            mapSpec = configureDictionary('string','cell');
            mapSpec{'D0'} = linemodel.mat2json(dist.getParam(1).paramValue);
            mapSpec{'D1'} = linemodel.mat2json(dist.getParam(2).paramValue);
            d{'map'} = mapSpec;
        end
        function dist = decode(d)
            dist = [];
            if ~(isfield(d, 'map') && ~isempty(d.map))
                return;
            end
            dist = MAP(d.map.D0, d.map.D1);
        end
    end
end
