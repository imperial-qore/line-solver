classdef RAPCodec
    % RAPCODEC  Codec of the rational arrival process (H0, H1).
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'RAP'}; end
        function c = types(), c = {'RAP'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'RAP';
            params = configureDictionary('string','cell');
            params{'H0'} = linemodel.mat2json(dist.getParam(1).paramValue);
            params{'H1'} = linemodel.mat2json(dist.getParam(2).paramValue);
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            dist = RAP(linemodel.json2mat(d.params.H0), linemodel.json2mat(d.params.H1));
        end
    end
end
