classdef MECodec
    % MECODEC  Codec of ME and CME. CME goes on the wire as its (alpha, A) ME
    % representation; the subclass tag is not preserved.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'ME','CME'}; end
        function c = types(), c = {'ME'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'ME';
            params = configureDictionary('string','cell');
            alphaME = dist.getParam(1).paramValue;
            params{'alpha'} = num2cell(double(full(alphaME(:)')));
            params{'A'} = linemodel.mat2json(dist.getParam(2).paramValue);
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            dist = ME(d.params.alpha(:)', linemodel.json2mat(d.params.A));
        end
    end
end
