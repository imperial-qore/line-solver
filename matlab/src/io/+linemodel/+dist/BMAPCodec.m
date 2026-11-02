classdef BMAPCodec
    % BMAPCODEC  Codec of the batch MAP, D = {D0, D1, ..., Dk} with Dk driving
    % batches of size k. Must never be emitted as an MMAP (its mark index is a
    % batch size, not a class) -- see _kb/09-ldes-and-cache.md
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'BMAP'}; end
        function c = types(), c = {'BMAP'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'BMAP';
            params = configureDictionary('string','cell');
            Kb = dist.getNumberOfTypes;
            dArr = cell(1, Kb + 1);
            dArr{1} = linemodel.mat2json(dist.getParam(1).paramValue);      % D0
            for kb = 1:Kb
                dArr{1+kb} = linemodel.mat2json(dist.getParam(2+kb).paramValue);   % Dk, batch size k
            end
            params{'D'} = dArr;
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            dist = BMAP(linemodel.json2matcell(d.params.D));
        end
    end
end
