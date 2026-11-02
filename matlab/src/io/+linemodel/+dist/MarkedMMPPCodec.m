classdef MarkedMMPPCodec
    % MARKEDMMPPCODEC  Codec of MarkedMMPP, D = {D0, D11, ..., D1K}. It extends
    % MarkovModulated, not MarkedMAP, so it is not the MMAP codec -- see
    % _kb/09-ldes-and-cache.md
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'MarkedMMPP'}; end
        function c = types(), c = {'MarkedMMPP'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'MarkedMMPP';
            params = configureDictionary('string','cell');
            Km = dist.getNumberOfTypes;
            dArr = cell(1, Km + 1);
            dArr{1} = linemodel.mat2json(dist.getParam(1).paramValue);      % D0
            for km = 1:Km
                dArr{1+km} = linemodel.mat2json(dist.getParam(2+km).paramValue);   % D1k
            end
            params{'D'} = dArr;
            params{'K'} = Km;
            d{'params'} = params;
        end
        function dist = decode(d)
            % the ctor rebuilds the aggregate D1 from the K == length(D)-1 form
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            p = d.params;
            Dcell = linemodel.json2matcell(p.D);
            if isfield(p, 'K')
                Kmarks = p.K;
            else
                Kmarks = numel(Dcell) - 1;
            end
            dist = MarkedMMPP(Dcell, Kmarks);
        end
    end
end
