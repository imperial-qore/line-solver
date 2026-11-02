classdef MarkedMAPCodec
    % MARKEDMAPCODEC  Codec of MarkedMAP, written as type MMAP with {D0, per-mark
    % D1k}; the aggregate D1 is rebuilt on load by the constructor
    % (K == length(D)-1 form).
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'MarkedMAP'}; end
        function c = types(), c = {'MMAP'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'MMAP';
            mmapSpec = configureDictionary('string','cell');
            mmapSpec{'D0'} = linemodel.mat2json(dist.getParam(1).paramValue);
            Kmarks = dist.getNumberOfTypes;
            d1k = cell(1, Kmarks);
            for km = 1:Kmarks
                d1k{km} = linemodel.mat2json(dist.getParam(2+km).paramValue);
            end
            mmapSpec{'D1k'} = d1k;
            d{'mmap'} = mmapSpec;
        end
        function dist = decode(d)
            dist = [];
            if ~(isfield(d, 'mmap') && ~isempty(d.mmap))
                return;
            end
            mmapSpec = d.mmap;
            D0 = mmapSpec.D0;
            d1k = mmapSpec.D1k;
            if isnumeric(d1k)
                % jsondecode collapses equally-sized matrices into an ND array:
                % (K x n x n) with marks along the first dimension
                Kmarks = size(d1k, 1);
                Dcell = cell(1, 1 + Kmarks);
                Dcell{1} = D0;
                for km = 1:Kmarks
                    Dcell{1+km} = squeeze(d1k(km, :, :));
                end
            else
                if ~iscell(d1k), d1k = num2cell(d1k); end
                Dcell = [{D0}, d1k(:)'];
            end
            dist = MarkedMAP(Dcell, numel(Dcell)-1);
        end
    end
end
