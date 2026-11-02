classdef BMMAPtCodec
    % BMMAPTCODEC  Codec of the batch marked time-inhomogeneous MAP. Mark-major then
    % batch then segment: D1kb{c}{b}{j} releases b jobs of mark c in segment j.
    % The mark index stays outermost so the key extends the MMAPt 'D1k' rather
    % than reshaping it, and the batch axis is DENSE in b = 1..B exactly as
    % BMAP's own 'D' is. The derived per-mark and aggregate blocks are NOT
    % written: the constructor rebuilds them, so the document cannot carry a sum
    % that disagrees with its own parts.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'BMMAPt'}; end
        function c = types(), c = {'BMMAPt'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'BMMAPt';
            params = configureDictionary('string','cell');
            schedBp = double(dist.getBreakpoints());
            params{'breakpoints'} = num2cell(schedBp(:)');
            params{'D0'} = dist.getD0Segments();
            Kmarks = dist.getNumberOfTypes;
            Bmax = dist.getMaxBatchSize;
            blocks = cell(1, Kmarks);
            for km = 1:Kmarks
                perMark = cell(1, Bmax);
                for bb = 1:Bmax
                    perMark{bb} = dist.getBatchSegments(km, bb);
                end
                blocks{km} = perMark;
            end
            params{'D1kb'} = blocks;
            params{'cyclic'} = dist.isCyclic();
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            p = d.params;
            blocks = linemodel.json2markbatchcellseq(p.D1kb);
            dist = BMMAPt(p.breakpoints(:)', linemodel.json2matcellseq(p.D0), blocks, ...
                linemodel.DistCodec.cyclic(p));
        end
    end
end
