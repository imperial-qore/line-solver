classdef MarkedTimedCodec
    % MARKEDTIMEDCODEC  Codec of the marked time-inhomogeneous MMAPt and MPHt.
    % Mark-major nesting: D1k{c}{j} (resp. exit{c}{j}) is mark c in segment j.
    % The mark index is outermost so the key matches the stationary MMAP's own
    % 'D1k', which is also mark-indexed, and each mark's segments go through the
    % same per-segment read the unmarked schedules use.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'MMAPt','MPHt'}; end
        function c = types(), c = {'MMAPt','MPHt'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = class(dist);
            params = configureDictionary('string','cell');
            schedBp = double(dist.getBreakpoints());
            params{'breakpoints'} = num2cell(schedBp(:)');
            Kmarks = dist.getNumberOfTypes;
            blocks = cell(1, Kmarks);
            if isa(dist,'MMAPt')
                params{'D0'} = dist.getD0Segments();
                for km = 1:Kmarks
                    blocks{km} = dist.getD1Segments(km);
                end
                params{'D1k'} = blocks;
            else
                aseg = dist.getAlphaSegments();
                for zz = 1:numel(aseg)
                    aseg{zz} = aseg{zz}(:)';
                end
                params{'alpha'} = aseg;
                params{'S'} = dist.getSSegments();
                for km = 1:Kmarks
                    eseg = dist.getExitSegments(km);
                    for zz = 1:numel(eseg)
                        eseg{zz} = eseg{zz}(:)';
                    end
                    blocks{km} = eseg;
                end
                params{'exit'} = blocks;
            end
            params{'cyclic'} = dist.isCyclic();
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            p = d.params;
            cyc = linemodel.DistCodec.cyclic(p);
            if strcmp(d.type, 'MMAPt')
                blocks = linemodel.json2markcellseq(p.D1k);
                dist = MMAPt(p.breakpoints(:)', linemodel.json2matcellseq(p.D0), blocks, cyc);
            else
                segA = linemodel.json2matcellseq(p.alpha);
                for zz = 1:numel(segA)
                    segA{zz} = segA{zz}(:)';
                end
                blocks = linemodel.json2markcellseq(p.exit);
                for km = 1:numel(blocks)
                    for zz = 1:numel(blocks{km})
                        blocks{km}{zz} = blocks{km}{zz}(:);
                    end
                end
                dist = MPHt(p.breakpoints(:)', segA, linemodel.json2matcellseq(p.S), blocks, cyc);
            end
        end
    end
end
