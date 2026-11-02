classdef TimedCodec
    % TIMEDCODEC  Codec of the time-inhomogeneous MAPt and PHt. Segment matrices go
    % out as a cell of matrices, one per segment, so a single-segment schedule
    % keeps its nesting instead of collapsing.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'MAPt','PHt'}; end
        function c = types(), c = {'MAPt','PHt'}; end
        function d = encode(dist, cn)
            d = configureDictionary('string','cell');
            d{'type'} = cn;
            params = configureDictionary('string','cell');
            schedBp = double(dist.getBreakpoints());
            params{'breakpoints'} = num2cell(schedBp(:)');
            if isa(dist,'MAPt')
                params{'D0'} = dist.getD0Segments();
                params{'D1'} = dist.getD1Segments();
            else
                aseg = dist.getAlphaSegments();
                for zz = 1:numel(aseg)
                    aseg{zz} = aseg{zz}(:)';
                end
                params{'alpha'} = aseg;
                params{'S'} = dist.getSSegments();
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
            if strcmp(d.type, 'MAPt')
                segA = linemodel.json2matcellseq(p.D0);
                segB = linemodel.json2matcellseq(p.D1);
                dist = MAPt(p.breakpoints(:)', segA, segB, cyc);
            else
                segA = linemodel.json2matcellseq(p.alpha);
                for zz = 1:numel(segA)
                    segA{zz} = segA{zz}(:)';
                end
                segB = linemodel.json2matcellseq(p.S);
                dist = PHt(p.breakpoints(:)', segA, segB, cyc);
            end
        end
    end
end
