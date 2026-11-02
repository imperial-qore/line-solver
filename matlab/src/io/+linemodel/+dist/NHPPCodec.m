classdef NHPPCodec
    % NHPPCODEC  Codec of the piecewise-constant non-homogeneous Poisson process.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'NHPP'}; end
        function c = types(), c = {'NHPP'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'NHPP';
            params = configureDictionary('string','cell');
            % num2cell keeps a single-segment (1x1) rate vector from collapsing to
            % a JSON scalar, which the Gson reader would reject.
            nhppBp = double(dist.getBreakpoints());
            nhppRt = double(dist.getRates());
            params{'breakpoints'} = num2cell(nhppBp(:)');
            params{'rates'} = num2cell(nhppRt(:)');
            params{'cyclic'} = dist.isCyclic();
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            p = d.params;
            dist = NHPP(p.breakpoints(:)', p.rates(:)', linemodel.DistCodec.cyclic(p));
        end
    end
end
