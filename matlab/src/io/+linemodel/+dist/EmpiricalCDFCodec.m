classdef EmpiricalCDFCodec
    % EMPIRICALCDFCODEC  Codec of EmpiricalCDF. Its data is [F, x] rows (cdf value,
    % support point), as assembled by the two-argument ctor; the two columns go
    % on the wire separately.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'EmpiricalCDF'}; end
        function c = types(), c = {'EmpiricalCDF'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'EmpiricalCDF';
            params = configureDictionary('string','cell');
            ecdf = dist.data;
            params{'F'} = ecdf(:, 1)';
            params{'x'} = ecdf(:, 2)';
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            dist = EmpiricalCDF(d.params.x(:), d.params.F(:));
        end
    end
end
