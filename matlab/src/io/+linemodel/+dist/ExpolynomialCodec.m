classdef ExpolynomialCodec
    % EXPOLYNOMIALCODEC  Codec of Expolynomial: a nested object, mirroring the Python
    % writer (the density is an expolynomial expression string, not a numeric
    % parameter). "Inf" carries an unbounded latest firing time.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Expolynomial'}; end
        function c = types(), c = {'Expolynomial'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'Expolynomial';
            ep = configureDictionary('string','cell');
            ep{'density'} = dist.getParam(1).paramValue;
            ep{'eft'} = dist.getParam(2).paramValue;
            lft = dist.getParam(3).paramValue;
            if isfinite(lft)
                ep{'lft'} = lft;
            else
                ep{'lft'} = 'Inf';
            end
            d{'expolynomial'} = ep;
        end
        function dist = decode(d)
            ep = d.expolynomial;
            if ischar(ep.lft) || isstring(ep.lft)
                lft = Inf;
            else
                lft = double(ep.lft);
            end
            dist = Expolynomial(ep.density, double(ep.eft), lft);
        end
    end
end
