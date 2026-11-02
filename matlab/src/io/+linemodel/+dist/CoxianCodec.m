classdef CoxianCodec
    % COXIANCODEC  Codec of Coxian and Cox2, both written as type Coxian (mu, phi).
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Coxian','Cox2'}; end
        function c = types(), c = {'Coxian'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'Coxian';
            params = configureDictionary('string','cell');
            params{'mu'} = dist.getMu()';
            params{'phi'} = dist.getPhi()';
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            p = d.params;
            dist = Coxian(p.mu(:)', p.phi(:)');
        end
    end
end
