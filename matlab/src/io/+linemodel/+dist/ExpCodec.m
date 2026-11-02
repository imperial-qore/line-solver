classdef ExpCodec
    % EXPCODEC  Codec of Exp. 'lambda' is canonical; 'rate' is accepted on read
    % (the manual's published LQN example uses it, and Python honours it).
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Exp'}; end
        function c = types(), c = {'Exp'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'Exp';
            params = configureDictionary('string','cell');
            params{'lambda'} = dist.getParam(1).paramValue;
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            p = d.params;
            if isfield(p, 'lambda')
                lam = p.lambda;
            elseif isfield(p, 'rate')
                lam = p.rate;
            else
                line_error('LINE:input:Format', 'linemodel_load', 'Exp distribution has neither "lambda" nor "rate".');
            end
            dist = Exp(lam);
        end
    end
end
