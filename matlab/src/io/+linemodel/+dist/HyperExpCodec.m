classdef HyperExpCodec
    % HYPEREXPCODEC  Codec of HyperExp, in two wire forms: 2-phase (scalar p) and
    % n-phase (vector p, lambda). param2/param3 both store the FULL n-phase rate
    % vector -- see _kb/09-ldes-and-cache.md
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'HyperExp'}; end
        function c = types(), c = {'HyperExp'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'HyperExp';
            params = configureDictionary('string','cell');
            p = dist.getParam(1).paramValue;
            l1 = dist.getParam(2).paramValue;
            l2 = dist.getParam(3).paramValue;
            if isscalar(p)
                params{'p'} = [p, 1-p];
                params{'lambda'} = [l1, l2];
            else
                params{'p'} = p(:)';
                if isscalar(l1) && isscalar(l2)
                    params{'lambda'} = [l1, l2];
                else
                    % n-phase: param2 already holds all n rates (param3 duplicates it)
                    params{'lambda'} = l1(:)';
                end
            end
            d{'params'} = params;
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            p = d.params;
            pv = p.p(:)';
            lv = p.lambda(:)';
            if isscalar(pv)
                dist = HyperExp(pv, lv(1), lv(2));
            elseif numel(pv) == 2 && numel(lv) == 2
                dist = HyperExp(pv(1), lv(1), lv(2));
            else
                if numel(pv) ~= numel(lv)
                    line_error('LINE:input:Format', 'linemodel_load', sprintf(...
                        'HyperExp has %d probabilities but %d rates.', numel(pv), numel(lv)));
                end
                dist = HyperExp(pv, lv);
            end
        end
    end
end
