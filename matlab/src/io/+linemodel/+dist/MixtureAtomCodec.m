classdef MixtureAtomCodec
    % MIXTUREATOMCODEC  Codec of the wrappers that add an atom to a continuous
    % law: MassAtOrigin, {"type": "MassAtOrigin", "params": {"p0": p},
    % "dist": {...}}, and Defective, {"type": "Defective", "params":
    % {"pInf": p}, "dist": {...}}, the inner law encoded recursively.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'MassAtOrigin', 'Defective'}; end
        function c = types(), c = {'MassAtOrigin', 'Defective'}; end
        function d = encode(dist, cn)
            d = configureDictionary('string','cell');
            d{'type'} = cn;
            params = configureDictionary('string','cell');
            params{linemodel.dist.MixtureAtomCodec.atomName(cn)} = dist.getParam(1).paramValue;
            d{'params'} = params;
            d{'dist'} = linemodel.DistCodec.encode(dist.getInner());
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d) || ~isfield(d, 'dist')
                return;
            end
            name = linemodel.dist.MixtureAtomCodec.atomName(char(d.type));
            inner = linemodel.DistCodec.decode(d.dist);
            p = d.params.(name);
            if strcmp(d.type, 'MassAtOrigin')
                dist = MassAtOrigin(inner, p);
            else
                dist = Defective(inner, p);
            end
        end
    end

    methods (Static, Access = private)
        function n = atomName(cn)
            if strcmp(cn, 'MassAtOrigin')
                n = 'p0';
            else
                n = 'pInf';
            end
        end
    end
end
