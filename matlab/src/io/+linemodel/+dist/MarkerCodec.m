classdef MarkerCodec
    % MARKERCODEC  Codec of the parameterless markers Disabled and Immediate.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Disabled','Immediate'}; end
        function c = types(), c = {'Disabled','Immediate'}; end
        function d = encode(~, cn)
            d = configureDictionary('string','cell');
            d{'type'} = cn;
        end
        function dist = decode(d)
            if strcmp(d.type, 'Disabled')
                dist = Disabled.getInstance();
            else
                dist = Immediate.getInstance();
            end
        end
    end
end
