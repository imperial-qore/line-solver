classdef PHCodec
    % PHCODEC  Codec of PH and APH, carried in the "ph" object (alpha, T). It is also
    % the representation read from ANY document carrying "ph" (see
    % DistCodec.REPRESENTATIONS), which is how a Replayer's APH fit comes back.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'PH','APH'}; end
        function c = types(), c = {'PH','APH'}; end
        function d = encode(dist, cn)
            % Keep the concrete class: an APH written back as a generic PH is a
            % lossy downgrade, since solver feature sets admit APH but not PH.
            d = configureDictionary('string','cell');
            d{'type'} = cn;
            d{'ph'} = linemodel.dist.PHCodec.phObject(dist.getInitProb(), dist.getSubgenerator());
        end
        function dist = decode(d)
            dist = [];
            if ~(isfield(d, 'ph') && ~isempty(d.ph))
                return;
            end
            ph = d.ph;
            alpha = ph.alpha;
            T = ph.T;
            alpha = alpha(:)';  % Ensure row vector (jsondecode returns column vectors)
            if strcmp(d.type, 'APH')
                dist = APH(alpha, T);
            else
                dist = PH(alpha, T);
            end
        end
        function ph = phObject(alpha, T)
            % PH = PHOBJECT(ALPHA, T) the "ph" object of the wire format.
            ph = configureDictionary('string','cell');
            if isvector(alpha)
                ph{'alpha'} = num2cell(double(full(alpha(:)')));
            else
                ph{'alpha'} = linemodel.mat2json(alpha);
            end
            ph{'T'} = linemodel.mat2json(T);
        end
    end
end
