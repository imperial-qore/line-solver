classdef ReplayerCodec
    % REPLAYERCODEC  Codec of the trace-driven Replayer: the trace file name and
    % mean, plus an APH fit as a fallback for a reader without the file.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Replayer'}; end
        function c = types(), c = {'Replayer'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'Replayer';
            params = configureDictionary('string','cell');
            params{'fileName'} = dist.getParam(1).paramValue;
            params{'mean'} = dist.getMean();
            d{'params'} = params;
            % Save APH fit as fallback
            aphDist = dist.fitAPH();
            if ~isempty(aphDist) && isa(aphDist, 'Distribution')
                d{'ph'} = linemodel.dist.PHCodec.phObject(aphDist.getParam(1).paramValue, ...
                    aphDist.getParam(2).paramValue);
            end
        end
        function dist = decode(d)
            dist = [];
            if ~linemodel.DistCodec.hasParams(d)
                return;
            end
            p = d.params;
            % Try to load from file first
            if isfield(p, 'fileName') && exist(p.fileName, 'file') == 2
                dist = Replayer(p.fileName);
                return;
            end
            % Fallback to APH if available
            if isfield(d, 'ph') && ~isempty(d.ph)
                ph = d.ph;
                alpha = ph.alpha;
                T = ph.T;
                if ~isvector(alpha), alpha = alpha(:)'; end
                dist = PH(alpha, T);
                return;
            end
            % Fallback to Exp with stored mean
            m = 1.0;
            if isfield(p, 'mean'), m = p.mean; end
            dist = Exp(1.0 / m);
        end
    end
end
