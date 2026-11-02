classdef MPHCodec
    % MPHCODEC  Codec of the marked PH, written as (alpha, S, exits) rather than as
    % the M3A cell it lowers to: writing the lowered cell would come back as a
    % plain MMAP and lose the process type. The lowering is the constructor's
    % job on read.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'MPH'}; end
        function c = types(), c = {'MPH'}; end
        function d = encode(dist, ~)
            d = configureDictionary('string','cell');
            d{'type'} = 'MPH';
            mphSpec = configureDictionary('string','cell');
            mphSpec{'alpha'} = linemodel.mat2json(dist.getAlpha());
            mphSpec{'S'} = linemodel.mat2json(dist.getSubgenerator());
            Kmarks = dist.getNumberOfTypes;
            exits = cell(1, Kmarks);
            for km = 1:Kmarks
                exits{km} = linemodel.mat2json(dist.getExitVector(km));
            end
            mphSpec{'exit'} = exits;
            d{'mph'} = mphSpec;
        end
        function dist = decode(d)
            dist = [];
            if ~(isfield(d, 'mph') && ~isempty(d.mph))
                return;
            end
            mphSpec = d.mph;
            mphAlpha = linemodel.json2mat(mphSpec.alpha);
            mphS = linemodel.json2mat(mphSpec.S);
            exitsRaw = mphSpec.exit;
            if isnumeric(exitsRaw)
                % jsondecode collapses equally-sized vectors into a (K x h) array
                Kmarks = size(exitsRaw, 1);
                exits = cell(1, Kmarks);
                for km = 1:Kmarks
                    exits{km} = reshape(exitsRaw(km, :), [], 1);
                end
            else
                if ~iscell(exitsRaw), exitsRaw = num2cell(exitsRaw); end
                exits = cell(1, numel(exitsRaw));
                for km = 1:numel(exitsRaw)
                    exits{km} = reshape(linemodel.json2mat(exitsRaw{km}), [], 1);
                end
            end
            dist = MPH(mphAlpha(:)', mphS, exits);
        end
    end
end
