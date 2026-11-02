classdef DistCodec
    % DISTCODEC  The model.json codec of every distribution, as a registry.
    %
    % One codec class per distribution family lives in +linemodel/+dist and
    % carries BOTH directions, so adding a distribution to the interchange is
    % one new file there (or one row of +dist/ScalarCodec.m for a family that is a
    % plain list of scalar parameters), with no edit to linemodel_save or
    % linemodel_load. Each codec class defines four static methods:
    %
    %   classes()   MATLAB class names it writes (builtin('class', dist))
    %   types()     wire "type" values it reads
    %   encode(dist, cn)  -> dictionary for the JSON writer
    %   decode(d)         -> Distribution, or [] when the document does not
    %                        carry this codec's representation
    %
    % The registry is built once by scanning the package, and refuses a class
    % or a type claimed by two codecs.
    %
    % DECODE ORDER is part of the format and is the one linemodel_load always
    % had: the codec named by d.type first, then the type-independent
    % representations (REPRESENTATIONS: ph, map, mph, mmap, in that order), then
    % a 'fit' specification, then a mean/SCV fallback for a type this reader
    % does not know.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (Constant)
        % field of the document -> codec reading it whatever its type
        REPRESENTATIONS = {'ph', 'linemodel.dist.PHCodec'; 'map', 'linemodel.dist.MAPCodec'; ...
            'mph', 'linemodel.dist.MPHCodec'; 'mmap', 'linemodel.dist.MarkedMAPCodec'};
    end

    methods (Static)
        function d = encode(dist)
            % D = ENCODE(DIST) the dictionary written for DIST ([] for none).
            if isempty(dist)
                d = [];
                return;
            end
            cn = builtin('class', dist);
            [byClass, ~] = linemodel.DistCodec.registry();
            if isKey(byClass, cn)
                codec = byClass(cn);
                d = feval([codec '.encode'], dist, cn);
                return;
            end
            % Unmatched type: warn and emit real type name + mean/SCV, not a silently mislabeled Exp -- see _kb/09-ldes-and-cache.md
            line_warning('linemodel_save', sprintf(['Distribution "%s" has no JSON representation; ' ...
                'saving its mean and SCV only. The reloaded model will use an APH fitted ' ...
                'to those two moments.\n'], cn));
            d = configureDictionary('string','cell');
            d{'type'} = cn;
            params = configureDictionary('string','cell');
            params{'mean'} = dist.getMean();
            params{'scv'} = dist.getSCV();
            d{'params'} = params;
        end

        function dist = decode(d)
            % DIST = DECODE(D) the Distribution a decoded JSON struct describes.
            if isempty(d)
                dist = [];
                return;
            end
            dtype = d.type;
            [~, byType] = linemodel.DistCodec.registry();
            if isKey(byType, dtype)
                dist = feval([byType(dtype) '.decode'], d);
                if ~isempty(dist)
                    return;
                end
            end
            reps = linemodel.DistCodec.REPRESENTATIONS;
            for r = 1:size(reps, 1)
                if isfield(d, reps{r,1}) && ~isempty(d.(reps{r,1}))
                    dist = feval([reps{r,2} '.decode'], d);
                    if ~isempty(dist)
                        return;
                    end
                end
            end
            dist = linemodel.DistCodec.decodeFit(d, dtype);
            if ~isempty(dist)
                return;
            end
            % Unrecognized type: rebuild an APH matching the writer's fallback mean/SCV, warn -- see _kb/09-ldes-and-cache.md
            if isfield(d, 'params') && isfield(d.params, 'mean') && isfield(d.params, 'scv')
                line_warning('linemodel_load', sprintf(['Distribution type "%s" is not supported on load; ' ...
                    'reconstructing an APH fitted to its mean and SCV.\n'], dtype));
                dist = APH.fitMeanAndSCV(d.params.mean, d.params.scv);
                return;
            end
            if isfield(d, 'params') && isfield(d.params, 'mean')
                line_warning('linemodel_load', sprintf(['Distribution type "%s" is not supported on load and ' ...
                    'carries no SCV; reconstructing an Exp with its mean.\n'], dtype));
                dist = Exp(1.0 / d.params.mean);
                return;
            end
            line_error('LINE:unsupported:Distribution', 'linemodel_load', sprintf(['Distribution type "%s" is not supported on load and carries ' ...
                'no moments to fit.'], dtype));
        end

        function tf = hasParams(d)
            % TF = HASPARAMS(D) true when D carries a non-empty "params" object,
            % the precondition of every parameter-list representation.
            tf = isfield(d, 'params') && ~isempty(d.params);
        end

        function cyc = cyclic(p)
            % Absent 'cyclic' means cyclic, matching the schedule constructors.
            if isfield(p, 'cyclic')
                cyc = logical(p.cyclic);
            else
                cyc = true;
            end
        end

        function [byClass, byType] = registry()
            % [BYCLASS, BYTYPE] = REGISTRY() class name -> codec and wire type
            % -> codec, built once from the classes of +linemodel/+dist.
            persistent cls typ
            if isempty(cls)
                cls = containers.Map('KeyType','char','ValueType','char');
                typ = containers.Map('KeyType','char','ValueType','char');
                pkg = meta.package.fromName('linemodel.dist');
                for i = 1:numel(pkg.ClassList)
                    codec = pkg.ClassList(i).Name;
                    cs = feval([codec '.classes']);
                    for k = 1:numel(cs)
                        if isKey(cls, cs{k})
                            line_error('LINE:internal:Registry', 'linemodel.DistCodec', sprintf( ...
                                'Distribution class %s is claimed by both %s and %s.', cs{k}, cls(cs{k}), codec));
                        end
                        cls(cs{k}) = codec;
                    end
                    ts = feval([codec '.types']);
                    for k = 1:numel(ts)
                        if isKey(typ, ts{k})
                            line_error('LINE:internal:Registry', 'linemodel.DistCodec', sprintf( ...
                                'Distribution type %s is claimed by both %s and %s.', ts{k}, typ(ts{k}), codec));
                        end
                        typ(ts{k}) = codec;
                    end
                end
            end
            byClass = cls;
            byType = typ;
        end
    end

    methods (Static, Access = private)
        function dist = decodeFit(d, dtype)
            % A 'fit' specification: the distribution named by d.type fitted to
            % the moments it carries; [] when D has none.
            dist = [];
            if ~(isfield(d, 'fit') && ~isempty(d.fit))
                return;
            end
            fit = d.fit;
            switch fit.method
                case 'fitMean'
                    m = fit.mean;
                    switch dtype
                        case 'Exp'
                            dist = Exp(1.0 / m);
                        case 'Det'
                            dist = Det(m);
                        otherwise
                            dist = Exp(1.0 / m);
                    end
                case 'fitMeanAndSCV'
                    m = fit.mean;
                    scv = fit.scv;
                    switch dtype
                        case 'Erlang'
                            dist = Erlang.fitMeanAndSCV(m, scv);
                        case 'HyperExp'
                            dist = HyperExp.fitMeanAndSCV(m, scv);
                        otherwise
                            dist = Exp(1.0 / m);
                    end
                case 'fitMeanAndOrder'
                    m = fit.mean;
                    order = fit.order;
                    switch dtype
                        case 'Erlang'
                            dist = Erlang.fitMeanAndOrder(m, order);
                        otherwise
                            dist = Exp(1.0 / m);
                    end
            end
        end
    end
end
