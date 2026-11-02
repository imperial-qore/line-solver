classdef JoinCodec < linemodel.NodeCodecBase
    % JOINCODEC  model.json codec of Join, the join, its fork pairing, join
    % strategy and quorum.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Join'}; end
        function c = types(), c = {'Join'}; end

        function node = create(model, nd, name)
            node = Join(model, name);
        end

        function nj = encode(node, nj, ctx)
            classes = ctx.classes;
            K = ctx.K;
            % Join paired fork and join strategy
            if ~isempty(node.joinOf)
                nj{'forkNode'} = node.joinOf.name;
            end
            % Serialize per-class join strategy if non-default
            if ~isempty(node.input) && isprop(node.input, 'joinStrategy') && ~isempty(node.input.joinStrategy)
                for r = 1:K
                    jc = classes{r};
                    if r <= length(node.input.joinStrategy) && ~isempty(node.input.joinStrategy{r})
                        js = node.input.joinStrategy{r};
                        if js ~= JoinStrategy.STD
                            if js == JoinStrategy.PARTIAL
                                nj{'joinStrategy'} = 'PARTIAL';
                            end
                        end
                    end
                end
            end
            if ~isempty(node.input) && isprop(node.input, 'joinRequired') && ~isempty(node.input.joinRequired)
                for r = 1:K
                    jc = classes{r};
                    if r <= length(node.input.joinRequired) && ~isempty(node.input.joinRequired{r})
                        jq = node.input.joinRequired{r};
                        if jq > 0
                            nj{'joinQuorum'} = jq;
                        end
                    end
                end
            end
        end

        function link(node, nd, ctx)
            node_map = ctx.node_map;
            % Join: link to paired Fork. Deferred because a Join may be written
            % before the Fork it closes; refused when absent because the pairing is
            % a declaration and the routing does not determine it.
            if ~isfield(nd, 'forkNode')
                line_error('LINE:input:Format', 'linemodel_load', sprintf(['Join ''%s'' names no ''forkNode'': ' ...
                    'the document declares no Fork for it to close.'], nd.name));
            end
            if ~isKey(node_map, nd.forkNode)
                line_error('LINE:input:Format', 'linemodel_load', sprintf(['Join ''%s'' names forkNode ''%s'', ' ...
                    'which is not a node of this document.'], nd.name, nd.forkNode));
            end
            node.joinOf = node_map{nd.forkNode};
        end

        function configure(node, nd, ctx)
            model = ctx.model;
            % Join strategy and quorum
            if isfield(nd, 'joinStrategy')
                jsStr = nd.joinStrategy;
                classes = model.getClasses();
                for ci = 1:length(classes)
                    switch jsStr
                        case 'STD'
                            node.input.setStrategy(classes{ci}, JoinStrategy.STD);
                        case {'PARTIAL', 'QUORUM', 'Quorum'}
                            node.input.setStrategy(classes{ci}, JoinStrategy.PARTIAL);
                    end
                end
            end
            if isfield(nd, 'joinQuorum')
                jq = nd.joinQuorum;
                classes = model.getClasses();
                for ci = 1:length(classes)
                    node.input.setRequired(classes{ci}, jq);
                end
            end
        end
    end
end
