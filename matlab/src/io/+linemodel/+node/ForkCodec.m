classdef ForkCodec < linemodel.NodeCodecBase
    % FORKCODEC  model.json codec of Fork, the fork, with its fan-out overrides.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Fork'}; end
        function c = types(), c = {'Fork'}; end

        function node = create(model, nd, name)
            node = Fork(model, name);
        end

        function nj = encode(node, nj, ctx)
            % Fork tasksPerLink and the variable-forking-level overrides. Each override
            % list is emitted only when non-empty, so a plain fork's JSON is byte-for-
            % byte what it was.
            if ~isempty(node.output) && isprop(node.output, 'tasksPerLink') && node.output.tasksPerLink > 1
                nj{'tasksPerLink'} = node.output.tasksPerLink;
            end
            if ~isempty(node.output) && isprop(node.output, 'tasksPerLinkByDest') && ~isempty(node.output.tasksPerLinkByDest)
                ovs = {};
                for e = 1:length(node.output.tasksPerLinkByDest)
                    ov = node.output.tasksPerLinkByDest(e);
                    d = configureDictionary('string','cell');
                    d{'dest'} = ov.dest;
                    d{'class'} = double(ov.class);
                    d{'value'} = double(ov.value);
                    ovs{end+1} = d; %#ok<AGROW>
                end
                nj{'fanOutByDest'} = ovs;
            end
            if ~isempty(node.output) && isprop(node.output, 'tasksPerLinkDist') && ~isempty(node.output.tasksPerLinkDist)
                ovs = {};
                for e = 1:length(node.output.tasksPerLinkDist)
                    ov = node.output.tasksPerLinkDist(e);
                    d = configureDictionary('string','cell');
                    d{'dest'} = ov.dest;
                    d{'class'} = double(ov.class);
                    % pmf and support, the two parameters a DiscreteSampler is
                    d{'p'} = double(ov.dist.getParam(1).paramValue(:)');
                    d{'x'} = double(ov.dist.getParam(2).paramValue(:)');
                    ovs{end+1} = d; %#ok<AGROW>
                end
                nj{'fanOutDist'} = ovs;
            end
            if ~isempty(node.output) && isprop(node.output, 'branchProb') && ~isempty(node.output.branchProb)
                ovs = {};
                for e = 1:length(node.output.branchProb)
                    ov = node.output.branchProb(e);
                    d = configureDictionary('string','cell');
                    d{'dest'} = ov.dest;
                    d{'class'} = double(ov.class);
                    d{'value'} = double(ov.value);
                    ovs{end+1} = d; %#ok<AGROW>
                end
                nj{'fanOutProb'} = ovs;
            end
        end

        function link(node, nd, ctx)
            % Fork: set tasksPerLink and the variable-forking-level overrides.
            % They are restored onto the output section directly rather than through
            % the setters, because the setters take class and node OBJECTS and the
            % classes do not exist yet at this point in the load.
            if isfield(nd, 'tasksPerLink')
                node.setTasksPerLink(nd.tasksPerLink);
            end
            if isfield(nd, 'fanOutByDest')
                ovs = nd.fanOutByDest;
                if isstruct(ovs), ovs = num2cell(ovs); end
                for e = 1:length(ovs)
                    node.output.tasksPerLinkByDest(end+1) = struct( ...
                        'dest', ovs{e}.dest, 'class', ovs{e}.class, 'value', ovs{e}.value);
                end
            end
            if isfield(nd, 'fanOutDist')
                ovs = nd.fanOutDist;
                if isstruct(ovs), ovs = num2cell(ovs); end
                for e = 1:length(ovs)
                    node.output.tasksPerLinkDist(end+1) = struct( ...
                        'dest', ovs{e}.dest, 'class', ovs{e}.class, ...
                        'dist', DiscreteSampler(ovs{e}.p, ovs{e}.x));
                end
            end
            if isfield(nd, 'fanOutProb')
                ovs = nd.fanOutProb;
                if isstruct(ovs), ovs = num2cell(ovs); end
                for e = 1:length(ovs)
                    node.output.branchProb(end+1) = struct( ...
                        'dest', ovs{e}.dest, 'class', ovs{e}.class, 'value', ovs{e}.value);
                end
            end
        end
    end
end
