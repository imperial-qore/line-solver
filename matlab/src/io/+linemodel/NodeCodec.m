classdef NodeCodec
    % NODECODEC  The model.json codec of every node type, as a registry.
    %
    % One codec class per node type lives in +linemodel/+node and carries both
    % directions of everything specific to that type, so adding a node type to
    % the interchange is one new file there. A codec subclasses
    % linemodel.NodeCodecBase and defines:
    %
    %   classes(), types()       MATLAB classes it writes, wire types it reads
    %   create(model, nd, name)  the node, from its JSON object
    %
    % and overrides, when the type has fields of its own, any of
    %
    %   encode(node, nj, ctx)    -> nj   (linemodel_save, per node)
    %   link(node, nd, ctx)              (linemodel_load, after all nodes exist)
    %   configure(node, nd, ctx)         (linemodel_load, after classes/services)
    %   finish(node, nd, ctx)            (linemodel_load, after impatience)
    %
    % Fields every node or station shares (scheduling, servers, buffer,
    % service, dependence, state, ...) stay in linemodel_save/linemodel_load.
    %
    % A node of a class without its own codec is written by the codec of its
    % nearest registered superclass (DelayStation as a Delay, QueueingStation as
    % a Queue), and one with none at all is refused by name.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function s = typeOf(node)
            % S = TYPEOF(NODE) the wire type NODE is written as.
            codec = linemodel.NodeCodec.forNode(node);
            ts = feval([codec '.types']);
            s = ts{1};
        end

        function nj = encode(node, nj, ctx)
            nj = feval([linemodel.NodeCodec.forNode(node) '.encode'], node, nj, ctx);
        end

        function node = create(model, nd, name, ntype)
            [~, byType] = linemodel.NodeCodec.registry();
            if ~isKey(byType, ntype)
                % No silent default: a node type this loader does not know became an
                % FCFS Queue, which adds a station and a service process the model
                % never declared and shifts every station index after it.
                line_error('LINE:input:Format', 'linemodel_load', sprintf(['Node "%s" is declared with type "%s", which this ' ...
                    'loader does not build.'], name, ntype));
            end
            node = feval([byType(ntype) '.create'], model, nd, name);
        end

        function link(node, nd, ctx)
            feval([linemodel.NodeCodec.forNode(node) '.link'], node, nd, ctx);
        end

        function configure(node, nd, ctx)
            feval([linemodel.NodeCodec.forNode(node) '.configure'], node, nd, ctx);
        end

        function finish(node, nd, ctx)
            feval([linemodel.NodeCodec.forNode(node) '.finish'], node, nd, ctx);
        end

        function codec = forNode(node)
            % CODEC = FORNODE(NODE) codec class of NODE's class, else of its
            % nearest registered superclass.
            [byClass, ~] = linemodel.NodeCodec.registry();
            cn = class(node);
            if isKey(byClass, cn)
                codec = byClass(cn);
                return;
            end
            sup = superclasses(cn);
            for i = 1:numel(sup)
                if isKey(byClass, sup{i})
                    codec = byClass(sup{i});
                    return;
                end
            end
            % No silent default. A former `else 'Queue'` saved a Logger as a Queue
            % -- a node with a service process and a buffer, which a Logger has
            % neither of -- so the model reloaded with an extra station and no trace.
            line_error('LINE:unsupported:Node', 'linemodel_save', sprintf(['Node "%s" is of class %s, which has no model.json node ' ...
                'type; add a codec for it to +linemodel/+node rather than letting it default.'], ...
                node.getName(), cn));
        end

        function [byClass, byType] = registry()
            % [BYCLASS, BYTYPE] = REGISTRY() class -> codec and wire type ->
            % codec, built once from the classes of +linemodel/+node.
            persistent cls typ
            if isempty(cls)
                cls = containers.Map('KeyType','char','ValueType','char');
                typ = containers.Map('KeyType','char','ValueType','char');
                pkg = meta.package.fromName('linemodel.node');
                for i = 1:numel(pkg.ClassList)
                    codec = pkg.ClassList(i).Name;
                    cs = feval([codec '.classes']);
                    for k = 1:numel(cs)
                        if isKey(cls, cs{k})
                            line_error('LINE:internal:Registry', 'linemodel.NodeCodec', sprintf( ...
                                'Node class %s is claimed by both %s and %s.', cs{k}, cls(cs{k}), codec));
                        end
                        cls(cs{k}) = codec;
                    end
                    ts = feval([codec '.types']);
                    for k = 1:numel(ts)
                        if isKey(typ, ts{k})
                            line_error('LINE:internal:Registry', 'linemodel.NodeCodec', sprintf( ...
                                'Node type %s is claimed by both %s and %s.', ts{k}, typ(ts{k}), codec));
                        end
                        typ(ts{k}) = codec;
                    end
                end
            end
            byClass = cls;
            byType = typ;
        end
    end
end
