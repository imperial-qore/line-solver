classdef QueueCodec < linemodel.NodeCodecBase
    % QUEUECODEC  model.json codec of Queue, the queueing station (scheduling,
    % servers and buffer set at creation).
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Queue'}; end
        function c = types(), c = {'Queue'}; end

        function node = create(model, nd, name)
            schedStr = 'FCFS';
            if isfield(nd, 'scheduling')
                schedStr = nd.scheduling;
            end
            schedId = linemodel.str_to_sched_id(schedStr);
            node = Queue(model, name, schedId);
            if isfield(nd, 'servers')
                ns = linemodel.servers_from_json(nd.servers);
                if isinf(ns) || ns > 1
                    node.setNumberOfServers(ns);
                end
            end
            if isfield(nd, 'buffer') && isfinite(nd.buffer)
                node.cap = nd.buffer;
            end
        end
    end
end
