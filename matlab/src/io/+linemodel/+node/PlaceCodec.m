classdef PlaceCodec < linemodel.NodeCodecBase
    % PLACECODEC  model.json codec of Place, the Petri-net place.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Place'}; end
        function c = types(), c = {'Place'}; end

        function node = create(model, nd, name)
            % Scheduling strategy supplied to the ctor: installQueueServer (first setService) picks the server section from it
            if isfield(nd, 'scheduling')
                node = Place(model, name, linemodel.str_to_sched_id(nd.scheduling));
            else
                node = Place(model, name);
            end
            if isfield(nd, 'servers')
                node.numberOfServers = linemodel.servers_from_json(nd.servers);
            end
            if isfield(nd, 'buffer') && isfinite(nd.buffer)
                node.cap = nd.buffer;
            end
            % A fluid place (FSPN) holds one level instead of tokens.
            if isfield(nd, 'fluid') && ~isempty(nd.fluid) && nd.fluid
                node.setFluid(true);
                if isfield(nd, 'fluidCapacity') && ~isempty(nd.fluidCapacity)
                    node.setFluidCapacity(double(nd.fluidCapacity));
                end
                if isfield(nd, 'fluidLevel') && ~isempty(nd.fluidLevel)
                    node.setFluidLevel(double(nd.fluidLevel));
                end
            end
        end

        function nj = encode(node, nj, ~)
            if node.isFluid()
                nj{'fluid'} = true;
                if isfinite(node.getFluidCapacity())
                    nj{'fluidCapacity'} = node.getFluidCapacity();
                end
                if node.getFluidLevel() > 0
                    nj{'fluidLevel'} = node.getFluidLevel();
                end
            end
        end
    end
end
