classdef TransitionCodec < linemodel.NodeCodecBase
    % TRANSITIONCODEC  model.json codec of Transition, the Petri-net transition
    % and its modes.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function c = classes(), c = {'Transition'}; end
        function c = types(), c = {'Transition'}; end

        function node = create(model, nd, name)
            node = Transition(model, name);
        end

        function nj = encode(node, nj, ctx)
            model = ctx.model;
            classes = ctx.classes;
            K = ctx.K;
            % Transition modes
            modesJson = {};
            nModes = node.getNumberOfModes();
            allNodes = model.getNodes();
            for mi = 1:nModes
                mj = configureDictionary('string','cell');
                if mi <= length(node.modeNames) && ~isempty(node.modeNames{mi})
                    mj{'name'} = node.modeNames{mi};
                else
                    mj{'name'} = sprintf('Mode%d', mi);
                end
                % Immediate mode's Exp(1) placeholder distribution is omitted, else a reader sees a timed mode at rate 1
                isImmediateMode = mi <= length(node.timingStrategies) && ...
                    node.timingStrategies(mi) == TimingStrategy.IMMEDIATE;
                if ~isImmediateMode && mi <= length(node.distributions) && ...
                        ~isempty(node.distributions{mi})
                    dj = linemodel.DistCodec.encode(node.distributions{mi});
                    if ~isempty(dj)
                        mj{'distribution'} = dj;
                    end
                end
                % Timing strategy
                if mi <= length(node.timingStrategies)
                    if node.timingStrategies(mi) == TimingStrategy.TIMED
                        mj{'timingStrategy'} = 'TIMED';
                    else
                        mj{'timingStrategy'} = 'IMMEDIATE';
                    end
                end
                % Number of servers
                if mi <= length(node.numberOfServers) && node.numberOfServers(mi) > 1
                    mj{'numServers'} = node.numberOfServers(mi);
                end
                % Firing priority
                % Omit only when it equals the builder default of 1: an explicit 0 is a
                % legal JMT firing priority and has to survive the round trip (BUG-90).
                if mi <= length(node.firingPriorities) && node.firingPriorities(mi) ~= 1
                    mj{'firingPriority'} = node.firingPriorities(mi);
                end
                % Firing weight
                if mi <= length(node.firingWeights) && node.firingWeights(mi) ~= 1.0
                    mj{'firingWeight'} = node.firingWeights(mi);
                end
                % Marking-dependent firing-rate multiplier g_m(marking), materialized
                % over the box lattice of EVERY class of every input place of the
                % mode (cannot cross JSON as a handle), which is the domain
                % setFiringRateDependence documents: g reads the input-place marking,
                % so a class-A mode may be scaled by the class-B count of its input
                % place. Tabulating only the enabling (place,class) slots dropped
                % such a g to a flat table at g(0). Timed modes only; empty handle
                % => omitted (unit multiplier).
                if ~isImmediateMode && mi <= length(node.firingRateDependence) ...
                        && ~isempty(node.firingRateDependence{mi})
                    g = node.firingRateDependence{mi};
                    ecMat = node.enablingConditions{mi};
                    % A place reached only through an inhibitor arc is read
                    % too: the solvers evaluate g over every passive place of
                    % the mode, and LQN2PN's PS rate min(1,c/n) counts its
                    % other phase places that way.
                    rd = any(ecMat > 0, 2);
                    if mi <= length(node.inhibitingConditions) && ~isempty(node.inhibitingConditions{mi})
                        rd = rd | any(isfinite(node.inhibitingConditions{mi}), 2);
                    end
                    [slots, slotIdx, caps] = linemodel.node.TransitionCodec.markingSlots( ...
                        allNodes, classes, find(rd).');
                    if ~isempty(slots)
                        frm = configureDictionary('string','cell');
                        frm{'slots'} = slots;
                        frm{'cutoffs'} = num2cell(double(caps(:)'));
                        nnodes_all = length(allNodes);
                        frm{'scaling'} = linemodel.firingdep_scaling_table(g, slotIdx, caps, nnodes_all, K);
                        mj{'firingRateDependence'} = frm;
                    end
                end
                % Enabling conditions
                if mi <= length(node.enablingConditions)
                    ecMat = node.enablingConditions{mi};
                    ecList = {};
                    for ni = 1:size(ecMat, 1)
                        for ci = 1:size(ecMat, 2)
                            if ecMat(ni, ci) > 0
                                ec = configureDictionary('string','cell');
                                ec{'node'} = allNodes{ni}.name;
                                ec{'class'} = classes{ci}.name;
                                ec{'count'} = ecMat(ni, ci);
                                ecList{end+1} = ec; %#ok<AGROW>
                            end
                        end
                    end
                    if ~isempty(ecList)
                        mj{'enablingConditions'} = ecList;
                    end
                end
                % Inhibiting conditions
                if mi <= length(node.inhibitingConditions)
                    icMat = node.inhibitingConditions{mi};
                    icList = {};
                    for ni = 1:size(icMat, 1)
                        for ci = 1:size(icMat, 2)
                            if isfinite(icMat(ni, ci))
                                ic = configureDictionary('string','cell');
                                ic{'node'} = allNodes{ni}.name;
                                ic{'class'} = classes{ci}.name;
                                ic{'count'} = icMat(ni, ci);
                                icList{end+1} = ic; %#ok<AGROW>
                            end
                        end
                    end
                    if ~isempty(icList)
                        mj{'inhibitingConditions'} = icList;
                    end
                end
                % Firing outcomes
                if mi <= length(node.firingOutcomes)
                    foMat = node.firingOutcomes{mi};
                    foList = {};
                    for ni = 1:size(foMat, 1)
                        for ci = 1:size(foMat, 2)
                            if foMat(ni, ci) ~= 0
                                fo = configureDictionary('string','cell');
                                fo{'node'} = allNodes{ni}.name;
                                fo{'class'} = classes{ci}.name;
                                fo{'count'} = foMat(ni, ci);
                                foList{end+1} = fo; %#ok<AGROW>
                            end
                        end
                    end
                    if ~isempty(foList)
                        mj{'firingOutcomes'} = foList;
                    end
                end
                % Fluid arcs (FSPN), each naming its fluid place.
                if mi <= numel(node.fluidRates) && ~isempty(node.fluidRates{mi})
                    A = node.fluidRates{mi}; lst = {};
                    for t = 1:size(A,1)
                        e = configureDictionary('string','cell');
                        e{'node'} = allNodes{A(t,1)}.name; e{'rate'} = A(t,2);
                        lst{end+1} = e; %#ok<AGROW>
                    end
                    mj{'fluidRates'} = lst;
                end
                if mi <= numel(node.fluidGuards) && ~isempty(node.fluidGuards{mi})
                    A = node.fluidGuards{mi}; lst = {};
                    for t = 1:size(A,1)
                        e = configureDictionary('string','cell');
                        e{'node'} = allNodes{A(t,1)}.name;
                        if A(t,2) > 0, e{'op'} = '>='; else, e{'op'} = '<='; end
                        e{'threshold'} = A(t,3);
                        lst{end+1} = e; %#ok<AGROW>
                    end
                    mj{'fluidGuards'} = lst;
                end
                if mi <= numel(node.fluidImpulses) && ~isempty(node.fluidImpulses{mi})
                    A = node.fluidImpulses{mi}; lst = {};
                    for t = 1:size(A,1)
                        e = configureDictionary('string','cell');
                        e{'node'} = allNodes{A(t,1)}.name; e{'delta'} = A(t,2);
                        lst{end+1} = e; %#ok<AGROW>
                    end
                    mj{'fluidImpulses'} = lst;
                end
                if mi <= numel(node.fluidRateDependence) && ~isempty(node.fluidRateDependence{mi})
                    fd = node.fluidRateDependence{mi}; lst = {};
                    for t = 1:numel(fd)
                        L = linemodel.node.TransitionCodec.fluidTableRange(model, allNodes{fd(t).node});
                        tab = linemodel.fluiddep_table(fd(t).fun, L);
                        e = configureDictionary('string','cell');
                        e{'node'} = allNodes{fd(t).node}.name;
                        e{'levels'} = num2cell(tab.levels);
                        e{'values'} = num2cell(tab.values);
                        lst{end+1} = e; %#ok<AGROW>
                    end
                    mj{'fluidRateDependence'} = lst;
                end
                % Marking-dependent flow multipliers, materialized over the box
                % lattice of the (read place, class) slots like the firing one.
                if mi <= numel(node.fluidFlowDependence) && ~isempty(node.fluidFlowDependence{mi})
                    fld = node.fluidFlowDependence{mi}; lst = {};
                    for t = 1:numel(fld)
                        read = fld(t).read;
                        if isempty(read)
                            read = find(any(node.enablingConditions{mi} > 0, 2)).';
                        end
                        [slots, slotIdx, caps] = linemodel.node.TransitionCodec.markingSlots(allNodes, classes, read);
                        e = configureDictionary('string','cell');
                        e{'node'} = allNodes{fld(t).node}.name;
                        e{'read'} = cellfun(@(nd) nd.name, allNodes(read), 'UniformOutput', false);
                        e{'slots'} = slots;
                        e{'cutoffs'} = num2cell(double(caps(:)'));
                        e{'scaling'} = linemodel.firingdep_scaling_table(fld(t).fun, slotIdx, caps, numel(allNodes), K);
                        lst{end+1} = e; %#ok<AGROW>
                    end
                    mj{'fluidFlowDependence'} = lst;
                end
                modesJson{end+1} = mj; %#ok<AGROW>
            end
            if ~isempty(modesJson)
                nj{'modes'} = modesJson;
            end
        end

        function finish(node, nd, ctx)
            % After the impatience restore: the modes name places and classes.
            node_map = ctx.node_map;
            class_map = ctx.class_map;
            if ~isfield(nd, 'modes'), return; end
            if ~strcmp(nd.type, 'Transition'), return; end
            tnode = node;
            modesData = nd.modes;
            if isstruct(modesData)
                modesData = num2cell(modesData);
            end
            for mi = 1:length(modesData)
                md = modesData{mi};
                modeName = 'Mode';
                if isfield(md, 'name'), modeName = md.name; end
                mode = tnode.addMode(modeName);
                % Distribution
                if isfield(md, 'distribution') && ~isempty(md.distribution)
                    dist = linemodel.DistCodec.decode(md.distribution);
                    if ~isempty(dist)
                        tnode.setDistribution(mode, dist);
                    end
                end
                % Timing strategy
                if isfield(md, 'timingStrategy')
                    if strcmp(md.timingStrategy, 'IMMEDIATE')
                        tnode.setTimingStrategy(mode, TimingStrategy.IMMEDIATE);
                    else
                        tnode.setTimingStrategy(mode, TimingStrategy.TIMED);
                    end
                end
                % Number of servers
                if isfield(md, 'numServers')
                    nsVal = md.numServers;
                    if ischar(nsVal) || isstring(nsVal)
                        if strcmpi(nsVal, 'Infinity'), nsVal = Inf; else, nsVal = str2double(nsVal); end
                    end
                    if nsVal > 1
                        tnode.setNumberOfServers(mode, nsVal);
                    end
                end
                % Firing priority
                if isfield(md, 'firingPriority')
                    tnode.setFiringPriorities(mode, md.firingPriority);
                end
                % Firing weight
                if isfield(md, 'firingWeight')
                    tnode.setFiringWeights(mode, md.firingWeight);
                end
                % Enabling conditions
                if isfield(md, 'enablingConditions')
                    ecList = md.enablingConditions;
                    if isstruct(ecList), ecList = num2cell(ecList); end
                    for ei = 1:length(ecList)
                        ec = ecList{ei};
                        if isKey(node_map, ec.node) && isKey(class_map, ec.class)
                            tnode.setEnablingConditions(mode, class_map{ec.class}, node_map{ec.node}, ec.count);
                        end
                    end
                end
                % Inhibiting conditions
                if isfield(md, 'inhibitingConditions')
                    icList = md.inhibitingConditions;
                    if isstruct(icList), icList = num2cell(icList); end
                    for ii = 1:length(icList)
                        ic = icList{ii};
                        if isKey(node_map, ic.node) && isKey(class_map, ic.class)
                            tnode.setInhibitingConditions(mode, class_map{ic.class}, node_map{ic.node}, ic.count);
                        end
                    end
                end
                % Firing outcomes
                if isfield(md, 'firingOutcomes')
                    foList = md.firingOutcomes;
                    if isstruct(foList), foList = num2cell(foList); end
                    for fi = 1:length(foList)
                        fo = foList{fi};
                        if isKey(node_map, fo.node) && isKey(class_map, fo.class)
                            tnode.setFiringOutcome(mode, class_map{fo.class}, node_map{fo.node}, fo.count);
                        end
                    end
                end
                % Fluid arcs (FSPN), after timing and distribution so the
                % rate-dependence setter sees the final mode.
                if isfield(md, 'fluidRates')
                    lst = md.fluidRates; if isstruct(lst), lst = num2cell(lst); end
                    for t = 1:numel(lst)
                        tnode.setFluidRate(mode, node_map{lst{t}.node}, lst{t}.rate);
                    end
                end
                if isfield(md, 'fluidGuards')
                    lst = md.fluidGuards; if isstruct(lst), lst = num2cell(lst); end
                    for t = 1:numel(lst)
                        tnode.setFluidGuard(mode, node_map{lst{t}.node}, lst{t}.op, lst{t}.threshold);
                    end
                end
                if isfield(md, 'fluidImpulses')
                    lst = md.fluidImpulses; if isstruct(lst), lst = num2cell(lst); end
                    for t = 1:numel(lst)
                        tnode.setFluidImpulse(mode, node_map{lst{t}.node}, lst{t}.delta);
                    end
                end
                if isfield(md, 'fluidRateDependence')
                    lst = md.fluidRateDependence; if isstruct(lst), lst = num2cell(lst); end
                    for t = 1:numel(lst)
                        h = linemodel.fluiddep_table_to_handle(lst{t}.levels, lst{t}.values);
                        tnode.setFluidRateDependence(mode, node_map{lst{t}.node}, h);
                    end
                end
                if isfield(md, 'fluidFlowDependence')
                    lst = md.fluidFlowDependence; if isstruct(lst), lst = num2cell(lst); end
                    for t = 1:numel(lst)
                        rd = lst{t}.read; if ischar(rd), rd = {rd}; end
                        readPlaces = cellfun(@(nm) node_map{nm}, rd, 'UniformOutput', false);
                        phi = linemodel.firingdep_table_to_handle(lst{t}, node_map, class_map);
                        tnode.setFluidFlowDependence(mode, node_map{lst{t}.node}, phi, readPlaces);
                    end
                end
                % Marking-dependent firing-rate multiplier (after enabling/timing/
                % distribution are set so the setter guard sees the final mode state).
                if isfield(md, 'firingRateDependence') && ~isempty(md.firingRateDependence)
                    g = linemodel.firingdep_table_to_handle(md.firingRateDependence, node_map, class_map);
                    if ~isempty(g)
                        tnode.setFiringRateDependence(mode, g);
                    end
                end
            end
        end

        function [slots, slotIdx, caps] = markingSlots(allNodes, classes, read)
            % The (place, class) slots a marking-dependent flow multiplier is
            % tabulated over: every class of every place it reads. A slot is cut
            % off at the place capacity, at the population of a closed class,
            % and at 10 tokens for an open class in an unbounded place.
            slots = {}; slotIdx = zeros(0,2); caps = zeros(1,0);
            for ni = read
                for ci = 1:numel(classes)
                    sm = configureDictionary('string','cell');
                    sm{'node'} = allNodes{ni}.name;
                    sm{'class'} = classes{ci}.name;
                    slots{end+1} = sm; %#ok<AGROW>
                    slotIdx(end+1,:) = [ni, ci]; %#ok<AGROW>
                    if isa(classes{ci}, 'ClosedClass')
                        cc = classes{ci}.population;
                    else
                        cc = 10;
                    end
                    caps(end+1) = round(min(allNodes{ni}.cap, cc)); %#ok<AGROW>
                end
            end
        end

        function L = fluidTableRange(model, place)
            % The level range a fluid rate dependence is tabulated over: the
            % capacity of a bounded place, otherwise ten times the largest level
            % the model names on it (initial level or guard threshold), at least 10.
            L = place.getFluidCapacity();
            if isfinite(L)
                return
            end
            L = max(1, place.getFluidLevel());
            nodes = model.getNodes();
            for i = 1:numel(nodes)
                if isa(nodes{i}, 'Transition')
                    for m = 1:numel(nodes{i}.fluidGuards)
                        G = nodes{i}.fluidGuards{m};
                        if ~isempty(G)
                            G = G(G(:,1) == place.index, :);
                            if ~isempty(G)
                                L = max(L, max(abs(G(:,3))));
                            end
                        end
                    end
                end
            end
            L = max(10, 10*L);
        end
    end
end
