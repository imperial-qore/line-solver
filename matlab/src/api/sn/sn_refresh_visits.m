%{ @file sn_refresh_visits.m
 %  @brief Solves traffic equations to compute visit ratios
 %
 %  @author LINE Development Team
 %  Copyright (c) 2012-2026, Imperial College London
 %  All rights reserved.
%}

%{
 % @brief Solves traffic equations to compute visit ratios
 %
 % @details
 % Solves the traffic equations to compute the average number
 % of visits to nodes and stations for each chain in the network.
 %
 % @par Syntax:
 % @code
 % [visits, nodevisits, sn] = sn_refresh_visits(sn, chains, rt, rtnodes)
 % [visits, nodevisits, sn] = sn_refresh_visits(sn, chains, rt, rtnodes, retrieval)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>sn<td>Network structure
 % <tr><td>chains<td>Chain definitions
 % <tr><td>rt<td>Station routing matrix
 % <tr><td>rtnodes<td>Node routing matrix
 % <tr><td>retrieval<td>(optional) cell of per-node cache retrieval maps, items x classes, 1-based out class, 0 or -1 none;
 %   defaults to sn.nodeparam{ind}.retrievalClasses, which a model refresh builds only after the visits
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>visits<td>Cell array of visit ratios at stations per chain
 % <tr><td>nodevisits<td>Cell array of visit ratios at nodes per chain
 % <tr><td>sn<td>Updated network structure with visit fields populated
 % </table>
%}
function [visits, nodevisits, sn] = sn_refresh_visits(sn, chains, rt, rtnodes, retrieval)
if nargin < 5
    retrieval = {};
end

I = sn.nnodes;
M = sn.nstateful;
K = sn.nclasses;
nchains = size(chains,1);

%% obtain chain characteristics
inchain = sn.inchain;
% classes in a chain may each name their own reference station, but the chain
% visits admit a single gauge, so they are normalized at the chain anchor
refstatchain = sn_get_refstat_chain(sn, inchain);

%% generate station visits
visits = cell(nchains,1); % visits{c}(i,j) is the number of visits that a chain-c job pays at node i in class j
for c=1:nchains
    cols = zeros(1,M*length(inchain{c}));
    for ist=1:M
        nIC = length(inchain{c});
        for ik=1:nIC
            cols(1,(ist-1)*nIC+ik) = (ist-1)*K+inchain{c}(ik);
        end
    end    
    
    % routing probability of the chain, kept in sparse storage
    Pchain = sparse(rt(cols,cols));

    % Handle NaN values in routing matrix (e.g., from Cache class switching)
    % For visits calculation, replace NaN with equal probabilities
    for row = 1:size(Pchain,1)
        nan_cols = isnan(Pchain(row,:));
        if any(nan_cols)
            % Get the non-NaN sum for this row
            non_nan_sum = sum(Pchain(row, ~nan_cols));
            % Distribute remaining probability equally among NaN entries
            remaining_prob = max(0, 1 - non_nan_sum);
            n_nan = sum(nan_cols);
            if n_nan > 0 && remaining_prob > 0
                Pchain(row, nan_cols) = remaining_prob / n_nan;
            else
                Pchain(row, nan_cols) = 0;
            end
        end
    end

    % getRoutingMatrix leaves a JMT-oriented uniform fill on DISABLED (node,class) pairs;
    % a class with no service at a station cannot be there, so drop those states -- see _kb/06-solver-catalog.md
    served = true(size(Pchain,1),1);
    for ist=1:M
        sti = sn.statefulToStation(ist);
        % a Place, and a station declaring server types, carry NaN station rates by construction
        if ~isnan(sti) && sti >= 1 && sn.nodetype(sn.stationToNode(sti)) ~= NodeType.Place && ...
                sn.nodetype(sn.stationToNode(sti)) ~= NodeType.Transition && ...
                ~hasServerTypes(sn, sti)
            for ik=1:nIC
                if isnan(sn.rates(sti,inchain{c}(ik)))
                    served((ist-1)*nIC+ik) = false;
                end
            end
        end
    end
    Pchain(~served,:) = 0;
    Pchain(:,~served) = 0;

    visited = full(sum(Pchain,2) > 0); % full: a sparse logical mask breaks alpha(visited)=...
    % keep only states a chain job can reach: an unreachable pass-through row whose successor is dropped
    % turns absorbing and steals mass from the real chain (cache hit/miss classes at the delay)
    visited = visited & chainReachable(Pchain, chainSeeds(sn, inchain{c}, true), retrievalEdges(sn, inchain{c}, retrieval, true));

    % Normalize routing matrix for Fork-containing models
    % Fork nodes have row sums > 1 (sending to all branches with prob 1 each)
    % which causes dtmc_solve_reducible to fail. Normalize to make stochastic.
    % Record original row sums to correct visit ratios after DTMC solve.
    row_sums = ones(size(Pchain,1), 1);
    if any(sn.nodetype == NodeType.Fork)
        for row = 1:size(Pchain,1)
            rs = sum(Pchain(row,:));
            row_sums(row) = rs;
            if rs > GlobalConstants.FineTol
                Pchain(row,:) = Pchain(row,:) / rs;
            end
        end
    end

    % Use dtmc_solve as primary, fallback to dtmc_solve_reducible for chains with transient states
    Pchain_visited = Pchain(visited,visited);
    % see _kb/04-networkstruct.md (api/sn derived-field helpers) for rationale
    try
        alpha_visited = dtmc_solve(Pchain_visited);
        if all(alpha_visited == 0) || any(isnan(alpha_visited))
            [alpha_visited, ~, ~, ~, ~] = dtmc_solve_reducible(Pchain_visited, [], struct('tol', GlobalConstants.FineTol));
        end
    catch
        [alpha_visited, ~, ~, ~, ~] = dtmc_solve_reducible(Pchain_visited, [], struct('tol', GlobalConstants.FineTol));
    end
    alpha = zeros(1,M*K); alpha(visited) = alpha_visited;
    % A visit vector that concentrates on a single (station,class) entry is not
    % an error, so the former line_error('One chain has an absorbing state.')
    % here stays removed: a CLOSED class confined to one station legitimately
    % pays all its visits there.
    %
    % Note also what this check does NOT cover. It inspects the per-chain ROUTING
    % only. The joint CTMC state space can be reducible while every routing chain
    % is perfectly ordinary -- two classes sharing an LCFS-PR server decompose
    % into separate recurrent classes because the SERVICE ORDER, not the routing,
    % makes some orderings unreachable. Reducibility of `alpha` and reducibility
    % of the generator are independent properties; see _kb/11.

    % SPN-based fork correction: population-preserving SPN analysis proves
    % that all visited entries have uniform visit ratios in fork-join models.
    % This replaces the transitive closure correction.
    if any(sn.nodetype == NodeType.Fork) && any(row_sums > 1 + GlobalConstants.FineTol)
        for idx = 1:length(alpha)
            if alpha(idx) > GlobalConstants.FineTol
                alpha(idx) = 1;
            end
        end
    end

    visits{c} = zeros(M,K);
    for ist=1:M
        for k=1:length(inchain{c})
            visits{c}(ist,inchain{c}(k)) = alpha((ist-1)*length(inchain{c})+k);
        end
    end
    normSum = sum(visits{c}(sn.stationToStateful(refstatchain(c)),inchain{c}));
    if normSum > GlobalConstants.FineTol
        visits{c} = visits{c} / normSum;
    end
    visits{c} = abs(visits{c});
end

%% generate node visits
nodevisits = cell(1,nchains);
for c=1:nchains
    nodes_cols = zeros(1,I*length(inchain{c}));
    for ind=1:I
        nIC = length(inchain{c});
        for ik=1:nIC
            nodes_cols(1,(ind-1)*nIC+ik) = (ind-1)*K+inchain{c}(ik);
        end
    end
    % routing probability of the chain, kept in sparse storage
    nodes_Pchain = sparse(rtnodes(nodes_cols, nodes_cols));

    % Handle NaN values in routing matrix (e.g., from Cache class switching)
    % For visits calculation, replace NaN with equal probabilities
    for row = 1:size(nodes_Pchain,1)
        nan_cols = isnan(nodes_Pchain(row,:));
        if any(nan_cols)
            % Get the non-NaN sum for this row
            non_nan_sum = sum(nodes_Pchain(row, ~nan_cols));
            % Distribute remaining probability equally among NaN entries
            remaining_prob = max(0, 1 - non_nan_sum);
            n_nan = sum(nan_cols);
            if n_nan > 0 && remaining_prob > 0
                nodes_Pchain(row, nan_cols) = remaining_prob / n_nan;
            else
                nodes_Pchain(row, nan_cols) = 0;
            end
        end
    end

    % THE SAME DISABLED-PAIR MASK THE STATION BLOCK APPLIES ABOVE, and it
    % matters more here: at station level a (station,class) the class cannot be
    % served at is a dead end, while the node kernel keeps the class-switch nodes
    % between the stations, so the disabled states close into a whole spurious
    % CYCLE. A materialised LQN replica is exactly that -- replica 2's stations
    % still carry replica 1's classes in rtnodes -- and dtmc_solve_reducible then
    % splits the mass between the real chain and the phantom one, giving every
    % node of replica 2 a visit in replica 1's classes.
    nIC = length(inchain{c});
    nodes_served = true(size(nodes_Pchain,1),1);
    for ind=1:I
        sti = sn.nodeToStation(ind);
        % a Place, and a station declaring server types, carry NaN station rates by construction
        if ~isnan(sti) && sti >= 1 && sn.nodetype(ind) ~= NodeType.Place && ...
                sn.nodetype(ind) ~= NodeType.Transition && ~hasServerTypes(sn, sti)
            for ik=1:nIC
                if isnan(sn.rates(sti,inchain{c}(ik)))
                    nodes_served((ind-1)*nIC+ik) = false;
                end
            end
        end
    end
    nodes_Pchain(~nodes_served,:) = 0;
    nodes_Pchain(:,~nodes_served) = 0;

    nodes_visited = full(sum(nodes_Pchain,2) > 0); % full: see the station-visit mask above
    nodes_visited = nodes_visited & chainReachable(nodes_Pchain, chainSeeds(sn, inchain{c}, false), retrievalEdges(sn, inchain{c}, retrieval, false));

    % Normalize routing matrix for Fork-containing models
    % Record original row sums to correct visit ratios after DTMC solve.
    nodes_row_sums = ones(size(nodes_Pchain,1), 1);
    if any(sn.nodetype == NodeType.Fork)
        for row = 1:size(nodes_Pchain,1)
            rs = sum(nodes_Pchain(row,:));
            nodes_row_sums(row) = rs;
            if rs > GlobalConstants.FineTol
                nodes_Pchain(row,:) = nodes_Pchain(row,:) / rs;
            end
        end
    end

    % Use dtmc_solve as primary, fallback to dtmc_solve_reducible for chains with transient states
    nodes_Pchain_visited = nodes_Pchain(nodes_visited,nodes_visited);
    % Guard the primary solve against a reducible-chain throw, as above.
    try
        nodes_alpha_visited = dtmc_solve(nodes_Pchain_visited);
        if all(nodes_alpha_visited == 0) || any(isnan(nodes_alpha_visited))
            [nodes_alpha_visited, ~, ~, ~, ~] = dtmc_solve_reducible(nodes_Pchain_visited, [], struct('tol', GlobalConstants.FineTol));
        end
    catch
        [nodes_alpha_visited, ~, ~, ~, ~] = dtmc_solve_reducible(nodes_Pchain_visited, [], struct('tol', GlobalConstants.FineTol));
    end
    nodes_alpha = zeros(1,I*K); nodes_alpha(nodes_visited) = nodes_alpha_visited;

    % SPN-based fork correction for node visits: population-preserving SPN
    % analysis gives visit=1 for stations/Fork nodes and visit=n_sources
    % for Join nodes (one per incoming branch).
    if any(sn.nodetype == NodeType.Fork) && any(nodes_row_sums > 1 + GlobalConstants.FineTol)
        nIC = length(inchain{c});
        for idx = 1:length(nodes_alpha)
            if nodes_alpha(idx) > GlobalConstants.FineTol
                nd = floor((idx-1) / nIC) + 1;
                if sn.nodetype(nd) == NodeType.Join
                    r = inchain{c}(mod(idx-1, nIC) + 1);
                    col = (nd-1)*K + r;
                    n_sources = sum(sn.rtnodes(:, col) > GlobalConstants.FineTol);
                    nodes_alpha(idx) = n_sources;
                else
                    nodes_alpha(idx) = 1;
                end
            end
        end
    end

    nodevisits{c} = zeros(I,K);
    for ind=1:I
        for k=1:length(inchain{c})
            nodevisits{c}(ind,inchain{c}(k)) = nodes_alpha((ind-1)*length(inchain{c})+k);
        end
    end
    nodeNormSum = sum(nodevisits{c}(sn.stationToNode(refstatchain(c)),inchain{c})); % anchor is a STATION index
    if nodeNormSum > GlobalConstants.FineTol
        nodevisits{c} = nodevisits{c} / nodeNormSum;
    end
    nodevisits{c}(nodevisits{c}<0) = 0; % remove small numerical perturbations
end

for c=1:nchains
    nodevisits{c}(isnan(nodevisits{c})) = 0;
end

%% save results in sn
sn.visits = visits;
sn.nodevisits = nodevisits;
sn.inchain = inchain;
end

function seeds = chainSeeds(sn, inchain, stateful)
% Positions (refpos-1)*nIC+k of the chain classes that hold jobs at their reference station: a populated
% closed class, or an open class with a finite positive arrival rate at its source. Each class is seeded
% at its OWN reference station, since classes within a chain may name different ones. Positions are
% stateful indices when stateful is true, node indices otherwise.
nIC = length(inchain);
seeds = [];
for k=1:nIC
    r = inchain(k);
    refst = sn.refstat(r);
    if isfinite(sn.njobs(r))
        held = sn.njobs(r) > 0;
    else
        held = isfinite(sn.rates(refst,r)) && sn.rates(refst,r) > 0;
    end
    if held
        if stateful
            refpos = sn.stationToStateful(refst);
        else
            refpos = sn.stationToNode(refst);
        end
        seeds(end+1) = (refpos-1)*nIC + k; %#ok<AGROW>
    end
end
end

function edges = retrievalEdges(sn, inchain, retrieval, stateful)
% Extra reachability edges [from to] between chain-local positions. A retrieval cache switches a read class
% into a per-item retrieval class inside the node, and rt does not carry that switch, so without these edges
% the retrieval classes look unreachable. Positions are (statefulIdx-1)*nIC+k when stateful is true,
% (nodeIdx-1)*nIC+k otherwise.
nIC = length(inchain);
edges = zeros(0,2);
for ind = find(sn.nodetype(:)' == NodeType.Cache)
    rc = [];
    if numel(retrieval) >= ind && ~isempty(retrieval{ind})
        rc = retrieval{ind};
    elseif isfield(sn, 'nodeparam') && numel(sn.nodeparam) >= ind && isstruct(sn.nodeparam{ind}) ...
            && isfield(sn.nodeparam{ind}, 'retrievalClasses')
        rc = sn.nodeparam{ind}.retrievalClasses;
    end
    if isempty(rc)
        continue
    end
    if stateful
        pos = sn.nodeToStateful(ind);
    else
        pos = ind;
    end
    if isnan(pos) || pos <= 0
        continue
    end
    for k = 1:nIC
        r = inchain(k);
        if r > size(rc,2)
            continue
        end
        for out = unique(rc(rc(:,r) > 0, r))'
            kk = find(inchain == out, 1);
            if ~isempty(kk)
                edges(end+1,:) = [(pos-1)*nIC + k, (pos-1)*nIC + kk]; %#ok<AGROW>
            end
        end
    end
end
end

function reach = chainReachable(P, seeds, edges)
% States reachable from the seeds along nonzero routing entries and the extra edges; all states when
% there is no seed
n = size(P,1);
if isempty(seeds)
    reach = true(n,1);
    return
end
if ~isempty(edges)
    P = P + sparse(edges(:,1), edges(:,2), 1, n, n);
end
reach = false(n,1);
frontier = seeds(:);
reach(frontier) = true;
while ~isempty(frontier)
    nxt = find(any(P(frontier,:) ~= 0, 1));
    nxt = nxt(~reach(nxt));
    reach(nxt) = true;
    frontier = nxt(:);
end
end

function tf = hasServerTypes(sn, ist)
% True when the station declares heterogeneous server types, whose rates live in nodeparam
tf = false;
ind = sn.stationToNode(ist);
if isfield(sn, 'nodeparam') && iscell(sn.nodeparam) && ind <= length(sn.nodeparam) && ...
        isstruct(sn.nodeparam{ind}) && isfield(sn.nodeparam{ind}, 'nservertypes')
    tf = sn.nodeparam{ind}.nservertypes > 0;
end
end