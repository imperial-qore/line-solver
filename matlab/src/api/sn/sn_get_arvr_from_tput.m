%{ @file sn_get_arvr_from_tput.m
 %  @brief Computes average arrival rates at stations from throughputs
 %
 %  @author LINE Development Team
%}

%{
 % @brief Computes average arrival rates at stations from throughputs
 %
 % @details
 % Calculates the average arrival rate at each station
 % in steady-state from the station throughputs and routing matrix.
 %
 % @par Syntax:
 % @code
 % AN = sn_get_arvr_from_tput(sn, TN, TH)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>sn<td>Network structure
 % <tr><td>TN<td>Average throughputs at stations
 % <tr><td>TH<td>Throughput handles (optional)
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>AN<td>Average arrival rates at stations
 % </table>
%}
function AN=sn_get_arvr_from_tput(sn, TN, TH)

M = sn.nstations;
R = sn.nclasses;
if ~isempty(TH) && ~isempty(TN)
    AN = zeros(M,R);

    % Build mapping from stateful nodes to their position in rt matrix
    % rt is indexed by stateful nodes, not stations
    statefulNodes = find(sn.isstateful);
    nStateful = length(statefulNodes);

    % Build throughput vector for all stateful nodes (stations have TN, others need computation)
    TN_stateful = zeros(nStateful, R);
    for sf = 1:nStateful
        ind = statefulNodes(sf);
        ist = sn.nodeToStation(ind);
        if ist > 0
            % This stateful node is a station - use station throughput
            TN_stateful(sf, :) = TN(ist, :);
        else
            % This stateful node is not a station (e.g., Cache)
            % Compute throughput from routing and reference station throughput
            if sn.nodetype(ind) == NodeType.Cache
                % For Cache nodes, compute hit/miss class throughputs
                % from the reference station throughput and hit/miss probabilities
                hitclass = sn.nodeparam{ind}.hitclass;
                missclass = sn.nodeparam{ind}.missclass;

                % Get actual hit/miss probabilities if available
                if isfield(sn.nodeparam{ind}, 'actualhitprob') && ~isempty(sn.nodeparam{ind}.actualhitprob)
                    actualHitProb = sn.nodeparam{ind}.actualhitprob;
                    actualMissProb = sn.nodeparam{ind}.actualmissprob;
                else
                    % Actual probabilities not yet computed - skip this cache
                    % Arrival rates will be computed later when probabilities are available
                    continue;
                end

                % Only the READ classes drive the hit/miss split. A retrieval class
                % carries missclass = the read class's miss class (its return completes
                % the miss) but no probability of its own, so letting it through rewrote
                % the miss-class flow with 0. A released delayed hit leaves in the hit
                % class, so the hit-class flow is (hit + delayed-hit) times the read rate.
                if isfield(sn.nodeparam{ind}, 'retrievalClassIndices')
                    rcIdx = sn.nodeparam{ind}.retrievalClassIndices(:)';
                else
                    rcIdx = [];
                end
                actualDlyProb = zeros(1, R);
                if isfield(sn.nodeparam{ind}, 'actualdelayedhitprob') && ~isempty(sn.nodeparam{ind}.actualdelayedhitprob)
                    dl = sn.nodeparam{ind}.actualdelayedhitprob(:)';
                    dl(isnan(dl)) = 0;
                    actualDlyProb(1:numel(dl)) = dl;
                end
                % Find the chain and reference station for this cache
                refstatchain = sn_get_refstat_chain(sn);
                for c = 1:sn.nchains
                    inchain = sn.inchain{c};
                    refstat = refstatchain(c); % chain anchor station (sn.refstat is per CLASS, c is a chain)
                    totalTput = sum(TN(refstat, inchain));

                    % Set throughput for hit/miss classes
                    for origClass = 1:length(hitclass)
                        if any(rcIdx == origClass) || ~any(inchain == origClass)
                            continue
                        end
                        if hitclass(origClass) > 0 && hitclass(origClass) <= R
                            TN_stateful(sf, hitclass(origClass)) = totalTput * (actualHitProb(origClass) + actualDlyProb(origClass));
                        end
                        if missclass(origClass) > 0 && missclass(origClass) <= R
                            TN_stateful(sf, missclass(origClass)) = totalTput * actualMissProb(origClass);
                        end
                    end
                end
            end
        end
    end

    % A fetch leaves the Cache at the rate it returns to it, so each retrieval class's (Cache, class) column is an
    % UNKNOWN of the flow balance below, fed by whatever routes it back (fetch stations, or a Router between them and
    % the Cache). The open analyzers book the fetch flow to the READ class instead, which rt does not route from the
    % Cache; they supply the fetch stations' ArvR themselves (solver_{mva,nc}_retrieval_analyzer).
    ucache = [];   % rt column positions (sf-1)*R+k of the Cache retrieval-class flows
    for sf = 1:nStateful
        ind = statefulNodes(sf);
        if sn.nodetype(ind) ~= NodeType.Cache || ~isfield(sn.nodeparam{ind}, 'retrievalClassIndices') ...
                || ~isfield(sn.nodeparam{ind}, 'actualhitprob') || isempty(sn.nodeparam{ind}.actualhitprob)
            continue
        end
        rcIdx = sn.nodeparam{ind}.retrievalClassIndices(:)';
        rcIdx = unique(rcIdx(rcIdx >= 1 & rcIdx <= R));
        ucache = [ucache, (sf-1)*R + rcIdx]; %#ok<AGROW>
    end

    % Non-station, non-Cache stateful nodes (e.g., Router) have no throughput of their own. Solve the flow balance
    % x_u = x_k*P_ku + x_u*P_uu exactly: a sweep in node order left a Router fed by a later-declared Router at zero.
    isunk = false(nStateful,1);
    for sf = 1:nStateful
        ind = statefulNodes(sf);
        isunk(sf) = ~(sn.nodeToStation(ind) > 0) && sn.nodetype(ind) ~= NodeType.Cache;
    end
    if any(isunk) || ~isempty(ucache)
        ucols = [reshape(((find(isunk)-1)*R + (1:R))', 1, []), ucache]; % (sf,r) positions in rt, class-minor
        kcols = setdiff(1:nStateful*R, ucols);
        TNflat = reshape(TN_stateful', 1, []);
        rt = full(sn.rt);
        % a Cache's read-class rows carry NaN (state-dependent hit/miss switch); they are not flows of rt here
        rt(isnan(rt)) = 0;
        xu = (TNflat(kcols) * rt(kcols, ucols)) / (eye(numel(ucols)) - rt(ucols, ucols));
        TNflat(ucols) = xu;
        TN_stateful = reshape(TNflat, R, [])';
    end

    % Compute arrival rates using stateful node throughputs and rt matrix
    for ist=1:M
        ind_ist = sn.stationToNode(ist);
        if sn.nodetype(ind_ist)==NodeType.Source
            AN(ist,:) = 0;
        else
            % Find the position of this station in the stateful node list
            sf_ist = find(statefulNodes == ind_ist);
            if isempty(sf_ist)
                continue;
            end

            for sf_jst = 1:nStateful
                for k=1:R
                    for r=1:R
                        AN(ist,k) = AN(ist,k) + TN_stateful(sf_jst,r)*sn.rt((sf_jst-1)*R+r, (sf_ist-1)*R+k);
                    end
                end
            end
        end
    end
else
    AN = [];
end

if any(sn.fj(:))
    ANn = sn_get_node_arvr_from_tput(sn, TN, TH, AN);
    for ist=1:M
        AN(ist,:) = ANn(sn.stationToNode(ist),:);
    end
end

% see _kb/04-networkstruct.md (api/sn derived-field helpers) for rationale
if ~isempty(AN) && any(sn.nodetype == NodeType.Place)
    [x, ~, produced, placeNodes] = sn_pn_firing_rates(sn, TN, true);
    if ~isempty(x)
        for pp = 1:length(placeNodes)
            ist = sn.nodeToStation(placeNodes(pp));
            if ist > 0
                for k = 1:R
                    AN(ist, k) = produced(:, pp, k)' * x;
                end
            end
        end
    end
end

end
