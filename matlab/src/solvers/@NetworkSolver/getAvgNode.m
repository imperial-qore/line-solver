function [QNn,UNn,RNn,TNn,ANn,WNn] = getAvgNode(self, Q, U, R, T, A, W)
% [QNN,UNN,RNN,TNN,ANn,WNn] = GETNODEAVG(Q, U, R, T, A, W)
%
% Compute average utilizations at steady-state for all nodes

self.assertNetworkQuery('getAvgNode');
if nargin == 1 % no parameter
    if   isempty(self.model.handles) || ~isfield(self.model.handles,'Q') || ...
        ~isfield(self.model.handles,'U') || ~isfield(self.model.handles,'R') || ...
        ~isfield(self.model.handles,'T') || ~isfield(self.model.handles,'A') || ...
        ~isfield(self.model.handles,'W')
        reset(self); % reset in case there are partial results saved
    end
    [Q,U,R,T,A,W] = self.getAvgHandles;
elseif nargin == 2
    handlers = Q;
    [Q,U,R,T,A,W] = deal(handlers{:}); % set Q=handlers{1}, U=handlers{2}, ...
end

[QN,UN,RN,TN,AN,WN] = self.getAvg(Q,U,R,T,A,W);
if isempty(QN)
    [QNn, UNn, RNn, TNn, ANn, WNn] = deal([]); % set each to []
    return
end

sn = self.model.getStruct; % must be called after getAvg eg for caches

% Resync each Cache node's hit/miss/delayed-hit split from the just-run solver's
% node-server result into the local struct before reconstructing node
% throughputs. see _kb/09-ldes-and-cache.md for rationale
for ind = 1:sn.nnodes
    if sn.nodetype(ind) == NodeType.Cache
        node = self.model.nodes{ind};
        if isprop(node.server, 'actualHitProb') && ~isempty(node.server.actualHitProb)
            sn.nodeparam{ind}.actualhitprob  = full(node.server.actualHitProb);
            sn.nodeparam{ind}.actualmissprob = full(node.server.actualMissProb);
        end
        if isprop(node.server, 'actualDelayedHitProb') && ~isempty(node.server.actualDelayedHitProb)
            sn.nodeparam{ind}.actualdelayedhitprob = full(node.server.actualDelayedHitProb);
        end
    end
end

I = sn.nnodes;  % Physical nodes only
M = sn.nstations;
R = sn.nclasses;
F = sn.nregions;  % Number of FCR virtual nodes

% Total nodes includes physical nodes + FCR virtual nodes
totalNodes = I + F;

% get average metrics that are zero at non-station nodes
QNn = zeros(totalNodes, R);
UNn = zeros(totalNodes, R);
RNn = zeros(totalNodes, R);
WNn = zeros(totalNodes, R);

% Map station metrics to node metrics
for ist=1:M
    ind = sn.stationToNode(ist);
    QNn(ind,:) = QN(ist,:);
    UNn(ind,:) = UN(ist,:);
    RNn(ind,:) = RN(ist,:);
    WNn(ind,:) = WN(ist,:);
end

% get the remaining node average metrics
ANn = sn_get_node_arvr_from_tput(sn, TN(1:M,:), T, AN);
TNn = sn_get_node_tput_from_tput(sn, TN(1:M,:), T, ANn);

% A cache leaves its hit/miss routing as NaN until it is solved, so the node visits split the read flow
% evenly; re-derive the arrivals at the non-station nodes a cache feeds (ClassSwitch, Sink, a further
% Cache) from its solved hit/miss throughput along rtnodes, then the node throughputs from those
% arrivals. A cache feeding a cache needs one pass per level, so iterate to the fixed point.
for pass = 1:I
    changed = false;
    for cacheInd = 1:I
        if sn.nodetype(cacheInd) ~= NodeType.Cache
            continue
        end
        hitclass = sn.nodeparam{cacheInd}.hitclass;
        missclass = sn.nodeparam{cacheInd}.missclass;
        outclasses = unique([hitclass(hitclass > 0), missclass(missclass > 0)]);
        for ind = 1:I
            if ind == cacheInd || sn.nodeToStation(ind) > 0
                continue
            end
            for s = 1:R
                p = full(sn.rtnodes((cacheInd-1)*R + outclasses, (ind-1)*R + s));
                fed = p > 0;
                if any(fed)
                    arv = TNn(cacheInd, outclasses(fed)) * p(fed);
                    if abs(ANn(ind, s) - arv) > GlobalConstants.FineTol * max(1, arv)
                        ANn(ind, s) = arv;
                        changed = true;
                    end
                end
            end
        end
    end
    if ~changed
        break
    end
    TNn = sn_get_node_tput_from_tput(sn, TN(1:M,:), T, ANn);
end
% The station arrivals were derived from routing that still split each read evenly; with the node
% throughputs settled, re-derive them by flow balance into each station.
if any(sn.nodetype == NodeType.Cache)
    flow = full(sn.rtnodes);
    flow(isnan(flow)) = 0;
    inflow = reshape(TNn(1:I,:)', 1, I*R) * flow;
    for ist = 1:M
        ind = sn.stationToNode(ist);
        if sn.nodetype(ind) ~= NodeType.Source
            ANn(ind,:) = inflow((ind-1)*R + (1:R));
        end
    end
end

% Extend ANn and TNn to include FCR rows
if F > 0
    ANn = [ANn; NaN(F, R)];  % FCR A is NaN (JMT doesn't provide)
    TNn = [TNn; zeros(F, R)];
end

% Map FCR pseudo-station metrics to FCR node indices
% FCR metrics are stored at station indices M+1 to M+F in self.result.Avg
% FCR node indices are I+1 to I+F in node-level matrices
% Note: getAvg() only returns station-level metrics (1:M), so we access FCR
% metrics directly from self.result.Avg
if F > 0 && isfield(self.result, 'Avg') && size(self.result.Avg.Q, 1) > M
    for f = 1:F
        fcrStationIdx = M + f;  % FCR pseudo-station index in result matrices
        fcrNodeIdx = I + f;     % FCR node index in nodenames
        QNn(fcrNodeIdx,:) = self.result.Avg.Q(fcrStationIdx,:);
        UNn(fcrNodeIdx,:) = self.result.Avg.U(fcrStationIdx,:);
        RNn(fcrNodeIdx,:) = self.result.Avg.R(fcrStationIdx,:);
        WNn(fcrNodeIdx,:) = self.result.Avg.W(fcrStationIdx,:);
        TNn(fcrNodeIdx,:) = self.result.Avg.T(fcrStationIdx,:);
        % ANn for FCR is NaN (already set above)
    end
end

end
