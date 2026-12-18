function [result, parsed] = getResults(self)
% [RESULT, PARSED] = GETRESULTS()

options = self.getOptions;

% Check if result file exists, if not run the analyzer first
% Need to handle case where filePath/fileName haven't been set yet
needsAnalyzer = false;
if isempty(self.filePath) || isempty(self.fileName)
    needsAnalyzer = true;
else
    switch options.method
        case {'jsim','default'}
            fileName = [getFileName(self),'.jsim-result.jsim'];
        otherwise
            fileName = [getFileName(self),'.jmva-result.jmva'];
    end
    filePath = [getFilePath(self),filesep,fileName];
    if ~exist(filePath,'file')
        needsAnalyzer = true;
    end
end
if needsAnalyzer
    % Result file doesn't exist, need to run the simulation first
    % runAnalyzer() calls getResults() internally and stores result in self.result
    % It may also clean up the temp directory, so we return the cached result
    runAnalyzer(self, options);
    result = self.result;
    parsed = struct(); % parsed data not available after cleanup
    return;
end

switch options.method
    case {'jsim','default'}
        [result, parsed] = self.getResultsJSIM;
    otherwise
        [result, parsed] = self.getResultsJMVA;
end

sn = self.model.getStruct;

% Extend matrices to include FCR rows at indices nstations+1 to nstations+nregions
% This allows FCR metrics to be stored directly without custom fields
totalRows = sn.nstations + sn.nregions;
result.Avg.Q = zeros(totalRows, sn.nclasses);
result.Avg.U = zeros(totalRows, sn.nclasses);
result.Avg.R = zeros(totalRows, sn.nclasses);
result.Avg.T = zeros(totalRows, sn.nclasses);
result.Avg.A = zeros(totalRows, sn.nclasses);
result.Avg.W = zeros(totalRows, sn.nclasses);
result.Avg.Tard = zeros(totalRows, sn.nclasses);
result.Avg.SysTard = zeros(1, sn.nclasses);
% FCR-only metrics: weighted occupation ('FCR Capacity') and memory occupation
% ('FCR Memory'). Populated at FCR rows only; NaN elsewhere.
result.Avg.Weight = NaN(totalRows, sn.nclasses);
result.Avg.MemOcc = NaN(totalRows, sn.nclasses);

% RECURRENCE TEST FOR CLOSED CLASSES. JMT may stop a measure of a closed class
% before it has analyzed more samples than the class's CHAIN holds jobs; such a
% measure estimates nothing. chainPop(r) is that chain population (it used to
% be read as sn.njobs of the class alone, through a class index mistaken for a
% chain index). What an unmeasured cell holds depends on WHY it is unmeasured:
% a class with zero visits in its chain is structurally transient, so its
% steady-state value is exactly 0; any other class (e.g. a low-priority class
% starved behind higher ones, prio_hol_closed) is recurrent and merely
% unconverged, so it is NaN, not a fabricated 0 (fixed 2026-11-14).
chainPop = Inf(1, sn.nclasses);
unmeasuredValue = NaN(1, sn.nclasses);
for c = 1:sn.nchains
    inchain = find(sn.chains(c,:));
    njc = sn.njobs(inchain);
    chainPop(inchain) = sum(njc(isfinite(njc)));
    unmeasuredValue(inchain(sum(sn.visits{c}(:,inchain),1) == 0)) = 0;
end
% The same split PER CELL, for a station measure: a class with zero visits AT
% THIS STATION is structurally absent there, so its steady-state value is
% exactly 0 even when the class circulates elsewhere (closed Class2 at the
% Source of test_OQN_1, the off-route cells of test_CQN_JMT_5_sparse_*). Only a
% class that visits the station and went unconverged is NaN (2026-11-16). The
% class-level unmeasuredValue stays for System Tardiness, which has no station.
unmeasuredCell = repmat(unmeasuredValue, sn.nstations, 1);
for c = 1:sn.nchains
    inchain = find(sn.chains(c,:));
    for r = inchain
        unmeasuredCell(sn.visits{c}(:,r) == 0, r) = 0;
    end
end
% A JOIN is the one station where visits and presence part: sn.visits counts
% the parents it RELEASES, while the jobs it holds are the siblings that ARRIVE.
% When the parent's class differs from the class its siblings arrive in (a class
% switch after the Fork, fj_cs_postfork), the parent's class departs the Join
% without ever waiting there, so its unmeasured queue measures are exactly 0. A
% class arrives iff a station it visits routes into the Join in that class.
K = sn.nclasses;
for c = 1:sn.nchains
    inchain = find(sn.chains(c,:));
    for ist = find(sn.nodetype(sn.stationToNode) == NodeType.Join)'
        jsf = sn.stationToStateful(ist);
        for r = inchain
            if sn.visits{c}(jsf, r) == 0
                continue
            end
            arrives = false;
            for s = inchain
                src = find(sn.visits{c}(:, s) > 0);
                if any(sn.rt((src-1)*K + s, (jsf-1)*K + r) > 0)
                    arrives = true;
                    break
                end
            end
            if ~arrives
                unmeasuredCell(ist, r) = 0;
            end
        end
    end
end
% A cell no JMT measure ever SAMPLED (analyzed + discarded = 0 in every measure
% reported for that station and class) never held a job of that class during
% the run, so it is 0 too. sn.visits cannot see this under REDUCIBLE routing:
% test_CQN_Reduc_2 alternates Class1@Delay -> Class2@Queue1 -> Class1@Delay,
% visits read 0.5 in all four cells, yet from the initial state Class2 never
% reaches the Delay nor Class1 the queue. A starved class that is PRESENT
% (prio_hol_closed's HOLQueue Class2, whose QLen took 36-190 samples) keeps NaN.
cellSampled = false(sn.nstations, sn.nclasses);
for m = 1:length(result.metric)
    metric = result.metric{m};
    if ~isfield(metric, 'station') || ~isfield(metric, 'class') || ~isfield(metric, 'analyzedSamples')
        continue % region, fork-join and system measures name no station-class cell
    end
    nd = find(strcmp(sn.nodenames, metric.station), 1);
    r = find(strcmp(sn.classnames, metric.class), 1);
    if isempty(nd) || isempty(r) || isnan(sn.nodeToStation(nd))
        continue
    end
    nsamp = metric.analyzedSamples;
    if isfield(metric, 'discardedSamples')
        nsamp = nsamp + metric.discardedSamples;
    end
    cellSampled(sn.nodeToStation(nd), r) = cellSampled(sn.nodeToStation(nd), r) || nsamp > 0;
end
unmeasuredCell(~cellSampled) = 0;
% Cells left NaN by that rule, so that getAvg keeps them NaN: its filterMetric
% zeroes every NaN as a disabled handle, which turned prio_hol_closed's HOLQueue
% Class2 Util/RespT/Tput back into the fabricated 0 (Python's `unmeasured` mask).
result.Avg.Unmeasured = false(sn.nstations, sn.nclasses);

% Set FCR U and A to NaN (JMT doesn't provide these for regions)
if sn.nregions > 0
    fcrRowStart = sn.nstations + 1;
    fcrRowEnd = sn.nstations + sn.nregions;
    result.Avg.U(fcrRowStart:fcrRowEnd, :) = NaN;
    result.Avg.A(fcrRowStart:fcrRowEnd, :) = NaN;  % JMT reports no region ArvR
end

% Initialize CI storage (half-widths)
[confintEnabled, ~] = Solver.parseConfInt(options.confint);
if confintEnabled
    result.Avg.QCI = zeros(sn.nstations, sn.nclasses);
    result.Avg.UCI = zeros(sn.nstations, sn.nclasses);
    result.Avg.RCI = zeros(sn.nstations, sn.nclasses);
    result.Avg.TCI = zeros(sn.nstations, sn.nclasses);
    result.Avg.ACI = zeros(sn.nstations, sn.nclasses);
    result.Avg.WCI = zeros(sn.nstations, sn.nclasses);
    result.Avg.TardCI = zeros(sn.nstations, sn.nclasses);
    result.Avg.SysTardCI = zeros(1, sn.nclasses);
end

% Fork-join section measures, per (fork node, class); see saveFJMetrics
fjRespT = NaN(sn.nnodes, sn.nclasses);
fjQLen = NaN(sn.nnodes, sn.nclasses);

for m=1:length(result.metric)
    metric = result.metric{m};
    % Compute CI half-width from JMT bounds
    if confintEnabled && isfield(metric, 'upperLimit') && isfield(metric, 'lowerLimit')
        ciHalfWidth = (metric.upperLimit - metric.lowerLimit) / 2;
    else
        ciHalfWidth = 0;
    end

    % Check if this is a region (FCR) metric
    % FCR metrics can be identified by either nodeType='region' or station name starting with 'FCRegion'
    isFCRMetric = false;
    fcrStationName = '';
    if isfield(metric, 'nodeType') && strcmp(metric.nodeType, 'region')
        isFCRMetric = true;
        if isfield(metric, 'station')
            fcrStationName = metric.station;
        end
    elseif isfield(metric, 'station') && startsWith(metric.station, 'FCRegion')
        % JMT may not echo nodeType, detect by station name pattern
        isFCRMetric = true;
        fcrStationName = metric.station;
    end

    if isFCRMetric && ~isempty(fcrStationName) && startsWith(fcrStationName, 'FCRegion')
        fcrIndexStr = fcrStationName(9:end);  % Extract number after "FCRegion"
        fcrIndex = str2double(fcrIndexStr);
        if ~isnan(fcrIndex) && fcrIndex >= 1 && fcrIndex <= sn.nregions
            % FCR row index in result matrices: nstations + fcrIndex
            fcrRowIdx = sn.nstations + fcrIndex;
            % FCR metrics from JMT are aggregate (not per-class), distribute across classes
            switch metric.measureType
                case 'Number of Customers'
                    for r = 1:sn.nclasses
                        result.Avg.Q(fcrRowIdx, r) = metric.meanValue / sn.nclasses;
                    end
                case 'Response Time'
                    for r = 1:sn.nclasses
                        result.Avg.R(fcrRowIdx, r) = metric.meanValue;
                    end
                case 'Residence Time'
                    for r = 1:sn.nclasses
                        result.Avg.W(fcrRowIdx, r) = metric.meanValue;
                    end
                case 'Throughput'
                    for r = 1:sn.nclasses
                        result.Avg.T(fcrRowIdx, r) = metric.meanValue / sn.nclasses;
                    end
                case 'Arrival Rate'
                    for r = 1:sn.nclasses
                        result.Avg.A(fcrRowIdx, r) = metric.meanValue / sn.nclasses;
                    end
                case 'FCR Capacity'   % JMT weighted occupation (Total Weight)
                    for r = 1:sn.nclasses
                        result.Avg.Weight(fcrRowIdx, r) = metric.meanValue / sn.nclasses;
                    end
                case 'FCR Memory'     % JMT memory occupation
                    for r = 1:sn.nclasses
                        result.Avg.MemOcc(fcrRowIdx, r) = metric.meanValue / sn.nclasses;
                    end
            end
        end
        continue;  % Skip to next metric
    end

    switch metric.measureType
        case MetricType.toText(MetricType.QLen)
            i = sn.nodeToStation(find(sn.nodenames == metric.station));
            r = find(cellfun(@(c) strcmp(c,metric.class), sn.classnames));
            if isinf(sn.njobs(r))
                result.Avg.Q(i,r) = metric.meanValue;
                if confintEnabled
                    result.Avg.QCI(i,r) = ciHalfWidth;
                end
            else % 'closed'
                if metric.analyzedSamples > chainPop(r)  % recurrence test, see chainPop above
                    result.Avg.Q(i,r) = metric.meanValue;
                    if confintEnabled
                        result.Avg.QCI(i,r) = ciHalfWidth;
                    end
                else
                    result.Avg.Q(i,r) = unmeasuredCell(i,r);
                    result.Avg.Unmeasured(i,r) = result.Avg.Unmeasured(i,r) || isnan(unmeasuredCell(i,r));
                end
            end
        case MetricType.toText(MetricType.Util)
            i = sn.nodeToStation(find(sn.nodenames == metric.station));
            r = find(cellfun(@(c) strcmp(c,metric.class), sn.classnames));
            if isinf(sn.njobs(r))
                result.Avg.U(i,r) = metric.meanValue;
                if confintEnabled
                    result.Avg.UCI(i,r) = ciHalfWidth;
                end
            else % 'closed'
                if metric.analyzedSamples > chainPop(r)  % recurrence test, see chainPop above
                    result.Avg.U(i,r) = metric.meanValue;
                    if confintEnabled
                        result.Avg.UCI(i,r) = ciHalfWidth;
                    end
                else
                    result.Avg.U(i,r) = unmeasuredCell(i,r);
                    result.Avg.Unmeasured(i,r) = result.Avg.Unmeasured(i,r) || isnan(unmeasuredCell(i,r));
                end
            end
        case MetricType.toText(MetricType.RespT)
            i = sn.nodeToStation(find(sn.nodenames == metric.station));
            r = find(cellfun(@(c) strcmp(c,metric.class), sn.classnames));
            if isinf(sn.njobs(r))
                result.Avg.R(i,r) = metric.meanValue;
                if confintEnabled
                    result.Avg.RCI(i,r) = ciHalfWidth;
                end
            else % 'closed'
                if metric.analyzedSamples > chainPop(r)  % recurrence test, see chainPop above
                    result.Avg.R(i,r) = metric.meanValue;
                    if confintEnabled
                        result.Avg.RCI(i,r) = ciHalfWidth;
                    end
                else
                    result.Avg.R(i,r) = unmeasuredCell(i,r);
                    result.Avg.Unmeasured(i,r) = result.Avg.Unmeasured(i,r) || isnan(unmeasuredCell(i,r));
                end
            end
        case MetricType.toText(MetricType.ResidT)
            % JMT ResidT is inconsistently defined with LINE's on some
            % difficult class switching cases, hence we recompute it at the
            % level of the NetworkSolver class to preserve consistency

%             i = sn.nodeToStation(find(sn.nodenames == metric.station));
%             r = find(cellfun(@(c) strcmp(c,metric.class), sn.classnames));
%             if isinf(sn.njobs(r))
%                 result.Avg.W(i,r) = metric.meanValue;
%             else % 'closed'
%                 N = sn.njobs;
%                 chainIdx = find(sn.classnames == metric.class);
%                 if metric.analyzedSamples > sum(sn.njobs(chainIdx))  % for a class to be considered recurrent we ask more samples than jobs in the corresponding closed chain
%                     result.Avg.W(i,r) = metric.meanValue;
%                 else
%                     result.Avg.W(i,r) = 0;
%                 end
%             end
        case MetricType.toText(MetricType.ArvR)
            i = sn.nodeToStation(find(sn.nodenames == metric.station));
            r = find(cellfun(@(c) strcmp(c,metric.class), sn.classnames));
            if isinf(sn.njobs(r))
                result.Avg.A(i,r) = metric.meanValue;
                if confintEnabled
                    result.Avg.ACI(i,r) = ciHalfWidth;
                end
            else % 'closed'
                if metric.analyzedSamples > chainPop(r)  % recurrence test, see chainPop above
                    result.Avg.A(i,r) = metric.meanValue;
                    if confintEnabled
                        result.Avg.ACI(i,r) = ciHalfWidth;
                    end
                else
                    result.Avg.A(i,r) = unmeasuredCell(i,r);
                    result.Avg.Unmeasured(i,r) = result.Avg.Unmeasured(i,r) || isnan(unmeasuredCell(i,r));
                end
            end
        case MetricType.toText(MetricType.Tput)
            i = sn.nodeToStation(find(sn.nodenames == metric.station));
            r = find(cellfun(@(c) strcmp(c,metric.class), sn.classnames));
            if isinf(sn.njobs(r))
                result.Avg.T(i,r) = metric.meanValue;
                if confintEnabled
                    result.Avg.TCI(i,r) = ciHalfWidth;
                end
            else % 'closed'
                if metric.analyzedSamples > chainPop(r)  % recurrence test, see chainPop above
                    result.Avg.T(i,r) = metric.meanValue;
                    if confintEnabled
                        result.Avg.TCI(i,r) = ciHalfWidth;
                    end
                else
                    result.Avg.T(i,r) = unmeasuredCell(i,r);
                    result.Avg.Unmeasured(i,r) = result.Avg.Unmeasured(i,r) || isnan(unmeasuredCell(i,r));
                end
            end
        case MetricType.toText(MetricType.Tard)
            i = sn.nodeToStation(find(sn.nodenames == metric.station));
            r = find(cellfun(@(c) strcmp(c,metric.class), sn.classnames));
            if isinf(sn.njobs(r))
                result.Avg.Tard(i,r) = metric.meanValue;
                if confintEnabled
                    result.Avg.TardCI(i,r) = ciHalfWidth;
                end
            else % 'closed'
                if metric.analyzedSamples > chainPop(r)  % recurrence test, see chainPop above
                    result.Avg.Tard(i,r) = metric.meanValue;
                    if confintEnabled
                        result.Avg.TardCI(i,r) = ciHalfWidth;
                    end
                else
                    result.Avg.Tard(i,r) = unmeasuredCell(i,r);
                end
            end
        case MetricType.toText(MetricType.SysTard)
            r = find(cellfun(@(c) strcmp(c,metric.class), sn.classnames));
            if isinf(sn.njobs(r))
                result.Avg.SysTard(1,r) = metric.meanValue;
                if confintEnabled
                    result.Avg.SysTardCI(1,r) = ciHalfWidth;
                end
            else % 'closed'
                if metric.analyzedSamples > chainPop(r)  % recurrence test, see chainPop above
                    result.Avg.SysTard(1,r) = metric.meanValue;
                    if confintEnabled
                        result.Avg.SysTardCI(1,r) = ciHalfWidth;
                    end
                else
                    result.Avg.SysTard(1,r) = unmeasuredValue(r);
                end
            end

        case {'Fork Join Response Time', 'Fork Join Number of Customers'}
            f = find(strcmp(sn.nodenames, metric.station), 1);
            r = find(strcmp(sn.classnames, metric.class), 1);
            if ~isempty(f) && ~isempty(r)
                if strcmp(metric.measureType, 'Fork Join Response Time')
                    fjRespT(f,r) = metric.meanValue;
                else
                    fjQLen(f,r) = metric.meanValue;
                end
            end

        case 'Cache Hit Rate'
            % Store cache hit rate for later processing
            % Find the cache node by station name
            cacheNodeIdx = find(cellfun(@(c) strcmp(c, metric.station), sn.nodenames));
            hitClassIdx = find(cellfun(@(c) strcmp(c, metric.class), sn.classnames));
            if ~isempty(cacheNodeIdx) && ~isempty(hitClassIdx) && sn.nodetype(cacheNodeIdx) == NodeType.Cache
                % Initialize cache hit rate storage if not exists
                if ~isfield(result, 'CacheHitRate')
                    result.CacheHitRate = struct();
                end
                % Store hit rate keyed by cache node index
                fieldName = sprintf('node%d', cacheNodeIdx);
                if ~isfield(result.CacheHitRate, fieldName)
                    result.CacheHitRate.(fieldName) = zeros(1, sn.nclasses);
                end
                % Find the original class (the one that maps to this hit class)
                hitclass = sn.nodeparam{cacheNodeIdx}.hitclass;
                for r = 1:length(hitclass)
                    if hitclass(r) == hitClassIdx
                        result.CacheHitRate.(fieldName)(r) = metric.meanValue;
                        break;
                    end
                end
            end

    end
end

% JMT keeps no utilization at an ordinary Place (a storage section with no server). A Place is an
% INF station, so U == Q, the value SolverCTMC, SolverSSA and SolverNC report. A queueing place keeps
% the busy-server utilization JMT measures for its embedded queue.
for ist = 1:sn.nstations
    pnode = self.model.nodes{sn.stationToNode(ist)};
    if isa(pnode, 'Place') && ~pnode.isQueueing()
        result.Avg.U(ist, :) = result.Avg.Q(ist, :);
        if confintEnabled
            result.Avg.UCI(ist, :) = result.Avg.QCI(ist, :);
        end
    end
end

% Region loss metrics for getAvgRegionLossTable. JMT exposes no region drop
% measure and its region Throughput is the carried (admitted) rate, so the
% offered rate is reconstructed by flow balance: the rate at which external
% stations route jobs across the region boundary (unaffected by the drop).
% DropRateNfcr = offered - carried, clamped at 0, and zeroed for non-DROP
% (blocking/WAITQ) regions. Mirrors the LDES result.FCR.* convention so the
% table is solver-agnostic.
if sn.nregions > 0
    M = sn.nstations; K = sn.nclasses;
    TNstat = result.Avg.T(1:M, :);
    rt = sn.rt;  % (M*K) x (M*K), station-major (station-1)*K + class
    offered = zeros(sn.nregions, K);
    % The region Throughput JMT reports is ONE value for all classes, and its
    % even split gave every class the same carried rate. The per-class carried
    % rate is the class-r flow LEAVING the region, from the per-class station
    % throughputs (departures to the Sink are routed to the Source in sn.rt).
    TNfcr = zeros(sn.nregions, K);
    for f = 1:sn.nregions
        mask = sn_region_members(sn, f, sn.region{f}, []);
        member = find(mask);
        for r = 1:K
            for ii = member
                for j = 1:M
                    if any(member == j), continue; end
                    TNfcr(f, r) = TNfcr(f, r) + TNstat(ii, r) * sum(rt((ii-1)*K + r, (j-1)*K + (1:K)));
                end
            end
            acc = 0;
            for ii = member
                for j = 1:M
                    if any(member == j), continue; end
                    for rp = 1:K
                        w = rt((j-1)*K + rp, (ii-1)*K + r);
                        if w ~= 0
                            acc = acc + TNstat(j, rp) * w;
                        end
                    end
                end
            end
            offered(f, r) = acc;
        end
    end
    DropRateNfcr = max(0, offered - TNfcr);
    if isfield(sn, 'regionrule') && ~isempty(sn.regionrule) ...
            && isequal(size(sn.regionrule), size(DropRateNfcr))
        DropRateNfcr(sn.regionrule ~= DropStrategy.DROP) = 0;  % only DROP loses
    end
    result.FCR.TNfcr = TNfcr;
    result.FCR.DropRateNfcr = DropRateNfcr;
end

% Fork-join section metrics for getAvgFJ: FJRespT and FJQLen as JMT measured
% them at the Fork, FJTput the class throughput at the matching Join.
if isfield(sn, 'fj') && ~isempty(sn.fj) && any(sn.fj(:))
    [forks, joins] = find(sn.fj);
    fjpairs = sortrows([forks(:), joins(:)]);
    P = size(fjpairs, 1);
    FJ = struct('forks', fjpairs(:,1)', 'joins', fjpairs(:,2)', ...
        'QLen', zeros(P, sn.nclasses), 'RespT', zeros(P, sn.nclasses), 'Tput', zeros(P, sn.nclasses));
    for p = 1:P
        jst = sn.nodeToStation(fjpairs(p,2));
        for r = 1:sn.nclasses
            if isfinite(fjRespT(fjpairs(p,1), r))
                FJ.RespT(p,r) = fjRespT(fjpairs(p,1), r);
                if isfinite(fjQLen(fjpairs(p,1), r))
                    FJ.QLen(p,r) = fjQLen(fjpairs(p,1), r);
                end
                if ~isnan(jst)
                    FJ.Tput(p,r) = result.Avg.T(jst, r);
                end
            end
        end
    end
    result.FJ = FJ;
end

% Set self.result AFTER the for loop completes, so FCR metrics are included
self.result = result;
end
