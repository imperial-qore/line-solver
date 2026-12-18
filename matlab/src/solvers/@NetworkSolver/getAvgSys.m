function [CNchain,XNchain] = getAvgSys(self,R,T)
% [CNCHAIN,XNCHAIN] = GETAVGSYS(SELF,R,T)

% Return average system metrics at steady state
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 3
    R = self.getAvgRespTHandles;
    T = self.getAvgTputHandles;
end
[~,~,RN,TN] = self.getAvg([],[],R,T,[],[]);
% Read the struct only AFTER the solve: a Cache's hit/miss routing is set by
% the analyzer (actualHitProb), and the struct taken before it carries NaN in
% the cache rows of sn.rt, which made a fresh SSA(...).avgSysTable() report
% SysRespT and SysTput as NaN on Tutorial 6.
sn = self.model.getStruct();
RN(sn.nodeToStation(find(sn.nodetype == NodeType.Join)), :) = 0;
for f=find(sn.nodetype == NodeType.Fork)'
    % find join associated to fork f
    joinIdx = find(sn.fj(f,:));
    if isempty(joinIdx)
        % No join nodes for this fork, no synchronisation delay
        continue;
    end
    for c=1:sn.nchains
        inchain = sn.inchain{c};
        nJobsChain = sum(sn.njobs(find(sn.chains(c,:)))); %#ok<FNDSB>
        if isinf(nJobsChain) % limit this calculation to open chains as we can use Little's Law for closed chains
        for r=inchain
            if RN(sn.nodeToStation(joinIdx), r) == 0
                % Find the parallel paths coming out of the fork
                %[ri, stat, RN] = ModelAdapter.paths(sn, self.model.getLinkedRoutingMatrix{r,r}, f, joinIdx, r, RN, 0, []);
                % pathsCS indexes the class-expanded routing matrix as
                % (class-1)*orignodes + node, so the node count is an argument
                % in its own right and cannot be inferred from the matrix
                [ri, stat, RN] = ModelAdapter.pathsCS(sn, sn.nnodes, cell2mat(self.model.getLinkedRoutingMatrix), f, joinIdx, r, RN, 0, []);
                lambdai = 1./ri;
                d0 = 0;
                parallel_branches = length(ri);
                for pow=0:(parallel_branches - 1)
                    current_sum = sum(1./sum(nchoosek(lambdai, pow + 1),2));
                    d0 = d0 + (-1)^pow * current_sum;
                end
                RN(sn.nodeToStation(joinIdx), r) = d0; % this also includes the mean time in the fork section for class r
                RN(stat, r) = 0; % this is already counted in d0
            end
        end
        end
    end
end

refstats = sn.refstat;
% classes in a chain may each name their own reference station; chain-level
% throughput and cycle time are read at the chain anchor
refstatchain = sn_get_refstat_chain(sn);
completes = true(1,sn.nclasses);
for r=1:sn.nclasses
    completes(r) = T{refstats(r),r}.class.completes;
end

% alpha and CNclass feed only the open-chain cycle time below (a closed
% chain takes Little's law, CNchain = N/XNchain), so they are computed for
% the open chains alone; the closed-chain entries stay at zero and are never
% read
openchain = false(1,sn.nchains);
for c=1:sn.nchains
    openchain(c) = isinf(sum(sn.njobs(find(sn.chains(c,:))))); %#ok<FNDSB>
end

% compute chain visits
alpha = zeros(sn.nstations,sn.nclasses);
CNclass = zeros(1,sn.nclasses);
for c=find(openchain)
    inchain = sn.inchain{c};
    for r=inchain
        CNclass(r)=0;
        if ~isempty(RN) % if not empty
            for i=1:sn.nstations
                if ~(isinf(sn.njobs(r)) && i==sn.refstat(r)) % if not source
                    CNclass(r) = CNclass(r) + sn.visits{c}(sn.stationToStateful(i),r)*RN(i,r)/sn.visits{c}(sn.stationToStateful(sn.refstat(r)),r);
                end
            end
        end
    end
end

for c=find(openchain)
    inchain = sn.inchain{c};
    completingclasses = sn.chains(c,:) & completes;
    for i=1:sn.nstations
        if sn.refclass(c)>0
            for k=intersect(find(sn.refclass), inchain) % for all classes within the chain, each normalized at its own reference station
                alpha(i,k) = alpha(i,k) + sn.visits{c}(sn.stationToStateful(i),k)/sum(sn.visits{c}(sn.stationToStateful(sn.refstat(k)),completingclasses));
            end
        else
            for k=inchain % for all classes within the chain, each normalized at its own reference station
                alpha(i,k) = alpha(i,k) + sn.visits{c}(sn.stationToStateful(i),k)/sum(sn.visits{c}(sn.stationToStateful(sn.refstat(k)),completingclasses));
            end
        end
    end
end
alpha(~isfinite(alpha))=0;

% compute average chain metrics
% sn.rt is indexed by stateful node: absorb the non-station ones (e.g. a Cache)
% so that rows and columns below are station indexed like TN
rtst = sn_rt_stations(sn);
CNchain = zeros(1,sn.nchains);
XNchain = zeros(1,sn.nchains);
for c=1:sn.nchains
    inchain = sn.inchain{c};
    completingclasses = find(sn.chains(c,:) & completes);
    if ~isempty(TN)
        XNchain(c) = 0;
        % the chain system throughput is read at the chain anchor, which classes
        % in the chain need not individually share
        ref = refstatchain(c);
        % we now compute the incoming system throughput to the
        % reference station from completing classes
        for i=1:sn.nstations
            for r=completingclasses(:)'
                if any(intersect(find(sn.refclass), inchain))
                    for s=intersect(find(sn.refclass), inchain)
                        if ~isnan(TN(i,r))
                            XNchain(c) = XNchain(c) + rtst((i-1)*sn.nclasses + r, (ref-1)*sn.nclasses + s )*TN(i,r);
                        end
                    end
                else
                    for s=inchain(:)'
                        if ~isnan(TN(i,r))
                            XNchain(c) = XNchain(c) + rtst((i-1)*sn.nclasses + r, (ref-1)*sn.nclasses + s )*TN(i,r);
                        end
                    end
                end
            end
        end
    end

    % If this is a closed chain we simply apply Little's law
    nJobsChain = sum(sn.njobs(find(sn.chains(c,:)))); %#ok<FNDSB>
    if isinf(nJobsChain)
        if length(inchain) ~= length(completingclasses)
            line_error('LINE:unsupported:OpenClass', mfilename,'Edge-based chain definition not yet supported for open queueing networks.');
            %else
            % we use nan sum to disregard response at stations where
            % the class is not defined
            %    CNchain(c) = sumfinite(alpha(refstatchain(c),inchain).*CNclass(inchain));
        end
        CNchain(c) = sumfinite(alpha(refstatchain(c),inchain).*CNclass(inchain));
    else
        CNchain(c) = nJobsChain/XNchain(c);
    end
end
self.result.XN = XNchain;
self.result.CN = CNchain;
end
