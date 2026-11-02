function [res, hitprob, missprob, it, sn, cacheinfo] = da_cacheqn(sn, missfun, netfun, options)
% [RES,HITPROB,MISSPROB,IT,SN,CACHEINFO] = DA_CACHEQN(SN, MISSFUN, NETFUN, OPTIONS)
%
% Shared decomposition-aggregation driver for integrated cache-queueing
% models. Alternates between (i) the solution of each cache in isolation,
% given the current per-class arrival rates, and (ii) the solution of the
% surrounding queueing network with the caches replaced by class switches
% routing according to the hit/miss probabilities, until the cache arrival
% rates reach a fixed point (driven by da_fpi with the 1-norm).
%
% SN:      NetworkStruct; mutated in place (cache nodes relabeled as
%          ClassSwitch, routing and visits refreshed) and returned.
% MISSFUN: MISSRATE = MISSFUN(GAMMA, M, LAMBDA_CACHE, CH) solves the
%          isolated cache and returns the per-class miss rates
%          (1 x nclasses); CH is the cache node parameter struct
%          (sn.nodeparam), e.g. to select the algorithm by replacement
%          strategy.
% NETFUN:  RES = NETFUN(SN) solves the surrounding queueing network; the
%          returned struct must include the field XN (1 x nclasses system
%          throughputs); all other fields are passed through to the caller.
% OPTIONS: solver options struct (iter_max, iter_tol).
%
% Returns the last NETFUN result RES, the per-cache hit/miss probabilities
% (length(caches) x nclasses, rows ordered as find(sn.nodetype==Cache)),
% the iteration count IT, the mutated SN, and CACHEINFO with the converged
% isolated-cache inputs per cache (fields node, gamma, m, lambda_cache,
% Rcost, strat) for per-item occupancy reporting.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

I = sn.nnodes;
K = sn.nclasses;

statefulNodes = find(sn.isstateful)';
statefulNodesClasses = [];
for ind = statefulNodes
    statefulNodesClasses(end+1:end+K) = ((ind-1)*K+1):(ind*K);
end
caches = find(sn.nodetype == NodeType.Cache);
ncaches = length(caches);

% each cache is isolated against the read stream of the surrounding network, so a cache fed by another
% cache's hit or miss stream (setMissCache) would be solved against the wrong arrivals
for ind = caches(:)'
    outs = [sn.nodeparam{ind}.hitclass(:); sn.nodeparam{ind}.missclass(:)];
    outs = unique(outs(outs > 0))';
    for jnd = setdiff(caches(:)', ind)
        if any(any(sn.rtnodes((ind-1)*K + outs, ((jnd-1)*K+1):(jnd*K)) > 0))
            line_error('LINE:unsupported:Cache', mfilename, sprintf(['The cache fixed point does not support a cache network ' ...
                'in which cache %s feeds cache %s; use CTMC, SSA or LDES.'], sn.nodenames{ind}, sn.nodenames{jnd}));
        end
    end
end

hitprob = zeros(ncaches, K);
missprob = zeros(ncaches, K);
res = struct();

cacheinfo = struct();
cacheinfo.node = caches;
cacheinfo.gamma = cell(1, ncaches);
cacheinfo.m = cell(1, ncaches);
cacheinfo.lambda_cache = cell(1, ncaches);
cacheinfo.Rcost = cell(1, ncaches);
cacheinfo.strat = cell(1, ncaches);
cacheinfo.itemsize = cell(1, ncaches);
cacheinfo.costcap = cell(1, ncaches);

% initialization sweep: seed the cache arrival rates and relabel the caches as
% class switches. The seed is a CONSTANT, as in the C++ da_cacheqn. It used to
% be rand(), drawn from the global stream: the iteration stops at iter_tol, so
% where it stops depends on where it started, and every result then depended on
% the RNG history of the session (BUG-102: one model's hit ratio read 0.381824
% or 0.382729 according to which solves had run before it).
lambda0 = zeros(1, K);
for cIdx = 1:ncaches
    ch = sn.nodeparam{caches(cIdx)};
    inputClass = find(ch.hitclass);
    lambda0(inputClass) = 0.5;
    sn.nodetype(caches(cIdx)) = NodeType.ClassSwitch;
end

fpopts = options;
fpopts.config.da_norm = @(d) norm(d, 1);
[~, it] = da_fpi(@da_sweep, lambda0, fpopts);

    function [xnew, xref] = da_sweep(x, itnum) %#ok<INUSD>
        lambda = x;
        for cIdx = 1:ncaches
            ind = caches(cIdx);
            ch = sn.nodeparam{ind};
            hitClass = ch.hitclass;
            missClass = ch.missclass;
            inputClass = find(hitClass);

            % solution of isolated cache
            [gamma, lambda_cache, Rcost, parent] = da_cache_isolate(ch, lambda);
            cacheinfo.gamma{cIdx} = gamma;
            cacheinfo.m{cIdx} = ch.itemcap;
            cacheinfo.lambda_cache{cIdx} = lambda_cache;
            cacheinfo.Rcost{cIdx} = Rcost;
            cacheinfo.strat{cIdx} = ch.replacestrat;
            cacheinfo.itemsize{cIdx} = da_field(ch, 'itemsize');
            cacheinfo.costcap{cIdx} = da_field(ch, 'costcap');

            % the list tree rides on a local copy of ch, for missfuns checking the cost-cap promotion paths
            ch.parent = parent;
            ch.Rcost = Rcost; % for missfuns needing the access costs (LRU TTL)
            missrate = missfun(gamma, ch.itemcap, lambda_cache, ch);
            missrate = reshape(missrate, 1, []); % row, as legacy indexed assignment did
            missprob(cIdx,:) = missrate ./ lambda; % NaN if no arrivals
            hitprob(cIdx,:) = 1 - missprob(cIdx,:);
            hitprob(isnan(hitprob)) = 0;
            missprob(isnan(missprob)) = 0;

            % bring back the isolated model results into the queueing model
            for r = inputClass
                sn.rtnodes((ind-1)*K+r,:) = 0;
                for jnd = 1:I
                    if sn.connmatrix(ind, jnd)
                        sn.rtnodes((ind-1)*K+r, (jnd-1)*K+hitClass(r)) = hitprob(cIdx, r);
                        sn.rtnodes((ind-1)*K+r, (jnd-1)*K+missClass(r)) = missprob(cIdx, r);
                    end
                end
            end
            sn.rt = dtmc_stochcomp(sn.rtnodes, statefulNodesClasses);
        end
        [visits, nodevisits, sn] = sn_refresh_visits(sn, sn.chains, sn.rt, sn.rtnodes);
        sn.visits = visits;
        sn.nodevisits = nodevisits;

        % aggregation step: solve the surrounding queueing network
        res = netfun(sn);

        % update the cache arrival rates from the network solution
        nv = cellsum(nodevisits);
        for cIdx = 1:ncaches
            ind = caches(cIdx);
            inputClass = find(sn.nodeparam{ind}.hitclass);
            for r = inputClass
                c = find(sn.chains(:,r));
                inchain = find(sn.chains(c,:));
                if sn.refclass(c) > 0
                    lambda(r) = sum(res.XN(inchain)) * nv(ind,r) / nv(sn.stationToNode(sn.refstat(r)), sn.refclass(c));
                else
                    lambda(r) = sum(res.XN(inchain)) * nv(ind,r) / nv(sn.stationToNode(sn.refstat(r)), r);
                end
            end
        end
        xnew = lambda;
        xref = x;
    end
end

function v = da_field(ch, name)
% per-item sizes and per-list cost caps are optional fields of the cache nodeparam
v = [];
if isfield(ch, name)
    v = ch.(name)(:).';
end
end
