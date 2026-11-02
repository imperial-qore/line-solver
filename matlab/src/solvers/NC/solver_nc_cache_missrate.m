function [missRate, pij, method, pijlist, sigma, costcap] = solver_nc_cache_missrate(gamma, parent, m, n, lambda, ch, options)
% [MISSRATE, PIJ, METHOD, PIJLIST, SIGMA, COSTCAP] = SOLVER_NC_CACHE_MISSRATE(GAMMA, PARENT, M, N, LAMBDA, CH, OPTIONS)
%
% Miss rates of one isolated cache under OPTIONS.method, honouring the item
% sizes and cost caps in CH: exact recursion, size-tilted SPM, importance
% sampling, or the size-free SPM. Shared by the isolated analyzer and the
% cache-in-network fixed point, so both read item sizes the same way. PARENT
% is the list tree of cache_gamma_lp; the promotion-path check is skipped when
% it is empty. PIJLIST is the genuine per-list occupancy, set on the exact
% branch only.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

h = length(m);
u = size(lambda, 1);
% per-item storage costs and per-list cost caps (ton21cache Sec. IX)
sigma = []; costcap = [];
if isfield(ch,'itemsize'), sigma = ch.itemsize(:).'; end
if isfield(ch,'costcap'), costcap = ch.costcap(:).'; end
if ~isempty(costcap)
    if isempty(sigma)
        line_error('LINE:input:Model', mfilename,'Storage cost caps require per-item sizes; call Cache.setItemSizes first.');
    end
    if numel(sigma)~=n
        line_error('LINE:input:Model', mfilename,'The item size vector must have one entry per item.');
    end
    if numel(costcap)~=h
        line_error('LINE:input:Model', mfilename,'The cost cap vector must have one entry per cache list.');
    end
    viol = [];
    if ~isempty(parent)
        viol = cache_cost_pathcheck(gamma, sigma, costcap, parent);
    end
    if ~isempty(viol)
        line_warning(mfilename, 'Storage cost caps block the promotion path of item %d into list %d at list %d (and %d further pairs). The exact recursion normalizes over all size-feasible states, which is then a strict superset of the states the cache can reach; cross-check with SolverLDES.', viol(1,1), viol(1,2), viol(1,3), size(viol,1)-1);
    end
end
% sizes without caps place no constraint on the state space, but still feed
% the mean per-list storage cost reported below
% per-list hit probabilities are genuine only on the exact branch; see
% _kb/09-ldes-and-cache.md on cache-analyzer per-list/per-item reporting
pijlist = []; % genuine per-list occupancy (n x h), set in the exact branch
cacheMethod = options.method;
% 'rayint' is an alias of 'spm': on a cache both name the SPM saddle point, and
% the method name stays live for solver_nc_retrieval_analyzer's delayed-hit expansion.
if any(strcmp(cacheMethod,{'rayint','spm'}))
    cacheMethod = 'default';
end
% The SPM family serves its size-tilted form (cache_spm_size) once the items
% carry storage costs. The saddle escapes to infinity at sum(m) = n, so the
% size-free saddle point takes over there rather than the exact recursion,
% which would refuse every replacement policy outside RR/FIFO.
useSpmSize = strcmp(cacheMethod,'default') && ~isempty(sigma) && sum(m) < n;
if ~isempty(costcap) && ~useSpmSize && ~any(strcmp(cacheMethod,{'exact','sampling'}))
    % The size-free SPM, FPI and mean-field methods have no cost-capped
    % counterpart: the k - sigma_i 1_j argument couples item sizes into the
    % recursion graph, which only cache_spm_size and the exact path carry.
    if n*prod(m+1)*prod(costcap+1) <= 1e6
        cacheMethod = 'exact';
    else
        cacheMethod = 'sampling';
    end
    line_warning(mfilename,'Method ''%s'' does not support storage cost caps; using ''%s'' instead.', options.method, cacheMethod);
end
switch cacheMethod
    case 'exact'
        % cache_prob_erec is exact only for the exchangeable (RR/FIFO/RANDOM)
        % family; see _kb/09-ldes-and-cache.md on cache-analyzer reporting
        switch ch.replacestrat
            case {ReplacementStrategy.RR, ReplacementStrategy.FIFO}
                % supported
            otherwise
                line_error('LINE:unsupported:Cache', mfilename,'NC does not support exact solution of the specified cache replacement policy; use the default (approximate) method or SolverCTMC.');
        end
        line_debug('Using exact method, calling cache_prob_erec');
        [pij] = cache_prob_erec(gamma, m, sigma, costcap);
        missRate = zeros(1,u);
        for v=1:u
            missRate(v) = lambda(v,:,1)*pij(:,1);
        end
        pijlist = pij(:, 2:end);
        method='exact';
    case 'sampling'
        line_debug('Using sampling method, calling cache_miss_is');
        [~,missRate,~,~,lE] = cache_miss_is(gamma, m, lambda, options.samples, sigma, costcap);
        pij = cache_prob_is(gamma, m, options.samples, sigma, costcap);
        method='sampling';
    otherwise
        if useSpmSize
            % Size-tilted SPM: a 2h Newton solve whose cost does not grow with
            % the (m,k) lattice the exact recursion walks. O(1/n), so it wants
            % room between the occupancies and n.
            line_debug('Using size-tilted SPM expansion, calling cache_spm_size');
            raycap = costcap;
            if isempty(raycap)
                % Sizes but no caps: cap each list at the dearest load it can
                % hold, which is exactly slack, so the cost coordinate leaves
                % the saddle and the expansion degenerates to the size-free one.
                srt = sort(sigma,'descend');
                raycap = zeros(1,h);
                for j=1:h
                    raycap(j) = sum(srt(1:m(j)));
                end
            end
            [~,lE,rayout] = cache_spm_size(gamma, m, sigma, raycap);
            pij = rayout.pij;
            missRate = zeros(1,u);
            for v=1:u
                missRate(v) = lambda(v,:,1)*pij(:,1);
            end
            method='spm.size';
        else
            line_debug('Default method: using SPM approximation method\n');
            line_debug('Using SPM approximation method, calling cache_miss_spm');
            [~,missRate,~,~,lE] = cache_miss_spm(gamma, m, lambda);
            pij = cache_prob_spm(gamma, m, lE);
            method='spm';
        end
end
end
