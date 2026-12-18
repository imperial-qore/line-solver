function why = sn_matching_refusal(sn)
% WHY = SN_MATCHING_REFUSAL(SN)
%
% Empty when a model with a Matching node (SchedStrategy.FCFM) fits the exact
% product-form route of SOLVER_NC_MATCHING_ANALYZER, otherwise the reason it
% does not. The route needs:
%   - open classes only, with Poisson (Exp) arrivals from the Source;
%   - a single station besides the Source, the Matching node;
%   - every class that visits the node leaving it to the Sink, without
%     class switching;
%   - no patience (reneging) at the node: that model is not product form and
%     is solved by SolverCTMC;
%   - every visiting class compatible with at least one class.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
why = '';
[ismatch, qist] = sn_is_matching_model(sn);
if ~ismatch
    why = 'The model has no Matching node.';
    return
end
if ~all(isinf(sn.njobs))
    why = 'A Matching node accepts open classes only.';
    return
end
srcist = find(sn.nodetype(sn.stationToNode) == NodeType.Source);
others = setdiff(1:sn.nstations, [srcist(:)', qist]);
if ~isempty(others) || nnz(sn.sched == SchedStrategy.FCFM) > 1
    why = ['SolverNC solves a Matching node in isolation (Source -> Matching -> Sink); ' ...
        'other stations in the same model are not supported. Use SolverCTMC.'];
    return
end
if sn.nchains ~= sn.nclasses
    why = 'SolverNC does not support class switching around a Matching node.';
    return
end
K = sn.nclasses;
lam = sn.rates(srcist, :);
lam(~isfinite(lam)) = 0;
for r = 1:K
    if lam(r) > 0 && sn.procid(srcist, r) ~= ProcessType.EXP
        why = sprintf(['The Matching node product form needs Poisson arrivals; class %s has a ' ...
            'non-exponential arrival process. Use SolverCTMC.'], sn.classnames{r});
        return
    end
end
% sn.rt is indexed by stateful node; an exit to the Sink folds back onto the Source
P = sn.rt;
qsf = sn.stationToStateful(qist);
ssf = sn.stationToStateful(srcist);
for r = 1:K
    if lam(r) <= 0
        continue
    end
    row = P((qsf-1)*K + r, :);
    if abs(row((ssf-1)*K + r) - 1) > 1e-12
        why = sprintf('Class %s does not leave the Matching node to the Sink; SolverNC requires Source -> Matching -> Sink routing.', sn.classnames{r});
        return
    end
    srow = P((ssf-1)*K + r, :);
    if abs(srow((qsf-1)*K + r) - 1) > 1e-12
        why = sprintf('Class %s is not routed from the Source to the Matching node with probability 1.', sn.classnames{r});
        return
    end
end
if isfield(sn, 'impatienceClass') && any(sn.impatienceClass(qist, :) ~= 0)
    why = 'Patience at a Matching node breaks the product form; use SolverCTMC (with setCap).';
    return
end
ind = sn.stationToNode(qist);
G = sn.nodeparam{ind}.compatibility;
for r = 1:K
    if lam(r) > 0 && ~any(G(r, :))
        why = sprintf('Class %s has no compatible class at the Matching node, so its jobs are never matched.', sn.classnames{r});
        return
    end
end
end
