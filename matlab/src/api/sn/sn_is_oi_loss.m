%{ @file sn_is_oi_loss.m
 %  @brief Checks if the network is a single order-independent loss queue
 %
 %  @author LINE Development Team
%}

function [bool, qist] = sn_is_oi_loss(sn)
% [BOOL, QIST] = SN_IS_OI_LOSS(SN)
% True for an open Source -> Queue -> Sink system (any number of classes, each
% visiting the queue once) whose queue is an order-independent station
% (SchedStrategy.OI, or PAS with an all-zero swap graph, with a service-rate
% function) holding a finite total capacity or a finite per-class capacity for
% some open class, with arrivals beyond it lost (DropStrategy.DROP, or the
% WAITQ default of a class-cap-only station, which a Source-fed queue cannot
% honour and every state-space solver drops). This is the regime of
% QSYS_OI_LOSS (Berezner, Krzesinski 1996): the loss queue is exact only in
% isolation, since truncation destroys quasi-reversibility. QIST is the queue's
% station index (0 when BOOL is false).
bool = false;
qist = 0;
if sn.nclosedjobs ~= 0 || any(isfinite(sn.njobs)) || numel(sn.nodetype) ~= 3
    return
end
if ~all(sort(sn.nodetype(:))' == sort([NodeType.Source,NodeType.Queue,NodeType.Sink]))
    return
end
q = sn.nodeToStation(sn.nodetype == NodeType.Queue);
src = sn.nodeToStation(sn.nodetype == NodeType.Source);
if sn.sched(q) ~= SchedStrategy.OI && sn.sched(q) ~= SchedStrategy.PAS
    return
end
ind = sn.stationToNode(q);
if ind < 1 || ind > numel(sn.nodeparam) || ~isstruct(sn.nodeparam{ind}) ...
        || ~isfield(sn.nodeparam{ind}, 'swapGraph') || ~isfield(sn.nodeparam{ind}, 'svcRateFun') ...
        || isempty(sn.nodeparam{ind}.svcRateFun)
    return
end
sg = sn.nodeparam{ind}.swapGraph;
if isempty(sg) || any(sg(:) ~= 0)
    return
end
if ~(isfinite(sn.cap(q)) || any(isfinite(sn.classcap(q, :))))
    return
end
if ~isempty(sn.lldscaling) || ~isempty(sn.cdscaling) || ~isempty(sn.jdscaling)
    return
end
for r = 1:sn.nclasses
    if ~(sn.rates(src, r) > 0)
        continue
    end
    if ~isempty(sn.droprule) && ~any(sn.droprule(q, r) == [DropStrategy.DROP, DropStrategy.WAITQ])
        return
    end
    c = find(sn.chains(:, r));
    vis = sn.visits{c};
    vs = vis(sn.stationToStateful(src), r);
    vq = vis(sn.stationToStateful(q), r);
    if ~(vs > 0) || abs(vq / vs - 1) > 1e-9
        return      % feedback or bypass: not a single-visit loss queue
    end
end
bool = true;
qist = q;
end
