function [P, reason] = jmtCachePromotion(sn, ind)
% [P, REASON] = JMTCACHEPROMOTION(SN, IND)
%
% List-to-list promotion pmf on a hit for the Cache at node IND, as the JMT
% Cache section's matrix wants it, and the reason JMT cannot express that
% cache's list dynamics ('' when it can; P is then valid).
%
% ONE PREDICATE, TWO CALLERS: @JMTIO/saveCacheStrategy writes P and refuses on
% REASON, and jmtMethodRefusal asks for REASON alone, so SolverJMT.supports,
% supportsModelMethod and the run give one answer. Before this was shared,
% supports() returned true for a FIFO cache of capacity 2 that the writer then
% refused.
%
% LINE's access graph accost{r,k} is (h+1)x(h+1), row 1 the miss insertion and
% row l+1 the move of a hit in list l. JMT has ONE matrix for all classes and
% items, always inserts a miss into list 1 and cannot demote an item out of the
% cache, so a graph is exported only when it agrees across the reading classes
% and items and respects both. An absent graph is the linear chain l -> l+1, the
% last list keeping its item, for every policy (RR and FIFO swap the promoted
% item with a victim of the list above, JMT's removeItemMode 0). A zero row
% keeps the item where it is.
%
% FIFO AND SFIFO: JMT re-appends an item hit in the list it stays in, which is
% LRU order, not FIFO (FIFO on one list of capacity 2 reads LRU's hit ratio
% exactly). That move is a no-op only in a unit-capacity list, so a FIFO cache
% whose items can stay in a list of capacity above 1 is refused.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

reason = '';
nodeparam = sn.nodeparam{ind};
nodename = sn.nodenames{ind};
itemcap = nodeparam.itemcap;
h = length(itemcap);
nitems = nodeparam.nitems;
accost = nodeparam.accost;
readers = find(nodeparam.hitclass > 0 | nodeparam.missclass > 0);
P = zeros(h, h);

ref = [];
if ~isempty(accost)
    for r = readers(:)'
        for k = 1:nitems
            if r > size(accost,1) || k > size(accost,2) || isempty(accost{r,k})
                continue
            end
            M = full(accost{r,k});
            if isempty(ref)
                ref = M;
            elseif ~isequal(size(M), size(ref)) || any(abs(M(:) - ref(:)) > GlobalConstants.FineTol)
                reason = sprintf(['Cache "%s" has an access graph that differs across classes or items; ' ...
                    'the JMT Cache section takes one list-promotion matrix for all of them. Use SSA, LDES ' ...
                    'or CTMC.'], nodename);
                return
            end
        end
    end
end
if isempty(ref)
    for l = 1:h
        P(l, min(l+1, h)) = 1.0;
    end
else
    if ~isequal(size(ref), [h+1, h+1])
        reason = sprintf('Cache "%s" has a %dx%d access graph for %d lists; expected %dx%d.', ...
            nodename, size(ref,1), size(ref,2), h, h+1, h+1);
        return
    end
    ins = ref(1, 2:end);
    if ref(1,1) > 0 || abs(sum(ins) - 1) > GlobalConstants.FineTol || abs(ins(1) - 1) > GlobalConstants.FineTol
        reason = sprintf(['Cache "%s" inserts a missed item somewhere other than list 1; JMT always ' ...
            'inserts a miss into the first list. Use SSA, LDES or CTMC.'], nodename);
        return
    end
    for l = 1:h
        row = ref(l+1, :);
        if row(1) > 0
            reason = sprintf(['Cache "%s" demotes a hit in list %d out of the cache; the JMT Cache ' ...
                'section has no such move. Use SSA, LDES or CTMC.'], nodename, l);
            return
        end
        tot = sum(row(2:end));
        if tot <= 0
            P(l, l) = 1.0;
        else
            P(l, :) = row(2:end) / tot;
        end
    end
end

if nodeparam.replacestrat == ReplacementStrategy.FIFO || nodeparam.replacestrat == ReplacementStrategy.SFIFO
    stay = find(diag(P)' > 0 & itemcap(:)' > 1, 1);
    if ~isempty(stay)
        reason = sprintf(['Cache "%s" uses %s replacement, but JMT moves an item hit in list %d ' ...
            '(capacity %d) to the tail of that list, which is LRU order: the simulation would solve a ' ...
            'different policy. JMT is exact for FIFO only when every list an item can stay in has ' ...
            'capacity 1. Use SSA, LDES or CTMC.'], nodename, ReplacementStrategy.toText(nodeparam.replacestrat), ...
            stay, itemcap(stay));
    end
end
end
