function bufs = priorityCanonicalBuffers(sn, b)
% BUFS = PRIORITYCANONICALBUFFERS(SN, B)
%
% @brief Waiting-buffer contents of an LCFSPRIO station in the priority-canonical layout
% @param sn Network structure, read for classprio
% @param b 1xR per-class waiting counts
% @return bufs One row per canonical buffer (class ids, length sum(b)); zeros(1,0) when b is empty
%
% An LCFSPRIO server takes the most recent arrival of the most urgent level
% present (lowest classprio), so the order ACROSS levels is never read. The
% buffer is grouped by level, the least urgent level leftmost and the most
% urgent one at the head (rightmost, the end afterEventStation serves from),
% and only the order WITHIN a level is enumerated. afterEventStation keeps the
% layout by inserting an arrival at the tail of its own level. Enumerating the
% cross-level sequence as well priced a two-class queue at cutoff 25 at about
% 1e14 states against 1301 here. HOL and FCFSPRIO keep the full arrival-order
% sequence (owner decision 2026-10-16).
b = b(:)';
if sum(b) == 0
    bufs = zeros(1,0);
    return
end
present = find(b > 0);
levels = sort(unique(sn.classprio(present)), 'descend'); % least urgent leftmost
bufs = zeros(1,0);
for lev = levels(:)'
    vi = [];
    for r = present
        if sn.classprio(r) == lev
            vi = [vi, r*ones(1,b(r))]; %#ok<AGROW>
        end
    end
    perms = multiset_perms(vi);
    nb = size(bufs,1); np = size(perms,1);
    bufs = [repelem(bufs, np, 1), repmat(perms, nb, 1)];
end
end
