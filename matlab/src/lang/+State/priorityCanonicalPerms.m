function mi = priorityCanonicalPerms(sn, n, S)
% MI = PRIORITYCANONICALPERMS(SN, N, S)
%
% @brief Job-position rows of an LCFSPRIO station in the multiset_perms layout of fromMarginal
% @param sn Network structure, read for classprio
% @param n 1xR per-class jobs at the station
% @param S number of servers
% @return mi One row per (in-service mix, canonical buffer): waiting jobs first, the min(S,sum(n)) jobs in service last
%
% A non-preemptive server may hold any class mix, so every split of n into
% min(S,sum(n)) jobs in service is crossed with the canonical buffers of the
% rest (State.priorityCanonicalBuffers). The in-service columns list each class
% once per job in ascending class order, as only their per-class counts are
% read.
n = n(:)';
R = numel(n);
tot = sum(n);
ns = min(S, tot);
splits = sub_splits(n, ns);
mi = zeros(0, tot);
for k = 1:size(splits,1)
    s = splits(k,:);
    srv = [];
    for r = 1:R
        srv = [srv, r*ones(1,s(r))]; %#ok<AGROW>
    end
    bufs = State.priorityCanonicalBuffers(sn, n - s);
    mi = [mi; bufs, repmat(srv, size(bufs,1), 1)]; %#ok<AGROW>
end
end

function out = sub_splits(n, left)
% every s with 0 <= s <= n and sum(s) = left
R = numel(n);
if R == 1
    if left <= n(1), out = left; else, out = zeros(0,1); end
    return
end
out = zeros(0, R);
for v = 0:min(n(1), left)
    rest = sub_splits(n(2:end), left - v);
    out = [out; v*ones(size(rest,1),1), rest]; %#ok<AGROW>
end
end
