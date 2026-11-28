function [ok, reason] = lal_full_reachability(snapshot, limit)
% [OK, REASON] = LAL_FULL_REACHABILITY(SNAPSHOT, LIMIT)
%
% Check whether the initial joint state reaches the entire Cartesian state
% space of the finite agents (port of lal_certificate.full_reachability).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 2, limit = 10000; end
agents = snapshot.agents;
count = prod(arrayfun(@(a) numel(a.states), agents));
if count > limit
    ok = false;
    reason = sprintf('Full Cartesian reachability exceeds the %d-state certificate limit.', limit);
    return
end
K = lal_event_kernel(snapshot);
initial = zeros(1, numel(agents));
for k = 1:numel(agents)
    initial(k) = find(strcmp(agents(k).states, agents(k).initial), 1);
end
seen = initial;
keys = {sprintf('%d,', initial)};
head = 1;
while head <= size(seen, 1)
    [T, ~, R] = K.outgoing(seen(head, :), []);
    for m = 1:size(T, 1)
        if R(m) > 0
            key = sprintf('%d,', T(m, :));
            if ~any(strcmp(keys, key))
                keys{end+1} = key; %#ok<AGROW>
                seen(end+1, :) = T(m, :); %#ok<AGROW>
            end
        end
    end
    head = head + 1;
end
if size(seen, 1) ~= count
    ok = false;
    reason = sprintf(['Only %d of %d Cartesian states are reachable; ' ...
        'global irreducibility was not established.'], size(seen, 1), count);
    return
end
ok = true;
reason = '';
end
