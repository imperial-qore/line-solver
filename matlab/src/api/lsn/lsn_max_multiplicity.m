%{ @file lsn_max_multiplicity.m
 %  @brief Computes the maximum multiplicity of nodes in a Layered Software Network
 %
 %  @author LINE Development Team
%}

%{
 % @brief Computes maximum multiplicity (concurrency level) for LSN nodes
 %
 % @details
 % Computes the maximum multiplicity (throughput capacity) for
 % each node in a Layered Software Network (LSN). Uses Kahn's algorithm for
 % topological sorting to propagate constraints through the network.
 %
 % @par Syntax:
 % @code
 % outflow = lsn_max_multiplicity(lsn)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>lsn<td>Layered Software Network structure
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>outflow<td>Maximum multiplicity (throughput capacity) for each node
 % </table>
 %
 % Replication (BUG-111): what flows is threads totalled over the replicas (a
 % reference task seeds mult*r, an open-arrival entry one thread per task
 % replica, an element passes on min(inflow, mult*r)), while the value returned
 % is what one replica holds, min(inflow, mult), the divisor of the hosts'
 % utilisation (lsn_host_reach_mult). A host replica receives only the
 % r(task)/r(host) task replicas it runs, each holding at most its own reach.
%}
function outflow = lsn_max_multiplicity(lsn)
ag = lsn.dag > 0;
mult = lsn.mult;
type = lsn.type;
isref = lsn.isref;
n = size(ag, 1);

% Manual topological sort (Kahn's algorithm)
order = kahn(ag);

% replication of each element: a host's or task's own, an entry's or activity's task's
r = ones(n,1);
if isfield(lsn, 'repl') && ~isempty(lsn.repl)
    for i = 1:n
        owner = i;
        if (type(i) == LayeredNetworkElement.ENTRY || type(i) == LayeredNetworkElement.ACTIVITY) && ...
                isfield(lsn, 'parent') && i <= numel(lsn.parent) && lsn.parent(i) >= 1
            owner = lsn.parent(i);
        end
        if owner <= numel(lsn.repl) && isfinite(lsn.repl(owner))
            r(i) = max(1, round(lsn.repl(owner)));
        end
    end
end

% initially load ref task multiplicity
inflow = zeros(n,1);
for i = 1:n
    if type(i) == LayeredNetworkElement.TASK && isref(i)
        inflow(i) = mult(i) * r(i);
    % Also account for entries with open arrivals
    elseif type(i) == LayeredNetworkElement.ENTRY
        if isfield(lsn, 'arrival') && ~isempty(lsn.arrival) && ...
           iscell(lsn.arrival) && i <= length(lsn.arrival) && ...
           ~isempty(lsn.arrival{i})
            % Entry has open arrival - needs at least 1 thread of each replica of its task
            inflow(i) = r(i);
        end
    end
end
outflow = zeros(n,1);

if length(mult) < n
    mult(end+1:n) = Inf;
end

hassetup = zeros(n,1);
if isfield(lsn, 'hassetup') && ~isempty(lsn.hassetup)
    hassetup(1:length(lsn.hassetup)) = lsn.hassetup(:);
end

for k = 1:n
    i = order(k);
    % outflow: what one replica holds; total: what all replicas pass on
    if hassetup(i) && inflow(i) > 0
        % see _kb/03-api-layer.md (fj/ and lsn/ additions) for rationale
        outflow(i) = mult(i);
        total = mult(i) * r(i);
    else
        outflow(i) = min(inflow(i), mult(i));
        total = min(inflow(i), mult(i) * r(i));
    end
    for j = [1:i-1,i+1:n]
        if ag(i,j)
            if type(j) == LayeredNetworkElement.HOST && type(i) == LayeredNetworkElement.TASK
                % a host replica runs r(task)/r(host) replicas of the task
                inflow(j) = inflow(j) + min(total, outflow(i) * max(1, floor(r(i) / r(j))));
            else
                inflow(j) = inflow(j) + total;
            end
        end
    end
end
%inflow(type > LayeredNetworkElement.TASK )=0;
for i = 1:n
    if type(i) == LayeredNetworkElement.TASK && mult(i)==Inf && ~isref(i)
        outflow(i) = Inf;
    end
end
end
