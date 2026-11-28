function rg = spn_reachgraph(sn, init, maxstates)
% RG = SPN_REACHGRAPH(SN)
% RG = SPN_REACHGRAPH(SN, INIT)
% RG = SPN_REACHGRAPH(SN, INIT, MAXSTATES)
% Untimed reachability graph of a generalised stochastic Petri net, over the
% markings of the place levels.
%
% The graph is built breadth-first from m0 under the GSPN firing rules of
% LINE's simulator: an event is enabled when every input level holds its pre
% multiplicity and no inhibitor threshold is reached; when an IMMEDIATE event
% is enabled only the enabled immediate events of the highest firingprio may
% fire (the marking is VANISHING), otherwise every enabled TIMED event may.
% Firing e from m gives m - Pre(:,e) + Post(:,e). Vanishing markings are kept
% as states of the graph, and TANGIBLE marks the others. Firing weights and
% rates do not change which markings are reachable and are not used.
%
% Markings are numbered in discovery order: successors are generated in event
% order, events being the (transition, mode) pairs in node order, so the
% numbering is the same in every codebase.
%
% TERMINATION. STATUS is
%   'complete'   every reachable marking was found;
%   'unbounded'  a new marking strictly covers one of its BFS ancestors and
%                the net is MONOTONE (no inhibitor arc, and no immediate
%                precedence or priority to restrict which enabled event
%                fires), so the covering sequence can be repeated forever:
%                the levels where it grows (UNBOUNDEDLEVELS) are unbounded
%                and the search stops there;
%   'cap'        MAXSTATES markings were stored and another was found.
% For a non-monotone net covering proves nothing, so only the cap stops an
% infinite search; SPN_STRUCTPROPS's structural boundedness is a sufficient
% condition that holds for the GSPN as well.
%
% A queueing place (scheduling other than INF) is refused: its embedded
% server is state that the marking does not carry.
%
% -- Input
% SN        : a NetworkStruct of a closed model holding Places and Transitions
% INIT      : initial tokens per place level, as in SPN_SIPHONS
% MAXSTATES : maximum number of stored markings (default 100000)
% -- Output
% RG : struct with fields places, transitions, modes (the level and event
%      tables), M (one marking per row), E (one edge per row: from, to, event
%      index), tangible (per marking), status, unboundedlevels (per level) and
%      m0
%
% -- Reference
% T. Murata, "Petri nets: properties, analysis and applications", Proc. IEEE
% 77(4) (1989) 541-580, Sec. V-A.
% B.R. Haverkort, "Performance of Computer Communication Systems: A
% Model-Based Approach", Wiley, 1998, Ch. 14.
%
% See also SPN_REACHPROPS, SPN_PROPERTIES.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2, init = []; end
if nargin < 3 || isempty(maxstates), maxstates = 100000; end
net = spn_net(sn, mfilename);
for pp = 1:numel(net.places)
    ist = sn.nodeToStation(net.places(pp));
    if ist >= 1 && sn.sched(ist) ~= SchedStrategy.INF
        line_error('LINE:unsupported:QueueingPlace', mfilename, sprintf(['place %s is a ' ...
            'QUEUEING place (scheduling %s): its embedded service is state that the ' ...
            'marking does not carry'], sn.nodenames{net.places(pp)}, ...
            SchedStrategy.toText(sn.sched(ist))));
    end
end
m0 = spn_initmarking(sn, net, init, mfilename);
monotone = isempty(net.ignored);
n = net.n;

M = zeros(min(maxstates, 1024), n);
parent = zeros(min(maxstates, 1024), 1);
Ed = zeros(0, 3);
key = containers.Map('KeyType', 'char', 'ValueType', 'double');
M(1, :) = m0; parent(1) = 0; key(sprintf('%d,', m0)) = 1;
ns = 1;
status = 'complete';
unb = false(1, n);
head = 1;
while head <= ns && strcmp(status, 'complete')
    m = M(head, :);
    f = find(spn_fireable(net, m));
    for e = f
        mp = m - net.Pre(:, e)' + net.Post(:, e)';
        k = sprintf('%d,', mp);
        if isKey(key, k)
            Ed(end+1, :) = [head, key(k), e]; %#ok<AGROW>
            continue
        end
        if ns >= maxstates
            status = 'cap';
            break
        end
        ns = ns + 1;
        if ns > size(M, 1)
            M = [M; zeros(size(M, 1), n)]; %#ok<AGROW>
            parent = [parent; zeros(numel(parent), 1)]; %#ok<AGROW>
        end
        M(ns, :) = mp; parent(ns) = head; key(k) = ns;
        Ed(end+1, :) = [head, ns, e]; %#ok<AGROW>
        if monotone
            a = head;
            while a > 0
                if all(M(a, :) <= mp) && any(M(a, :) < mp)
                    unb = mp > M(a, :);
                    status = 'unbounded';
                    break
                end
                a = parent(a);
            end
            if ~strcmp(status, 'complete'), break; end
        end
    end
    head = head + 1;
end
M = M(1:ns, :);
tangible = true(ns, 1);
for i = 1:ns
    tangible(i) = ~any(spn_fireable(net, M(i, :)) & net.immediate);
end
rg = struct('places', net.places, 'transitions', net.transitions, 'modes', net.modes, ...
    'M', M, 'E', Ed, 'tangible', tangible, 'status', status, ...
    'unboundedlevels', unb, 'm0', m0);
end
