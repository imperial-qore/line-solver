function rp = spn_reachprops(sn, init, maxstates)
% RP = SPN_REACHPROPS(SN)
% RP = SPN_REACHPROPS(SN, INIT)
% RP = SPN_REACHPROPS(SN, INIT, MAXSTATES)
% Behavioural properties of a generalised stochastic Petri net, read off its
% reachability graph (SPN_REACHGRAPH, which honours inhibitor arcs, firing
% priorities and the precedence of immediate events).
%
% Verdicts are tri-state, 1 (holds), 0 (fails) or -1 (undetermined, when the
% graph is not complete):
%   bounded       every level has a finite bound; BOUND gives it per level
%                 (Inf on a level proven unbounded, NaN where undetermined)
%   deadlockfree  no reachable marking enables no event; DEADLOCKS lists the
%                 dead markings found (indices into graph.M), DEADMARKINGS
%                 the markings themselves
%   live          per event, L4-live: from every reachable marking the event
%                 can fire again, i.e. it labels an edge inside every bottom
%                 strongly connected component of the graph
%   dead          per event, L0-live failure: it never fires from m0
%   reversible    m0 is reachable from every reachable marking: the graph has
%                 a single bottom strongly connected component, holding m0
% A truncated graph still settles some verdicts: a dead marking found makes
% deadlockfree and every live entry 0, and reversible 0 unless it is m0; an
% event seen firing is not dead.
%
% -- Input
% SN        : a NetworkStruct of a closed model holding Places and Transitions
% INIT      : initial tokens per place level, as in SPN_SIPHONS
% MAXSTATES : maximum number of stored markings (default 100000)
% -- Output
% RP : struct with fields status, nstates, bounded, bound, deadlockfree,
%      deadlocks, deadmarkings, live, dead, reversible, nbscc and graph (the
%      SPN_REACHGRAPH result)
%
% -- Reference
% T. Murata, "Petri nets: properties, analysis and applications", Proc. IEEE
% 77(4) (1989) 541-580, Secs. IV and V-A.
%
% See also SPN_REACHGRAPH, SPN_PROPERTIES.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2, init = []; end
if nargin < 3, maxstates = []; end
g = spn_reachgraph(sn, init, maxstates);
net = spn_net(sn, mfilename);
ns = size(g.M, 1);
E = net.E;
n = net.n;
dl = false(ns, 1);
for i = 1:ns
    dl(i) = ~any(spn_fireable(net, g.M(i, :)));
end
deadlocks = find(dl)';
fired = false(1, E);
fired(unique(g.E(:, 3))) = true;
complete = strcmp(g.status, 'complete');

if complete
    bounded = 1;
    bound = max(g.M, [], 1);
    deadlockfree = double(isempty(deadlocks));
    % bottom strongly connected components
    comp = i_scc(ns, g.E);
    nc = max(comp);
    bottom = true(1, nc);
    for r = 1:size(g.E, 1)
        if comp(g.E(r, 1)) ~= comp(g.E(r, 2))
            bottom(comp(g.E(r, 1))) = false;
        end
    end
    bs = find(bottom);
    live = ones(1, E);
    for b = bs
        inb = comp(g.E(:, 1)) == b;
        lab = false(1, E);
        lab(unique(g.E(inb, 3))) = true;
        live(~lab) = 0;
    end
    dead = double(~fired);
    reversible = double(numel(bs) == 1 && comp(1) == bs(1));
    nbscc = numel(bs);
else
    if strcmp(g.status, 'unbounded'), bounded = 0; else, bounded = -1; end
    bound = NaN(1, n);
    bound(g.unboundedlevels) = Inf;
    if isempty(deadlocks)
        deadlockfree = -1;
        live = -ones(1, E);
        reversible = -1;
    else
        deadlockfree = 0;
        live = zeros(1, E);
        if any(deadlocks ~= 1), reversible = 0; else, reversible = -1; end
    end
    dead = -ones(1, E);
    dead(fired) = 0;
    nbscc = -1;
end
rp = struct('status', g.status, 'nstates', ns, 'bounded', bounded, 'bound', bound, ...
    'deadlockfree', deadlockfree, 'deadlocks', deadlocks, ...
    'deadmarkings', g.M(deadlocks, :), 'live', live, 'dead', dead, ...
    'reversible', reversible, 'nbscc', nbscc, 'graph', g);
end

% -------------------------------------------------------------------------
function comp = i_scc(ns, Ed)
% Strongly connected component label per state (MATLAB's digraph conncomp).
if isempty(Ed)
    comp = 1:ns;
    return
end
G = digraph(Ed(:, 1), Ed(:, 2), [], ns);
comp = conncomp(G, 'Type', 'strong');
end
