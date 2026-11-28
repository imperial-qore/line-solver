function trp = spn_traps(sn, init)
% TRP = SPN_TRAPS(SN)
% TRP = SPN_TRAPS(SN, INIT)
% All minimal traps of a stochastic Petri net, and which of them m0 marks.
%
% A trap is a non-empty set Q of place levels whose postset is in its
% preset, Q* <= *Q: every event that takes a token from Q also puts one back,
% so a marked trap stays marked under every firing. The minimal traps are the
% minimal siphons of the reversed net and are enumerated by the branch and
% bound of SPN_SIPHONS, with the same exponential worst case. Inhibitor arcs,
% firing priorities and immediate precedence are ignored.
%
% -- Input
% SN   : a NetworkStruct of a closed model holding Places and Transitions
% INIT : initial tokens per place level, as in SPN_SIPHONS
% -- Output
% TRP : struct with fields places (node indices), Q (one 0/1 row per minimal
%       trap, one column per level, sorted by size then lexicographically),
%       marked (true where m0 puts a token in the trap) and m0
%
% -- Reference
% T. Murata, "Petri nets: properties, analysis and applications", Proc. IEEE
% 77(4) (1989) 541-580, Sec. VI-B.
%
% See also SPN_SIPHONS, SPN_PROPERTIES.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2, init = []; end
net = spn_net(sn, mfilename);
m0 = spn_initmarking(sn, net, init, mfilename);
L = spn_minsiphons(net.Post, net.Pre);
marked = false(size(L, 1), 1);
for i = 1:size(L, 1)
    marked(i) = any(m0(L(i, :)) > 0);
end
trp = struct('places', net.places, 'Q', double(L), 'marked', marked, 'm0', m0);
end
