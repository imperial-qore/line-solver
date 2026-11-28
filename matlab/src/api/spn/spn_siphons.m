function sip = spn_siphons(sn, init)
% SIP = SPN_SIPHONS(SN)
% SIP = SPN_SIPHONS(SN, INIT)
% All minimal siphons of a stochastic Petri net, and Commoner's check that
% each one contains an initially marked trap.
%
% A siphon is a non-empty set S of place levels whose preset is in its
% postset, *S <= S*: every event that puts a token into S also takes one from
% S, so once S is empty it stays empty. A trap Q is the dual, Q* <= *Q, and
% once marked stays marked. A siphon that contains a marked trap can never be
% emptied.
%
% COMMONER'S PROPERTY (every minimal siphon contains a marked trap, hence
% every siphon does) is decided per minimal siphon S by marking the largest
% trap inside S. For the underlying ORDINARY net it implies deadlock freedom,
% for an ordinary asymmetric-choice net liveness, and for an ordinary
% extended-free-choice net it is equivalent to liveness (SPN_PROPERTIES
% reports these conclusions). The siphons are structural: inhibitor arcs,
% firing priorities and immediate precedence are ignored.
%
% The enumeration is a branch and bound over the levels forced in or out of
% the siphon, with the largest siphon inside the allowed levels as the bound;
% it is complete and duplicate-free. Each search node costs O(n^3 E) for n
% levels and E events, but the number of minimal siphons can be exponential
% in n and deciding whether a minimal siphon contains a given place is
% NP-complete, so the worst case is exponential.
%
% -- Input
% SN   : a NetworkStruct of a closed model holding Places and Transitions
% INIT : initial tokens per place level, place-major; omitted or [] reads the
%        marking declared on the Places, and failing that the reference
%        station populations, as SPN_SINVARIANTS does
% -- Output
% SIP : struct with fields places (node indices), S (one 0/1 row per minimal
%       siphon, one column per level, sorted by size then lexicographically),
%       trapped (true where the siphon contains a trap marked in m0),
%       commoner (all of trapped) and m0
%
% -- Reference
% T. Murata, "Petri nets: properties, analysis and applications", Proc. IEEE
% 77(4) (1989) 541-580, Sec. VI-B.
% R. Cordone, L. Ferrarini, L. Piroddi, "Enumeration algorithms for minimal
% siphons in Petri nets based on place constraints", IEEE Trans. Systems, Man,
% and Cybernetics A 35(6) (2005) 844-854.
%
% See also SPN_TRAPS, SPN_PROPERTIES.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2, init = []; end
net = spn_net(sn, mfilename);
m0 = spn_initmarking(sn, net, init, mfilename);
L = spn_minsiphons(net.Pre, net.Post);
ns = size(L, 1);
trapped = false(ns, 1);
for i = 1:ns
    Q = spn_maxsiphon(net.Post, net.Pre, L(i, :));
    trapped(i) = any(m0(Q) > 0);
end
sip = struct('places', net.places, 'S', double(L), 'trapped', trapped, ...
    'commoner', all(trapped), 'm0', m0);
end
