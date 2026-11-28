function tinv = spn_tinvariants(sn)
% TINV = SPN_TINVARIANTS(SN)
% Minimal-support semi-positive T-invariants of a stochastic Petri net.
%
% A T-invariant is a non-negative integer right null vector of the incidence
% matrix, C x = 0: a firing sequence whose event counts are x returns the net
% to the marking it started from, whenever it can be fired. The
% minimal-support ones are computed with the Farkas algorithm of
% SPN_SINVARIANTS run on C' (one row per event), so they form the same kind of
% basis: every T-invariant is a non-negative rational combination of them.
%
% Events are the (transition, mode) pairs in node order, levels the (place,
% class) pairs of SPN_SINVARIANTS. The invariants are STRUCTURAL: inhibitor
% arcs, firing priorities and the precedence of immediate events over timed
% ones are ignored, and a T-invariant need not be realisable by a firing
% sequence from the initial marking.
%
% -- Input
% SN : a NetworkStruct of a closed model holding Places and Transitions
% -- Output
% TINV : struct with fields transitions and modes (node index and mode index
%        of each event) and X (one row per invariant, one column per event)
%
% -- Reference
% J. Martinez, M. Silva, "A simple and fast algorithm to obtain all invariants
% of a generalised Petri net", Application and Theory of Petri Nets, 1982.
% T. Murata, "Petri nets: properties, analysis and applications", Proc. IEEE
% 77(4) (1989) 541-580, Sec. VII.
%
% See also SPN_SINVARIANTS, SPN_STRUCTPROPS, SPN_PROPERTIES.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

net = spn_net(sn, mfilename);
X = spn_farkas(net.C');
tinv = struct('transitions', net.transitions, 'modes', net.modes, 'X', X);
end
