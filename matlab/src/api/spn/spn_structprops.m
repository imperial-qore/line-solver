function sp = spn_structprops(sn)
% SP = SPN_STRUCTPROPS(SN)
% Structural properties of a stochastic Petri net decided from its incidence
% matrix C = Post - Pre by linear programming, and its net-class membership.
%
% Each LP property is decided per coordinate: the set of levels (or events)
% that some vector of the cone can make positive is computed with ONE linear
% program, max sum(t) s.t. 0 <= t <= 1, t <= z, z >= 0 in the cone, whose
% optimum is unique with t = 1 exactly on the coordinates some cone vector
% covers. The property holds when every coordinate is covered (a sum of the
% covering vectors is then strictly positive):
%   bounded       y > 0, y' C <= 0   structurally bounded: bounded for EVERY
%                                    initial marking (boundedlevels: y(p) > 0)
%   conservative  y > 0, y' C  = 0   a positive weighted token sum is conserved
%                                    (conservedlevels: covered by a P-invariant)
%   consistent    x > 0, C x  = 0    some firing count vector using every event
%                                    reproduces the marking (consistentevents:
%                                    covered by a T-invariant)
%   repetitive    x > 0, C x >= 0    some sequence using every event can be
%                                    repeated indefinitely from a large enough
%                                    marking (repetitiveevents)
%
% Net classes (each requires an ORDINARY net, every arc weight 1; *e and e*
% are the input and output levels of event e, *p and p* the input and output
% events of level p):
%   statemachine  |*e| = |e*| = 1 for every event
%   markedgraph   |*p| = |p*| = 1 for every level
%   freechoice    |p*| > 1 implies *e = {p} for every e in p*
%   efc           p* and q* intersect implies p* = q*  (extended free choice)
%   asymmetric    p* and q* intersect implies p* <= q* or q* <= p*
%
% EVERYTHING HERE IS STRUCTURAL. The incidence matrix cannot see inhibitor
% arcs, firing priorities, or the precedence of immediate events over timed
% ones; IGNORED lists those of them the net actually carries ('inhibitor',
% 'priority', 'immediate'). Because they only restrict behaviour, structural
% boundedness still implies boundedness of the GSPN, but the class-based
% liveness conclusions of SPN_PROPERTIES do not carry over.
%
% -- Input
% SN : a NetworkStruct of a closed model holding Places and Transitions
% -- Output
% SP : struct with fields places, transitions, modes, bounded, boundedlevels,
%      conservative, conservedlevels, consistent, consistentevents,
%      repetitive, repetitiveevents, ordinary, statemachine, markedgraph,
%      freechoice, efc, asymmetric, ignored
%
% -- Reference
% T. Murata, "Petri nets: properties, analysis and applications", Proc. IEEE
% 77(4) (1989) 541-580, Secs. II-C and VII.
% M. Silva, E. Teruel, J.M. Colom, "Linear algebraic and linear programming
% techniques for the analysis of place/transition net systems", Lectures on
% Petri Nets I, LNCS 1491 (1998) 309-373.
%
% See also SPN_SINVARIANTS, SPN_TINVARIANTS, SPN_PROPERTIES.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

net = spn_net(sn, mfilename);
C = net.C;
lpopt = optimoptions('linprog', 'Display', 'off');
bl = i_cover(C', 'le', lpopt);     % y' C <= 0
cl = i_cover(C', 'eq', lpopt);     % y' C  = 0
ce = i_cover(C,  'eq', lpopt);     % C x  = 0
re = i_cover(-C, 'le', lpopt);     % C x >= 0

takes = net.Pre > 0;   % takes(p,e): p in *e, e in p*
feeds = net.Post > 0;  % feeds(p,e): p in e*, e in *p
ordinary = all(net.Pre(takes) == 1) && all(net.Post(feeds) == 1);
statemachine = ordinary && all(sum(takes, 1) == 1) && all(sum(feeds, 1) == 1);
markedgraph = ordinary && all(sum(takes, 2) == 1) && all(sum(feeds, 2) == 1);
fc = ordinary; efc = ordinary; ac = ordinary;
n = net.n;
for p = 1:n
    if sum(takes(p, :)) > 1 && any(sum(takes(:, takes(p, :)), 1) ~= 1)
        fc = false;
    end
    for q = 1:n
        a = takes(p, :); b = takes(q, :);
        if any(a & b)
            if ~isequal(a, b), efc = false; end
            if any(a & ~b) && any(b & ~a), ac = false; end
        end
    end
end

sp = struct('places', net.places, 'transitions', net.transitions, 'modes', net.modes, ...
    'bounded', all(bl), 'boundedlevels', bl, 'conservative', all(cl), ...
    'conservedlevels', cl, 'consistent', all(ce), 'consistentevents', ce, ...
    'repetitive', all(re), 'repetitiveevents', re, 'ordinary', ordinary, ...
    'statemachine', statemachine, 'markedgraph', markedgraph, 'freechoice', fc, ...
    'efc', efc, 'asymmetric', ac);
sp.ignored = net.ignored;
end

% -------------------------------------------------------------------------
function cov = i_cover(A, kind, lpopt)
% Coordinates z(j) that some z >= 0 with A z <= 0 (kind 'le') or A z = 0
% ('eq') makes positive: max sum t, t <= z, 0 <= t <= 1.
[m, N] = size(A);
f = [zeros(N, 1); -ones(N, 1)];
Tz = [-eye(N), eye(N)];                 % t - z <= 0
if strcmp(kind, 'le')
    Ain = [A, zeros(m, N); Tz]; bin = zeros(m + N, 1);
    Aeq = []; beq = [];
else
    Ain = Tz; bin = zeros(N, 1);
    Aeq = [A, zeros(m, N)]; beq = zeros(m, 1);
end
lb = zeros(2 * N, 1);
ub = [Inf(N, 1); ones(N, 1)];
x = linprog(f, Ain, bin, Aeq, beq, lb, ub, lpopt);
if isempty(x) || ~all(isfinite(x))
    line_error('LINE:numerical:Infeasible', 'spn_structprops', ...
        'the covering linear program returned no solution, although z = 0 is feasible');
end
cov = (x(N + 1:end) > 0.5)';
end
