function [tangible, initial, Q, events, p0, nV] = lal_complement(events, allrates, vanish, initDist)
% [TANGIBLE, INITIAL, Q, EVENTS, P0, NV] = LAL_COMPLEMENT(EVENTS, ALLRATES, VANISH, INITDIST)
%
% Eliminate the vanishing states of a labelled LAL chain by stochastic
% complementation (MATLAB port of line_solver.lal.core._complement).
% EVENTS is the 1xE cell of SxS label rate matrices, ALLRATES the SxS sum of
% the arc rates (immediate arcs carry their weights), VANISH the Sx1 logical
% mask of the vanishing states and INITDIST the 1xS initial distribution.
% With T the tangible and V the vanishing states, N = (-Q_VV)^-1 and Q the
% off-diagonal arc rates, the generator over T is Q_TT + Q_TV N Q_VT and the
% matrix of label a is
%   R_TT + R_TV N Q_VT + Q_TV N R_VT + Q_TV N R_VV N Q_VT,
% so a firing inside a vanishing excursion is credited to the tangible state
% the excursion starts from and the one it ends in. The initial law is
% carried through the vanishing states the same way. Returns the 1-based
% TANGIBLE state indices, the INITIAL tangible index, the generator Q, the
% complemented EVENTS, the initial law P0 over T and the number NV of
% eliminated states. Refuses (LINE:unsupported:Model) a chain whose every
% state is vanishing, and immediate actions forming a cycle that never
% returns to a tangible state.
vanish = logical(vanish(:));
T = find(~vanish);
V = find(vanish);
if isempty(T)
    error('LINE:unsupported:Model', 'every reachable state is vanishing: the immediate actions never let time advance.');
end
off = allrates;
off(1:size(off, 1)+1:end) = 0;
qvv = off(V, V) - diag(sum(off(V, :), 2));
cycle = false;
ws = warning('off', 'MATLAB:singularMatrix');
wn = warning('off', 'MATLAB:nearlySingularMatrix');
restore = onCleanup(@() warning([ws, wn]));
absorb = (-qvv) \ off(V, T);              % N Q_VT: exit law into T
entry = ((-qvv.') \ off(T, V).').';        % Q_TV N
if any(~isfinite(absorb(:))) || any(~isfinite(entry(:))) || any(abs(sum(absorb, 2) - 1) > 1e-8 + 1e-5)   % numpy allclose(atol=1e-8, rtol=1e-5)
    cycle = true;
end
if cycle
    error('LINE:unsupported:Model', 'the immediate actions form a cycle that never returns to a tangible state.');
end
Q = off(T, T) + off(T, V) * absorb;
Q(1:numel(T)+1:end) = 0;
Q(1:numel(T)+1:end) = -sum(Q, 2);
for e = 1:numel(events)
    r = events{e};
    events{e} = r(T, T) + r(T, V) * absorb + entry * r(V, T) + entry * r(V, V) * absorb;
end
initDist = reshape(initDist, 1, []);
p0 = initDist(T) + initDist(V) * absorb;
tangible = T;
initial = find(p0 > 0, 1);
nV = numel(V);
end
