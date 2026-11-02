function [C, Fhold] = smp_stage_cif(arcs, probs, t)
% [C, FHOLD] = SMP_STAGE_CIF(ARCS, PROBS, T)
%
% Cumulative incidence functions of the transitions out of one semi-Markov
% stage, and the stage's holding-time CDF, on the ascending instants T.
%
% ARCS is a 1xE cell holding the law of each transition out of the stage, or []
% where there is none. PROBS selects how they combine:
%   []      COMPETING arcs: each is a latent clock started on entry and the first
%           to ring picks the destination, so the transition intensity of arc h
%           is the hazard of its own law (Asanjarani et al., Approach II) and
%             CIF_h(t) = int_0^t prod_{k~=h} (1 - F_k(s)) dF_h(s),
%             Fhold(t) = 1 - prod_k (1 - F_k(t)).
%   1xE     KERNEL arcs: the destination is drawn on entry with probability
%           PROBS(h) and the sojourn then follows ARCS{h} (Approach I), so
%             CIF_h(t) = PROBS(h) F_h(t),   Fhold(t) = sum_h PROBS(h) F_h(t).
%
% C is E x numel(T), with zero rows where there is no arc. The competing
% integral is a Stieltjes sum with the survival of the other clocks at each
% interval's midpoint; when T(1) > 0 the stretch [0, T(1)] is summed on 200
% intervals of its own so that C(:,1) is not a one-interval guess.
%
% Reference: A. Asanjarani, B. Liquet, Y. Nazarathy, Estimation of semi-Markov
% multi-state models: a comparison of the sojourn times and transition
% intensities approaches, arXiv:2005.14462 (2020), Eqs. (7), (9), (12).
%
% See also SMP_STAGE_QUAD.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

E = numel(arcs);
t = t(:).';
nt = numel(t);
C = zeros(E, nt);
Fhold = zeros(1, nt);
live = find(~cellfun(@isempty, arcs));
if nt == 0 || isempty(live)
    return
end
if ~isempty(probs)
    for h = live
        Fh = cdfRow(arcs{h}, t);
        C(h,:) = probs(h) * Fh;
        Fhold = Fhold + probs(h) * Fh;
    end
    return
end
npre = 0;
g = t;
if t(1) > 0
    pre = linspace(0, t(1), 201);
    g = [pre(1:end-1), t];
    npre = 200;
end
ng = numel(g);
F = zeros(numel(live), ng);
Fm = zeros(numel(live), ng - 1);
gm = (g(1:end-1) + g(2:end)) / 2;
for k = 1:numel(live)
    F(k,:) = cdfRow(arcs{live(k)}, g);
    Fm(k,:) = cdfRow(arcs{live(k)}, gm);
end
Cg = zeros(numel(live), ng);
for k = 1:numel(live)
    others = [1:k-1, k+1:numel(live)];
    Sother = prod(1 - Fm(others,:), 1);
    Cg(k,2:end) = cumsum(diff(F(k,:)) .* Sother);
end
C(live,:) = Cg(:, npre+1:end);
Fhold = 1 - prod(1 - F(:, npre+1:end), 1);
end

function Fv = cdfRow(d, t)
% The law's CDF on the row of instants T, clamped to [0,1].
Fv = reshape(d.evalCDF(t), 1, []);
if numel(Fv) ~= numel(t)
    line_error(mfilename, sprintf('%s.evalCDF did not return one value per instant.', class(d)));
end
Fv = min(max(Fv, 0), 1);
end
