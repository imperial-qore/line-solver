function [P, m, U] = smp_stage_quad(arcs, probs)
% [P, M, U] = SMP_STAGE_QUAD(ARCS, PROBS)
%
% Embedded jump probabilities P (1xE) and mean holding time M of one
% semi-Markov stage whose transitions are given as in SMP_STAGE_CIF: competing
% latent clocks when PROBS is empty, a kernel (destination drawn on entry, then
% its sojourn law) when PROBS is a 1xE vector.
%
% A kernel stage needs no quadrature: P = PROBS and M = sum_h PROBS(h) E[ARCS{h}].
% A competing stage has P(h) = CIF_h(Inf) and M = int_0^Inf prod_k (1-F_k(t)) dt,
% summed on a grid shared by all four codebases:
%   - U starts at the largest arc mean and doubles until the joint survival is
%     at most 1e-12, or until U reaches 1e8 times that mean (heavy tails);
%   - the grid is 20001 equispaced points on [0,U], joined with 4001 points on
%     [0, min(U, 40 E[ARCS{k}])] and the instant E[ARCS{k}] for every arc k, so
%     a fast clock beside a slow one is resolved on its own scale and a Det arc
%     jumps on a grid point;
%   - P sums the Stieltjes increments of SMP_STAGE_CIF and is renormalized to 1
%     (the mass beyond U is below 1e-12), and M is Simpson's rule per interval.
% U is returned for callers that integrate on the same support.
%
% Every arc must have a finite positive mean.
%
% See also SMP_STAGE_CIF.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

E = numel(arcs);
P = zeros(1, E);
m = 0;
U = 0;
live = find(~cellfun(@isempty, arcs));
if isempty(live)
    return
end
mu = zeros(1, numel(live));
for k = 1:numel(live)
    mu(k) = arcs{live(k)}.getMean();
    if ~(isfinite(mu(k)) && mu(k) > 0)
        line_error(mfilename, sprintf(['The %s law of the transition to stage %d has mean %g: a ' ...
            'semi-Markov stage needs every transition law to have a finite positive mean.'], ...
            class(arcs{live(k)}), live(k), mu(k)));
    end
end
if ~isempty(probs)
    P(live) = probs(live);
    m = sum(probs(live) .* mu);
    U = max(mu);
    return
end
mumax = max(mu);
U = mumax;
while survival(arcs, live, U) > 1e-12 && U < 1e8 * mumax
    U = 2 * U;
end
g = linspace(0, U, 20001);
for k = 1:numel(live)
    g = [g, linspace(0, min(U, 40 * mu(k)), 4001), min(mu(k), U)]; %#ok<AGROW>
end
g = unique(g);
[C, Fh] = smp_stage_cif(arcs, [], g);
P = C(:, end).';
tot = sum(P);
if tot > 0
    P = P / tot;
end
S = 1 - Fh;
gm = (g(1:end-1) + g(2:end)) / 2;
[~, Fm] = smp_stage_cif(arcs, [], gm);
Sm = 1 - Fm;
m = sum((S(1:end-1) + 4 * Sm + S(2:end)) .* diff(g)) / 6;
end

function s = survival(arcs, live, t)
s = 1;
for k = live
    s = s * (1 - arcs{k}.evalCDF(t));
end
end
