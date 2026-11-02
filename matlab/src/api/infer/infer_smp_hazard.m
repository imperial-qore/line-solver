function hz = infer_smp_hazard(fit, t, varargin)
% HZ = INFER_SMP_HAZARD(FIT, T, ...)
%
% Both hazard functions of every transition of an INFER_SMP fit, on the
% instants T > 0, whichever approach produced it (Asanjarani et al., Eqs.
% 11-15):
%   intensity   a~_ij(t), the transition intensity, i.e. the rate of
%               jumping to j at t given that the sojourn in i has lasted t
%   sojourn     alpha_ij(t) = f_ij(t) / S_ij(t), the hazard of the
%               conditional sojourn law F_ij of a sojourn that ends in j
%   cumulative  A~_ij(t) = int_0^t a~_ij(s) ds
%   cif         CIF_ij(t) = P(sojourn <= t, next state j)
% They are related by a~_ij(t) = p_ij f_ij(t) / S_i(t), with S_i the holding
% time survival of state i. An 'intensity' fit carries a~ (the hazard of
% the fitted clock) and A~ in closed form and obtains the CIF by the
% quadrature of SMP_STAGE_CIF; alpha_ij then follows as
% a~_ij S_i / (p_ij - CIF_ij). A 'sojourn' fit carries alpha (the hazard of
% the fitted F_ij) and the CIF in closed form; a~ follows from the relation
% above, and A~ is a midpoint sum on the grid
% [0, logspace(log10(T_max)-8, log10(T_max), 2001)] joined with
% linspace(0, T_max, 20001) and T, which resolves an integrable singularity
% at 0.
%
% OPTION 'z' (p x 1, default 0) evaluates the proportional-hazards factors.
%
% HZ is a struct array aligned with FIT.arcs, with fields from, to,
% intensity, sojourn, cumulative, cif (rows aligned with T).
%
% See also INFER_SMP, SMP_STAGE_CIF.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

z = [];
for k = 1:2:numel(varargin)
    if strcmpi(varargin{k}, 'z') && k + 1 <= numel(varargin)
        z = varargin{k+1}(:);
    else
        line_error(mfilename, sprintf('unknown or valueless option %s', char(varargin{k})));
    end
end
if isempty(z)
    z = zeros(fit.ncov, 1);
end
if numel(z) ~= fit.ncov
    line_error(mfilename, sprintf('''z'' must have %d entries, one per covariate.', fit.ncov));
end
t = t(:);
if isempty(t) || any(~isfinite(t) | t <= 0) || any(diff(t) <= 0)
    line_error(mfilename, 'T must be ascending, finite and positive.');
end
E = fit.nstates;
nt = numel(t);
hz = struct('from', {}, 'to', {}, 'intensity', {}, 'sojourn', {}, 'cumulative', {}, 'cif', {});
froms = [fit.arcs.from];
for i = unique(froms)
    idx = find(froms == i);
    m = numel(idx);
    lf = zeros(nt, m); lS = zeros(nt, m);
    for k = 1:m
        arc = fit.arcs(idx(k));
        [lf(:,k), lS(:,k)] = infer_smp_family(arc.family, 'logfs', arc.theta, t, arc.beta(:).' * z);
    end
    h = exp(lf - lS);
    if strcmp(fit.approach, 'intensity')
        stageArcs = cell(1, E);
        for k = 1:m
            arc = fit.arcs(idx(k));
            stageArcs{arc.to} = infer_smp_family(arc.family, 'dist', arc.theta, arc.beta(:).' * z);
        end
        P = smp_stage_quad(stageArcs, []);
        C = smp_stage_cif(stageArcs, [], t.');
        Si = exp(sum(lS, 2));
        for k = 1:m
            arc = fit.arcs(idx(k));
            cif = C(arc.to, :).';
            n = numel(hz) + 1;
            hz(n).from = i; hz(n).to = arc.to;
            hz(n).intensity = h(:,k);
            hz(n).sojourn = h(:,k) .* Si ./ max(P(arc.to) - cif, 0);
            hz(n).cumulative = -lS(:,k);
            hz(n).cif = cif;
        end
    else
        p = [fit.arcs(idx).prob];
        Si = exp(lS) * p(:);
        tmax = t(end);
        g = unique([0, logspace(log10(tmax) - 8, log10(tmax), 2001), linspace(0, tmax, 20001), t.']);
        gm = (g(1:end-1) + g(2:end)).' / 2;
        lfm = zeros(numel(gm), m); lSm = zeros(numel(gm), m);
        for k = 1:m
            arc = fit.arcs(idx(k));
            [lfm(:,k), lSm(:,k)] = infer_smp_family(arc.family, 'logfs', arc.theta, gm, arc.beta(:).' * z);
        end
        Sim = exp(lSm) * p(:);
        [~, at] = ismember(t.', g);
        for k = 1:m
            arc = fit.arcs(idx(k));
            am = p(k) * exp(lfm(:,k)) ./ Sim;
            cum = [0; cumsum(am .* diff(g).')];
            n = numel(hz) + 1;
            hz(n).from = i; hz(n).to = arc.to;
            hz(n).intensity = p(k) * exp(lf(:,k)) ./ Si;
            hz(n).sojourn = h(:,k);
            hz(n).cumulative = cum(at);
            hz(n).cif = p(k) * (1 - exp(lS(:,k)));
        end
    end
end
% align with fit.arcs
order = zeros(1, numel(fit.arcs));
for a = 1:numel(fit.arcs)
    order(a) = find([hz.from] == fit.arcs(a).from & [hz.to] == fit.arcs(a).to);
end
hz = hz(order);
end
