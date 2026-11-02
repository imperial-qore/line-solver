function th = fluid_petri_theta(terms, x, s2, gateWidth, guardWidth)
% TH = FLUID_PETRI_THETA(TERMS, X, S2)
% TH = FLUID_PETRI_THETA(TERMS, X, S2, GATEWIDTH)
% TH = FLUID_PETRI_THETA(TERMS, X, S2, GATEWIDTH, GUARDWIDTH)
%
% GATEWIDTH > 0 smooths the ZERO-VARIANCE inhibitor gate to
% Phi((thr_b - m_b)/(GATEWIDTH*max(1,thr_b))). Only the first-order seed asks
% for it: its hard step makes a discontinuous drift that chatters at the
% threshold, and the stiff stepper then cannot get past it.
%
% The closed enabling term of every transition mode, and its derivative.
%
% A mode fires at a rate proportional to the number of BINDINGS the marking
% supports, min over its input arcs of m_a/w_a, capped at its server count and
% zeroed by any inhibitor arc that has reached its threshold. Under the Gaussian
% marginal that whole expression is
%
%   theta_j = ( prod_b Phi((thr_b - m_b)/sd_b) ) * E[ min_a(m_a/w_a), c_j ]
%
% where the many-argument min is closed by FLUID_MINMULTI_CLOSURE and the
% inhibitor INDICATOR is closed by the normal CDF. Both collapse to their
% first-order form at zero variance -- Phi becomes 1{m_b < thr_b} and the min
% closure becomes min() -- so the mean-field limit is one code path, not two.
%
% THE INHIBITOR GATE IS WHY A PETRI NET NEEDS A SMOOTHED CLOSURE AT ALL, quite
% apart from the accuracy argument. 1{m_b < thr_b} is a step, and a Newton
% solver has no derivative to descend on a step: the drift residual would be
% piecewise constant in m_b and the iterate would either sit still or chatter
% across the threshold. Phi((thr_b - m_b)/sd_b) is the same function smoothed by
% the marginal the closure already carries, so the Jacobian is defined
% everywhere the variance is positive.
%
% A FLUID GUARD IS THE SAME GATE ON A LEVEL. 1{f_c >= tau} closes to
% Phi((f_c - tau)/sd_c) and 1{f_c <= tau} to Phi((tau - f_c)/sd_c), and joins
% the inhibitor product, so a mode whose guard is closed runs no servers -- it
% neither fires nor pumps. A FLUID RATE DEPENDENCE h(f_c) multiplies the firing
% multiplier DEP alongside the marking-dependent one, evaluated at the mean
% level, the same first order at which G is evaluated at the mean marking.
%
% THE VARIANCES ARE UNKNOWNS, NOT FUNCTIONS OF X. S2 holds one entry per
% TERMS.covPairs row, pinned by its own consistency row in the DAE, so the
% derivative below is with respect to the MEANS only -- exactly how
% FLUID_DRIFT_JACOBIAN differentiates the queueing closure.
%
% Parameters:
%   terms - FLUID_PETRI_TERMS output
%   x     - state vector [marking; phase distributions]
%   s2    - (npair x 1) the Sigma entries the closure reads
%   gateWidth - (optional, default 0) relative width of the smoothed zero-variance gate
%   guardWidth - (optional, default gateWidth) the same for the FLUID guards alone.
%             A level crosses its threshold continuously, so a hard guard makes
%             the zero-variance transient drift discontinuous ON the guard
%             surface and the integrator chatters there; the transient smooths
%             the guards without touching the token inhibitor gates.
%
% Returns:
%   th - struct with fields
%          theta   - (nmodes x 1) closed enabling term
%          dslot   - (nmodes x 1) cell of coordinate indices
%          dval    - (nmodes x 1) cell of dTHETA/dX at those coordinates
%          dep     - (nmodes x 1) marking-dependent firing multiplier
%          depslot - (nmodes x 1) cell of coordinate indices
%          depval  - (nmodes x 1) cell of dDEP/dX at those coordinates
%          fmul    - (nmodes x 1) cell, the marking-dependent multiplier of
%                    each flow of the mode (empty: every flow at 1)
%          fmslot  - (nmodes x 1) cell of cells of coordinate indices
%          fmval   - (nmodes x 1) cell of cells of dFMUL/dX there
%
% See also FLUID_MINMULTI_CLOSURE, FLUID_PETRI_RATES, FLUID_PETRI_JACOBIAN.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 4
    gateWidth = 0;
end
if nargin < 5
    guardWidth = gateWidth;
end
nmod = numel(terms.modes);
th = struct();
th.theta = zeros(nmod,1);
th.dslot = cell(nmod,1);
th.dval = cell(nmod,1);
th.dep = ones(nmod,1);
th.depslot = cell(nmod,1);
th.depval = cell(nmod,1);
th.fmul = cell(nmod,1);
th.fmslot = cell(nmod,1);
th.fmval = cell(nmod,1);

% The marking-dependent flow multipliers, read at the mean marking like the
% firing one, each restricted to the token places its flow declares it reads.
for j = 1:nmod
    md = terms.modes(j);
    if ~any(cellfun(@(f) ~isempty(f), md.flowDepFun))
        continue
    end
    nfl = numel(md.flowSlot);
    th.fmul{j} = ones(nfl,1);
    th.fmslot{j} = cell(nfl,1);
    th.fmval{j} = cell(nfl,1);
    for t = 1:nfl
        if isempty(md.flowDepFun{t})
            th.fmslot{j}{t} = zeros(0,1); th.fmval{j}{t} = zeros(0,1);
            continue
        end
        [th.fmul{j}(t), th.fmslot{j}{t}, th.fmval{j}{t}] = ...
            i_markfun(terms, md.flowDepFun{t}, x, md.flowDepRead{t});
    end
end

if isempty(s2)
    s2 = zeros(terms.npair,1);
end

for j = 1:nmod
    md = terms.modes(j);
    A = numel(md.arcSlot);
    mu = zeros(A,1);
    Sarg = zeros(A);
    for a = 1:A
        mu(a) = x(md.arcSlot(a)) / md.arcW(a);
    end
    if md.closable
        for a = 1:A
            for b = 1:A
                Sarg(a,b) = i_sig(terms, s2, md.arcSlot(a), md.arcSlot(b)) / (md.arcW(a)*md.arcW(b));
            end
        end
    end
    [hmin, gmin] = fluid_minmulti_closure(mu, Sarg, md.c);

    % the inhibitor gates, and the product rule over them
    nb = numel(md.inhSlot);
    gate = ones(nb,1);
    dgate = zeros(nb,1);
    for b = 1:nb
        mb = x(md.inhSlot(b));
        thr = md.inhThr(b);
        vb = i_sig(terms, s2, md.inhSlot(b), md.inhSlot(b));
        if vb > 0
            sd = sqrt(vb);
            zb = (thr - mb)/sd;
            gate(b) = 0.5*erfc(-zb/sqrt(2));
            dgate(b) = -exp(-0.5*zb^2)/(sqrt(2*pi)*sd);
        elseif gateWidth > 0
            w = gateWidth*max(1,thr);
            zb = (thr - mb)/w;
            gate(b) = 0.5*erfc(-zb/sqrt(2));
            dgate(b) = -exp(-0.5*zb^2)/(sqrt(2*pi)*w);
        else
            gate(b) = double(mb < thr - GlobalConstants.FineTol*max(1,thr));
            dgate(b) = 0;
        end
    end
    % the fluid guards, closed by the marginal of the level
    ng = numel(md.guardSlot);
    for b = 1:ng
        fb = x(md.guardSlot(b));
        thr = md.guardThr(b);
        sgn = md.guardSgn(b);
        vb = i_sig(terms, s2, md.guardSlot(b), md.guardSlot(b));
        if vb > 0
            sd = sqrt(vb);
            zb = sgn*(fb - thr)/sd;
            gate(nb+b,1) = 0.5*erfc(-zb/sqrt(2));
            dgate(nb+b,1) = sgn*exp(-0.5*zb^2)/(sqrt(2*pi)*sd);
        elseif guardWidth > 0
            w = guardWidth*max(1,thr);
            zb = sgn*(fb - thr)/w;
            gate(nb+b,1) = 0.5*erfc(-zb/sqrt(2));
            dgate(nb+b,1) = sgn*exp(-0.5*zb^2)/(sqrt(2*pi)*w);
        else
            tolg = GlobalConstants.FineTol*max(1,thr);
            if sgn > 0
                gate(nb+b,1) = double(fb >= thr - tolg);
            else
                gate(nb+b,1) = double(fb <= thr + tolg);
            end
            dgate(nb+b,1) = 0;
        end
    end
    gslots = [md.inhSlot(:); md.guardSlot(:)];
    ng = nb + ng;
    ginh = prod(gate);

    slots = zeros(0,1); vals = zeros(0,1);
    for a = 1:A
        slots(end+1,1) = md.arcSlot(a); %#ok<AGROW>
        vals(end+1,1) = ginh * gmin(a) / md.arcW(a); %#ok<AGROW>
    end
    for b = 1:ng
        if gate(b) ~= 0
            others = ginh / gate(b);
        else
            others = prod(gate([1:b-1, b+1:ng]));
        end
        slots(end+1,1) = gslots(b); %#ok<AGROW>
        vals(end+1,1) = hmin * others * dgate(b); %#ok<AGROW>
    end
    % an arc and an inhibitor arc may share a coordinate, so accumulate
    [uslots, ~, ic] = unique(slots);
    uvals = accumarray(ic, vals, [numel(uslots), 1]);

    th.theta(j) = ginh * hmin;
    th.dslot{j} = uslots;
    th.dval{j} = uvals;

    if ~isempty(md.dep) || ~isempty(md.fdepSlot)
        g = 1; gslot = zeros(0,1); gval = zeros(0,1);
        if ~isempty(md.dep)
            [g, gslot, gval] = i_dep(terms, md, x);
        end
        if ~isempty(md.fdepSlot)
            [g, gslot, gval] = i_fdep(md, x, g, gslot, gval);
        end
        th.dep(j) = g;
        th.depslot{j} = gslot;
        th.depval{j} = gval;
    end
end
end

% -------------------------------------------------------------------------
function [g, slots, vals] = i_fdep(md, x, g0, slots0, vals0)
% The fluid-dependent firing multiplier prod_i h_i(f_i), times the marking one
% G0 already evaluated, with the gradient of the product. Each h_i is a user
% function of one level, so its derivative is a central difference, one-sided
% at the empty level where the function is not defined below zero.
nfd = numel(md.fdepSlot);
hv = zeros(nfd,1);
hd = zeros(nfd,1);
for i = 1:nfd
    f = max(0, x(md.fdepSlot(i)));
    hfun = md.fdepFun{i};
    hv(i) = double(hfun(f));
    step = max(1e-6*abs(f), 1e-6);
    fp = f + step;
    fn = max(0, f - step);
    hd(i) = (double(hfun(fp)) - double(hfun(fn)))/(fp - fn);
end
H = prod(hv);
g = g0 * H;
slots = slots0(:);
vals = vals0(:) * H;
for i = 1:nfd
    others = prod(hv([1:i-1, i+1:nfd]));
    slots(end+1,1) = md.fdepSlot(i); %#ok<AGROW>
    vals(end+1,1) = g0 * others * hd(i); %#ok<AGROW>
end
[slots, ~, ic] = unique(slots);
vals = accumarray(ic, vals, [numel(slots), 1]);
end

% -------------------------------------------------------------------------
function v = i_sig(terms, s2, a, b)
% One entry of the closure covariance, zero where the drift never reads it.
t = terms.pairIndex(a,b);
if t == 0
    v = 0;
else
    v = s2(t);
end
end

% -------------------------------------------------------------------------
function [g, slots, vals] = i_dep(terms, md, x)
% The marking-dependent firing multiplier and its gradient.
[g, slots, vals] = i_markfun(terms, md.dep, x, []);
end

% -------------------------------------------------------------------------
function [g, slots, vals] = i_markfun(terms, fun, x, readNodes)
% A user function of the (nnodes x nclasses) marking matrix and its gradient.
% READNODES restricts the matrix to those node rows, the others held at 0; empty
% reads every token coordinate.
%
% G is a user function of the (nnodes x nclasses) marking matrix, so it is
% evaluated at the MEAN marking -- a first-order closure of g, which is the
% same order at which SolverCTMC evaluates it per state and the only one
% available without the distribution of the marking. Its gradient has no
% analytic form, so it is taken by central differences over the marking
% coordinates.
if isempty(readNodes)
    coords = 1:terms.nm;
else
    coords = find(ismember(terms.coordNode(1:terms.nm), readNodes)).';
end
mm = zeros(terms.I, terms.K);
for s = coords
    mm(terms.coordNode(s), terms.coordClass(s)) = x(s);
end
g = double(fun(mm));
slots = coords(:);
vals = zeros(numel(coords),1);
for i = 1:numel(coords)
    s = coords(i);
    h = max(1e-6*abs(x(s)), 1e-6);
    mp = mm; mp(terms.coordNode(s), terms.coordClass(s)) = mm(terms.coordNode(s), terms.coordClass(s)) + h;
    mn = mm; mn(terms.coordNode(s), terms.coordClass(s)) = max(0, mm(terms.coordNode(s), terms.coordClass(s)) - h);
    hh = mp(terms.coordNode(s), terms.coordClass(s)) - mn(terms.coordNode(s), terms.coordClass(s));
    if hh <= 0
        continue
    end
    vals(i) = (double(fun(mp)) - double(fun(mn)))/hh;
end
keepv = vals ~= 0;
slots = slots(keepv);
vals = vals(keepv);
end
