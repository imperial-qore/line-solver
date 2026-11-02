function fit = infer_smp(from, to, dur, varargin)
% FIT = INFER_SMP(FROM, TO, DUR, ...)
%
% Maximum-likelihood fit of a fully parametric semi-Markov multi-state model to
% right-censored sojourn data, under either of the two parameterizations of
% Asanjarani, Liquet and Nazarathy.
%
% DATA. One row per observed sojourn: the process entered state FROM(k), stayed
% DUR(k) > 0, and then moved to state TO(k), or was still in FROM(k) when
% observation stopped, coded TO(k) = 0 (right censoring). States are 1..E.
% Subjects enter only through their rows, so a history J0 -> J1 -> ... -> JN
% with sojourns tau_1..tau_N and censoring time U contributes the rows
% (J0,J1,tau_1), ..., (J_{N-1},J_N,tau_N) and, unless J_N is absorbing,
% (J_N, 0, U).
%
% OPTIONS (name/value):
%   'approach'   'intensity' (default) fits the transition intensity functions
%                a~_ij(t) (Approach II): each transition i->j is a latent
%                clock with its own law and the likelihood splits into one
%                two-state censored-data likelihood per transition (Eqs.
%                30-31), every sojourn out of i that did not end in j counting
%                as censored for i->j. 'sojourn' fits Approach I: the embedded
%                chain p_ij and the law F_ij of a sojourn that ends in j,
%                with likelihood (27); a censored sojourn in i contributes
%                S_i(U) = sum_j p_ij S_ij(U), which couples the
%                parameters of a state, so a state with censored rows is fitted
%                jointly (p by a softmax) and one without in closed form for p.
%   'dist'       family of every transition, 'weibull' (default), 'exp',
%                'gamma' or 'lognormal'; or an E x E cell of family names to
%                choose per transition (empty entries take 'weibull').
%   'covariates' n x p matrix Z of subject covariates, entering as a
%                proportional-hazards factor exp(beta_ij' z) on a~_ij
%                (Eq. 33) or on the sojourn hazard alpha_ij (Eq. 32).
%   'covmask'    E x E x p logical array selecting which covariates enter each
%                transition (default: all), the "+Select" models of Sec. 4.
%   'nstates'    E (default max(FROM, TO)).
%   'tolx', 'tolf', 'maxiter'  Nelder-Mead tolerances (1e-9, 1e-12, 2000 per
%                parameter).
%
% FIT is a struct with fields
%   approach, nstates, ncov
%   arcs     struct array, one per fitted transition, with fields from, to,
%            family, theta (unconstrained), params (natural: rate | shape,
%            scale | mu, sigma), beta, se (of [theta; beta]), prob (Approach I:
%            p_ij; Approach II: the embedded probability at z = 0), nevents
%   loglik, nparams, aic
%   P        E x E embedded jump chain at z = 0
% INFER_SMP_ENV turns a fit into an Environment, INFER_SMP_HAZARD evaluates
% both hazard functions of either fit, and INFER_SMP_NELSON_AALEN is the
% nonparametric benchmark of Sec. 4.
%
% The maximizer is a deterministic Nelder-Mead (the Lagarias et al. variant of
% fminsearch, restarted from its own optimum until it stops improving), the
% same in all four codebases; an exponential transition without covariates has
% its closed-form MLE. Standard errors are from the central-difference
% Hessian of the negative log-likelihood in the THETA coordinates, NaN when it
% is not positive definite.
%
% Reference: A. Asanjarani, B. Liquet, Y. Nazarathy, Estimation of semi-Markov
% multi-state models: a comparison of the sojourn times and transition
% intensities approaches, arXiv:2005.14462 (2020).
%
% See also INFER_SMP_ENV, INFER_SMP_HAZARD, INFER_SMP_NELSON_AALEN.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

opt = struct('approach', 'intensity', 'dist', 'weibull', 'covariates', [], ...
    'covmask', [], 'nstates', [], 'tolx', 1e-9, 'tolf', 1e-12, 'maxiter', []);
for k = 1:2:numel(varargin)
    if k + 1 > numel(varargin)
        line_error(mfilename, sprintf('option %s has no value', char(varargin{k})));
    end
    name = lower(char(varargin{k}));
    if ~isfield(opt, name)
        line_error(mfilename, sprintf('unknown option %s', char(varargin{k})));
    end
    opt.(name) = varargin{k+1};
end

from = from(:); to = to(:); dur = dur(:);
n = numel(from);
if numel(to) ~= n || numel(dur) ~= n || n == 0
    line_error(mfilename, 'FROM, TO and DUR must be nonempty and of equal length.');
end
if any(from < 1 | from ~= round(from)) || any(to < 0 | to ~= round(to))
    line_error(mfilename, 'FROM must hold states 1..E and TO states 1..E, or 0 for a censored sojourn.');
end
if any(to == from)
    line_error(mfilename, 'A sojourn cannot end in the state it started from.');
end
if any(~isfinite(dur) | dur <= 0)
    line_error(mfilename, 'Every sojourn duration must be finite and positive.');
end
E = opt.nstates;
if isempty(E)
    E = max([from; to]);
end
if max([from; to]) > E
    line_error(mfilename, 'A state exceeds ''nstates''.');
end
Z = opt.covariates;
if isempty(Z)
    Z = zeros(n, 0);
end
if size(Z, 1) ~= n || any(~isfinite(Z(:)))
    line_error(mfilename, 'The covariates must be a finite n x p matrix, one row per sojourn.');
end
p = size(Z, 2);
mask = opt.covmask;
if isempty(mask)
    mask = true(E, E, p);
end
if p > 0 && ~isequal([size(mask,1), size(mask,2), size(mask,3)], [E, E, p])
    line_error(mfilename, 'The covariate mask must be E x E x p.');
end
fam = familyTable(opt.dist, E);
approach = lower(char(opt.approach));
if ~any(strcmp(approach, {'intensity', 'sojourn'}))
    line_error(mfilename, 'The approach must be ''intensity'' or ''sojourn''.');
end

fit = struct('approach', approach, 'nstates', E, 'ncov', p);
arcs = struct('from', {}, 'to', {}, 'family', {}, 'theta', {}, 'params', {}, ...
    'beta', {}, 'se', {}, 'prob', {}, 'nevents', {});
loglik = 0;
nparams = 0;
for i = 1:E
    rows = find(from == i);
    if isempty(rows)
        continue
    end
    dests = unique(to(rows(to(rows) > 0))).';
    if isempty(dests)
        continue
    end
    if strcmp(approach, 'intensity')
        for j = dests
            cov = find(squeeze(mask(i, j, :)).');
            ev = to(rows) == j;
            [th, be, se, ll] = fitIntensityArc(fam{i,j}, dur(rows), ev, Z(rows, cov), opt);
            a = numel(arcs) + 1;
            arcs(a).from = i; arcs(a).to = j; arcs(a).family = fam{i,j};
            arcs(a).theta = th; arcs(a).params = infer_smp_family(fam{i,j}, 'natural', th);
            arcs(a).beta = expandBeta(be, cov, p); arcs(a).se = se;
            arcs(a).prob = NaN; arcs(a).nevents = nnz(ev);
            loglik = loglik + ll;
            nparams = nparams + numel(th) + numel(cov);
        end
    else
        [sarcs, ll, np] = fitSojournState(i, dests, fam, dur(rows), to(rows), Z(rows, :), mask, opt);
        arcs = [arcs, sarcs]; %#ok<AGROW>
        loglik = loglik + ll;
        nparams = nparams + np;
    end
end
fit.arcs = arcs;
fit.loglik = loglik;
fit.nparams = nparams;
fit.aic = 2 * nparams - 2 * loglik;
fit.P = zeros(E);
if strcmp(approach, 'sojourn')
    for a = 1:numel(arcs)
        fit.P(arcs(a).from, arcs(a).to) = arcs(a).prob;
    end
else
    for i = 1:E
        stageArcs = cell(1, E);
        idx = find([arcs.from] == i);
        for a = idx
            stageArcs{arcs(a).to} = infer_smp_family(arcs(a).family, 'dist', arcs(a).theta, 0);
        end
        if ~isempty(idx)
            fit.P(i, :) = smp_stage_quad(stageArcs, []);
        end
    end
    for a = 1:numel(arcs)
        fit.arcs(a).prob = fit.P(arcs(a).from, arcs(a).to);
    end
end
end

function fam = familyTable(dist, E)
fam = cell(E);
if ischar(dist) || isstring(dist)
    fam(:) = {lower(char(dist))};
else
    if ~iscell(dist) || ~isequal(size(dist), [E E])
        line_error(mfilename, 'The ''dist'' option must be a family name or an E x E cell of names.');
    end
    for k = 1:numel(dist)
        if isempty(dist{k})
            fam{k} = 'weibull';
        else
            fam{k} = lower(char(dist{k}));
        end
    end
end
for k = 1:numel(fam)
    infer_smp_family(fam{k}, 'npar'); % validates the name
end
end

function b = expandBeta(be, cov, p)
b = zeros(p, 1);
b(cov) = be;
end

function [th, be, se, ll] = fitIntensityArc(family, t, ev, Z, opt)
% Approach II, one transition: events are the sojourns that ended in j, every
% other sojourn out of i is censored at its duration (Eq. 31).
q = size(Z, 2);
npar = infer_smp_family(family, 'npar');
d = nnz(ev);
if strcmp(family, 'exp') && q == 0
    x = log(d / sum(t));
else
    x0 = [infer_smp_family(family, 'theta0', t(ev), sum(t)); zeros(q, 1)];
    x = nelderMead(@(x) nll(x), x0, opt, numel(x0));
end
th = x(1:npar);
be = x(npar+1:end);
ll = -nll(x);
se = hessianSE(@nll, x);
    function v = nll(x)
        eta = 0;
        if q > 0
            eta = Z * x(npar+1:end);
        end
        [lf, lS] = infer_smp_family(family, 'logfs', x(1:npar), t, eta);
        v = -(sum(lf(ev)) + sum(lS(~ev)));
        if ~isfinite(v)
            v = Inf;
        end
    end
end

function [arcs, ll, np] = fitSojournState(i, dests, fam, t, to, Z, mask, opt)
% Approach I, one state: the embedded probabilities of its destinations and the
% conditional sojourn law of each, jointly when some sojourn is censored.
m = numel(dests);
cov = cell(1, m);
npar = zeros(1, m);
for k = 1:m
    cov{k} = find(squeeze(mask(i, dests(k), :)).');
    npar(k) = infer_smp_family(fam{i, dests(k)}, 'npar');
end
cens = to == 0;
% parameter layout: [logits of dests 2..m; theta_1; beta_1; theta_2; beta_2; ...]
off = zeros(1, m);
pos = m - 1;
for k = 1:m
    off(k) = pos;
    pos = pos + npar(k) + numel(cov{k});
end
x = zeros(pos, 1);
cnt = zeros(1, m);
for k = 1:m
    ev = to == dests(k);
    cnt(k) = nnz(ev);
    x0k = [infer_smp_family(fam{i, dests(k)}, 'theta0', t(ev), sum(t(ev))); zeros(numel(cov{k}), 1)];
    if strcmp(fam{i, dests(k)}, 'exp') && isempty(cov{k})
        xk = x0k;
    else
        xk = nelderMead(@(y) nllDest(k, y), x0k, opt, numel(x0k));
    end
    x(off(k)+1 : off(k)+numel(xk)) = xk;
end
x(1:m-1) = log(cnt(2:end) / cnt(1));
if any(cens)
    x = nelderMead(@nllState, x, opt, numel(x));
end
ll = -nllState(x);
np = pos;
Sfull = hessianSE(@nllState, x);
pr = softmax(x);
arcs = struct('from', {}, 'to', {}, 'family', {}, 'theta', {}, 'params', {}, ...
    'beta', {}, 'se', {}, 'prob', {}, 'nevents', {});
for k = 1:m
    blk = off(k)+1 : off(k)+npar(k)+numel(cov{k});
    th = x(off(k)+1 : off(k)+npar(k));
    arcs(k).from = i; arcs(k).to = dests(k); arcs(k).family = fam{i, dests(k)};
    arcs(k).theta = th;
    arcs(k).params = infer_smp_family(fam{i, dests(k)}, 'natural', th);
    arcs(k).beta = expandBeta(x(off(k)+npar(k)+1 : off(k)+npar(k)+numel(cov{k})), cov{k}, size(Z, 2));
    if any(cens)
        arcs(k).se = Sfull(blk);
    else
        arcs(k).se = hessianSE(@(y) nllDest(k, y), x(blk));
    end
    arcs(k).prob = pr(k);
    arcs(k).nevents = cnt(k);
end
    function v = nllDest(k, y)
        ev = to == dests(k);
        eta = 0;
        if ~isempty(cov{k})
            eta = Z(ev, cov{k}) * y(npar(k)+1:end);
        end
        lf = infer_smp_family(fam{i, dests(k)}, 'logfs', y(1:npar(k)), t(ev), eta);
        v = -sum(lf);
        if ~isfinite(v)
            v = Inf;
        end
    end
    function v = nllState(x)
        pk = softmax(x);
        v = 0;
        Sc = zeros(nnz(cens), 1);
        for kk = 1:m
            th = x(off(kk)+1 : off(kk)+npar(kk));
            be = x(off(kk)+npar(kk)+1 : off(kk)+npar(kk)+numel(cov{kk}));
            eta = zeros(numel(t), 1);
            if ~isempty(cov{kk})
                eta = Z(:, cov{kk}) * be;
            end
            [lf, lS] = infer_smp_family(fam{i, dests(kk)}, 'logfs', th, t, eta);
            ev = to == dests(kk);
            v = v - sum(log(pk(kk)) + lf(ev));
            Sc = Sc + pk(kk) * exp(lS(cens));
        end
        v = v - sum(log(max(Sc, 1e-300)));
        if ~isfinite(v)
            v = Inf;
        end
    end
    function pk = softmax(x)
        l = [0; x(1:m-1)];
        l = l - max(l);
        pk = exp(l) / sum(exp(l));
    end
end

function x = nelderMead(f, x0, opt, n)
% Deterministic Nelder-Mead (Lagarias et al. 1998, the fminsearch variant),
% restarted from its own optimum while a restart improves by more than tolf.
maxit = opt.maxiter;
if isempty(maxit)
    maxit = 2000 * n;
end
x = x0(:);
fx = f(x);
for restart = 1:4
    [xn, fn] = nmRun(f, x, opt.tolx, opt.tolf, maxit);
    improved = fx - fn > opt.tolf;
    if fn <= fx
        x = xn; fx = fn;
    end
    if ~improved
        break
    end
end
end

function [xb, fb] = nmRun(f, x0, tolx, tolf, maxit)
n = numel(x0);
v = zeros(n, n+1);
fv = zeros(1, n+1);
v(:,1) = x0;
fv(1) = f(x0);
for j = 1:n
    y = x0;
    if y(j) ~= 0
        y(j) = 1.05 * y(j);
    else
        y(j) = 0.00025;
    end
    v(:,j+1) = y;
    fv(j+1) = f(y);
end
[fv, ix] = sort(fv); v = v(:, ix);
it = 0;
while it < maxit
    if max(abs(fv(1) - fv(2:end))) <= tolf && max(max(abs(v(:,2:end) - v(:,1)))) <= tolx
        break
    end
    xbar = sum(v(:,1:n), 2) / n;
    xr = 2 * xbar - v(:,end); fr = f(xr);
    if fr < fv(1)
        xe = 3 * xbar - 2 * v(:,end); fe = f(xe);
        if fe < fr
            v(:,end) = xe; fv(end) = fe;
        else
            v(:,end) = xr; fv(end) = fr;
        end
    elseif fr < fv(n)
        v(:,end) = xr; fv(end) = fr;
    else
        shrink = false;
        if fr < fv(end)
            xc = 1.5 * xbar - 0.5 * v(:,end); fc = f(xc);
            if fc <= fr
                v(:,end) = xc; fv(end) = fc;
            else
                shrink = true;
            end
        else
            xcc = 0.5 * xbar + 0.5 * v(:,end); fcc = f(xcc);
            if fcc < fv(end)
                v(:,end) = xcc; fv(end) = fcc;
            else
                shrink = true;
            end
        end
        if shrink
            for j = 2:n+1
                v(:,j) = v(:,1) + 0.5 * (v(:,j) - v(:,1));
                fv(j) = f(v(:,j));
            end
        end
    end
    [fv, ix] = sort(fv); v = v(:, ix);
    it = it + 1;
end
xb = v(:,1); fb = fv(1);
end

function se = hessianSE(f, x)
% Standard errors from the central-difference Hessian of the negative
% log-likelihood F at X, NaN when the Hessian is not positive definite.
n = numel(x);
h = 1e-4 * max(1, abs(x));
H = zeros(n);
f0 = f(x);
for a = 1:n
    ea = zeros(n,1); ea(a) = h(a);
    H(a,a) = (f(x + ea) - 2 * f0 + f(x - ea)) / h(a)^2;
    for b = a+1:n
        eb = zeros(n,1); eb(b) = h(b);
        H(a,b) = (f(x+ea+eb) - f(x+ea-eb) - f(x-ea+eb) + f(x-ea-eb)) / (4 * h(a) * h(b));
        H(b,a) = H(a,b);
    end
end
[R, flag] = chol(H);
if flag ~= 0 || any(~isfinite(H(:)))
    se = NaN(n, 1);
    return
end
Ri = R \ eye(n);
se = sqrt(sum(Ri.^2, 2));
end
