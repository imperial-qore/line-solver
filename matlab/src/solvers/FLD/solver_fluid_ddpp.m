function [QN, UN, RN, TN, xvec_it, QNt, UNt, TNt, xvec_t, t, iters, runtime, ddpp] = solver_fluid_ddpp(sn, options, probe)
% [QN,UN,RN,TN,XVEC_IT,QNT,UNT,TNT,XVEC_T,T,ITERS,RUNTIME,DDPP] = SOLVER_FLUID_DDPP(SN, OPTIONS)
% SOLVER_FLUID_DDPP(SN, OPTIONS, true) stops once the fixed point has passed
% the kink and stability checks, returning nothing (FLUID_DDPP_HYPERBOLIC).
%
% @brief Refined mean-field (O(1/N)) steady state of the matrix fluid drift.
%
% The model is read as one member of a DENSITY-DEPENDENT POPULATION PROCESS
% (Kurtz): the state is the job count x_a of every (station, class, phase)
% coordinate, a jump moves one job from coordinate a to coordinate b, and its
% rate is theta_a(x) * W(a,b), where W is the matrix drift of Ruuskanen et al.
% (PEVA 151, 2021) that SOLVER_FLUID_MATRIX integrates and
%
%   theta_a(x) = x_a * min(1, c_i / X_i),   X_i = sum of x over station i
%
% (theta_a = x_a at an infinite server). THE SYSTEM SIZE N IS THE TOTAL CLOSED
% POPULATION. The family is the one that scales every chain population and every
% finite server count by the same factor (c_i/N fixed, infinite servers stay
% infinite). The drift is homogeneous of degree one in (x, c), so the model
% handed in is the member at its own N, and the mean-field fixed point x* in
% job counts is the same whichever member is solved.
%
% Gast and Van Houdt (POMACS 1(2), 2017) give the next term of the stationary
% mean, E[X] = x* + V + O(1/N), with V N-INDEPENDENT in job counts:
%
%   J*W + W*J' + Q = 0                       (stationary covariance W)
%   V = -J^{-1} * (1/2) * sum_{jk} d2F/dx_j dx_k * W_jk
%
% J the drift Jacobian at x*, Q = sum_l l*l'*beta_l(x*) the noise covariance.
% Conservation of the chain populations makes J singular on the full state, so
% both equations are solved on an orthonormal basis of the jump span, which is
% exact (Allmeier and Gast, rmf_tool, PER 49(4), 2022). The derivatives are
% analytic: theta is linear at an unsaturated station and c*x_a/X_i at a
% saturated one, whose Hessian contraction is
%
%   (1/2) sum_{jk} d2theta_a/dx_j dx_k W_jk = c*( -(W*1_S)_a/X^2 + x_a*(1'W_SS 1)/X^3 )
%
% The rates are refined to the same order, E[theta] = theta(x*) + Dtheta*V + that
% contraction, so the corrected throughputs satisfy flow balance exactly.
%
% CONSEQUENCES THE CALLER SHOULD KNOW. The correction is nonzero only where the
% drift is curved at x* in a direction the noise excites: a saturated MULTICLASS
% PS/FCFS share. A single-class exponential network has a piecewise-linear drift,
% so V = 0 there and the answer equals the fluid one. A single-class phase-type
% service is curved, but its Hessian contraction vanishes (Cov(x_a,X)/Var(X) =
% x_a/X at the fixed point), so V = 0 there too, and the refined result is
% insensitive to the service distribution beyond its mean, as PS itself is. A fixed point ON a kink (X_i = c_i) has no Jacobian and is refused with
% LINE:numerical:FluidNonHyperbolic, as is an unstable one. FLUID_DDPP_ADMITS
% decides the model class (closed, INF/PS/FCFS) beforehand.
%
% The fixed point is found by pseudo-transient continuation (implicit Euler with
% a growing step, then Newton on the reduced system), which is deterministic and
% is what the JAR, native Python and C++ ports implement, so the four agree.
%
% @param sn NetworkStruct after sn_nonmarkov_toph
% @param options solver options; options.iter_max bounds the continuation and
%        options.config.moment_maxstate the state size (default 200)
% @return QN,UN,RN,TN refined steady-state metrics (M x K)
% @return xvec_it {x* + V}, the refined state
% @return QNt,UNt,TNt,t a constant two-point trajectory at the steady state
% @return ddpp struct: x (fluid point), V, Sigma, Jr, basis, QNfluid, TNfluid,
%         UNfluid, thetaFluid, thetaRefined, N, servers
%
% See also FLUID_DDPP_ADMITS, SOLVER_FLUID_MATRIX, FLUID_LYAPUNOV.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

T0 = tic;
M = sn.nstations;
K = sn.nclasses;

[ok, why, errid] = fluid_ddpp_admits(sn, options);
if ~ok
    line_error(errid, mfilename, why);
end

%% state encoding: one coordinate per (station, class, phase)
idx = cell(M,K);
st = zeros(0,1); cl = zeros(0,1); exitRate = zeros(0,1);
n = 0;
for ist = 1:M
    for r = 1:K
        if ~fluid_ddpp_active(sn, ist, r)
            continue
        end
        D1 = sn.proc{ist}{r}{2};
        np = size(D1,1);
        idx{ist,r} = n + (1:np);
        st(n+(1:np),1) = ist;
        cl(n+(1:np),1) = r;
        exitRate(n+(1:np),1) = sum(D1,2);
        n = n + np;
    end
end

%% jump rates per unit theta, self-loops dropped
P = sn_rt_stations(sn);
Woff = zeros(n);
for ist = 1:M
    for r = 1:K
        if isempty(idx{ist,r})
            continue
        end
        D0 = sn.proc{ist}{r}{1};
        ia = idx{ist,r};
        for k = 1:numel(ia)
            for kk = 1:numel(ia)
                if kk ~= k && D0(k,kk) > 0
                    Woff(ia(k), ia(kk)) = Woff(ia(k), ia(kk)) + D0(k,kk);
                end
            end
            if exitRate(ia(k)) <= 0
                continue
            end
            for jst = 1:M
                for s = 1:K
                    p = P((ist-1)*K+r, (jst-1)*K+s);
                    if p <= 0 || isempty(idx{jst,s})
                        continue
                    end
                    pie = sn.pie{jst}{s}(:)';
                    ib = idx{jst,s};
                    for kk = 1:numel(ib)
                        if ib(kk) ~= ia(k) && pie(kk) > 0
                            Woff(ia(k), ib(kk)) = Woff(ia(k), ib(kk)) + exitRate(ia(k))*p*pie(kk);
                        end
                    end
                end
            end
        end
    end
end
Wd = Woff - diag(sum(Woff,2)); % drift F(x) = Wd' * theta(x)
rateScale = max([abs(Wd(:)); 1e-12]);

c = sn.nservers(:);
members = cell(M,1);
for ist = 1:M
    members{ist} = find(st == ist);
end

%% reduced basis: orthonormal span of the jump directions
[ja, jb] = find(Woff > 0);
Djump = zeros(n, numel(ja));
for e = 1:numel(ja)
    Djump(ja(e),e) = -1;
    Djump(jb(e),e) = Djump(jb(e),e) + 1;
end
Pb = fluid_ddpp_basis(Djump);
d = size(Pb,2);

%% initial state: each class population on its reference station, entry phases
x = zeros(n,1);
Ntot = 0;
for r = 1:K
    Nr = sn.njobs(r);
    if ~(isfinite(Nr) && Nr > 0)
        continue
    end
    ref = sn.refstat(r);
    if isempty(idx{ref,r})
        line_error('LINE:input:Model', mfilename, sprintf(['Class %d has no service process at its ' ...
            'reference station, so its population has no coordinate to start from.'], r));
    end
    x(idx{ref,r}) = x(idx{ref,r}) + Nr * sn.pie{ref}{r}(:);
    Ntot = Ntot + Nr;
end

%% fixed point: pseudo-transient continuation, then Newton on the reduced system
iterMax = max(100, options.iter_max);
tolF = 1e-12 * rateScale * max(1, Ntot);
h = 1 / rateScale;
hmax = 1e10 / rateScale;
F = Wd' * fluid_ddpp_theta(x, members, c);
nF = norm(F, inf);
iters = 0;
while nF > tolF && iters < iterMax
    iters = iters + 1;
    J = Wd' * fluid_ddpp_dtheta(x, members, c);
    dx = (eye(n)/h - J) \ F;
    alpha = fluid_ddpp_steplimit(x, dx);
    x = x + alpha*dx;
    x(x < 0) = 0;
    Fnew = Wd' * fluid_ddpp_theta(x, members, c);
    nFnew = norm(Fnew, inf);
    ratio = nF / max(nFnew, realmin);
    h = min(hmax, h * min(10, max(0.5, ratio)));
    F = Fnew;
    nF = nFnew;
end
for polish = 1:3
    J = Wd' * fluid_ddpp_dtheta(x, members, c);
    Jr = Pb' * J * Pb;
    if rcond(Jr) < eps
        break
    end
    dx = -Pb * (Jr \ (Pb' * F));
    alpha = fluid_ddpp_steplimit(x, dx);
    x = x + alpha*dx;
    x(x < 0) = 0;
    F = Wd' * fluid_ddpp_theta(x, members, c);
end
nF = norm(F, inf);
if ~(nF <= 1e3*tolF)
    line_error('LINE:numerical:NonConvergence', mfilename, sprintf(['The fluid fixed point was not found ' ...
        'in %d continuation steps (drift residual %.3g against a tolerance of %.3g).'], iters, nF, 1e3*tolF));
end

%% the expansion needs a smooth, hyperbolic fixed point
for ist = 1:M
    if isfinite(c(ist)) && ~isempty(members{ist})
        Xi = sum(x(members{ist}));
        if abs(Xi - c(ist)) <= 1e-6 * max(1, c(ist))
            throw(MException('LINE:numerical:FluidNonHyperbolic', ...
                ['[%s.m] The fluid fixed point puts %.6g jobs at station %d, which has %d servers: ' ...
                'the drift has a kink there, so the 1/N expansion has no Jacobian to expand around. ' ...
                'Use options.method=''minnormal'' or an exact solver.'], mfilename, Xi, ist, c(ist)));
        end
    end
end
Dth = fluid_ddpp_dtheta(x, members, c);
J = Wd' * Dth;
Jr = Pb' * J * Pb;
ev = eig(Jr);
if d > 0 && max(real(ev)) >= -sqrt(eps) * rateScale
    throw(MException('LINE:numerical:FluidNonHyperbolic', ...
        ['[%s.m] The fluid fixed point is not exponentially stable on the reachable subspace ' ...
        '(largest Jacobian eigenvalue has real part %g), so the stationary covariance and the 1/N ' ...
        'correction do not exist.'], mfilename, max(real(ev))));
end
if nargin >= 3 && probe
    return
end

%% noise covariance and its Lyapunov solve on the jump span
th0 = fluid_ddpp_theta(x, members, c);
Rj = diag(th0) * Woff;
Qn = diag(sum(Rj,1)) + diag(sum(Rj,2)) - Rj - Rj';
Qr = Pb' * Qn * Pb;
Qr = (Qr + Qr')/2;
if d > 0
    Wr = sylvester(Jr, Jr', -Qr);
    Wr = (Wr + Wr')/2;
else
    Wr = zeros(0);
end
Sigma = Pb * Wr * Pb';
Sigma = (Sigma + Sigma')/2;

%% Hessian contraction and the correction
bh = fluid_ddpp_hesscontract(x, members, c, Sigma);
b = Wd' * bh;
if d > 0
    V = -Pb * (Jr \ (Pb' * b));
else
    V = zeros(n,1);
end
if norm(V) > 0.5 * max(norm(x), sqrt(eps))
    line_error('LINE:numerical:Accuracy', mfilename, sprintf(['The 1/N correction (norm %.3g) is not ' ...
        'small against the fluid fixed point (norm %.3g), so the expansion is outside its range of ' ...
        'validity at this population.'], norm(V), norm(x)));
end
thR = th0 + Dth * V + bh;
xR = x + V;

%% metrics
[QN, UN, TN] = fluid_ddpp_metrics(xR, thR, st, cl, exitRate, c, M, K, sn);
[QNf, UNf, TNf] = fluid_ddpp_metrics(x, th0, st, cl, exitRate, c, M, K, sn);
RN = zeros(M,K);
RN(TN > 0) = QN(TN > 0) ./ TN(TN > 0);

xvec_it = {xR(:)'};
if isfinite(options.timespan(2)) && options.timespan(2) > 0
    tEnd = options.timespan(2);
else
    tEnd = 1 / rateScale;
end
t = [0; tEnd];
xvec_t = [xR(:)'; xR(:)'];
QNt = cell(M,K); UNt = cell(M,K); TNt = cell(M,K);
for ist = 1:M
    for r = 1:K
        QNt{ist,r} = QN(ist,r) * ones(2,1);
        UNt{ist,r} = UN(ist,r) * ones(2,1);
        TNt{ist,r} = TN(ist,r) * ones(2,1);
    end
end

ddpp = struct('x', x, 'V', V, 'Sigma', Sigma, 'Jr', Jr, 'basis', Pb, ...
    'QNfluid', QNf, 'UNfluid', UNf, 'TNfluid', TNf, ...
    'thetaFluid', th0, 'thetaRefined', thR, 'N', Ntot, 'servers', c, ...
    'station', st, 'class', cl, 'residual', nF);
runtime = toc(T0);
end

function tf = fluid_ddpp_active(sn, ist, r)
% a (station, class) pair carries coordinates when it has a PH service process
tf = false;
if sn.sched(ist) == SchedStrategy.EXT || isnan(sn.rates(ist,r)) || sn.phases(ist,r) == 0
    return
end
proc = sn.proc{ist}{r};
if isempty(proc) || ~iscell(proc) || numel(proc) < 2 || any(isnan(proc{1}(:))) || any(isnan(proc{2}(:)))
    return
end
tf = true;
end

function Pb = fluid_ddpp_basis(D)
% orthonormal basis of range(D) by SVD, with the rank tolerance of ORTH
if isempty(D)
    Pb = zeros(size(D,1),0);
    return
end
[U, S, ~] = svd(D, 'econ');
s = diag(S);
tol = max(size(D)) * max([s; 0]) * eps;
Pb = U(:, s > tol);
end

function th = fluid_ddpp_theta(x, members, c)
th = x;
for ist = 1:numel(members)
    S = members{ist};
    if isempty(S) || ~isfinite(c(ist))
        continue
    end
    X = sum(x(S));
    if X > c(ist)
        th(S) = c(ist) * x(S) / X;
    end
end
end

function Dth = fluid_ddpp_dtheta(x, members, c)
n = numel(x);
Dth = eye(n);
for ist = 1:numel(members)
    S = members{ist};
    if isempty(S) || ~isfinite(c(ist))
        continue
    end
    X = sum(x(S));
    if X > c(ist)
        Dth(S,S) = c(ist) * (eye(numel(S))/X - x(S) * ones(1,numel(S)) / X^2);
    end
end
end

function bh = fluid_ddpp_hesscontract(x, members, c, Sigma)
% (1/2) sum_{jk} d2theta_a/dx_j dx_k Sigma_jk, nonzero at saturated stations only
bh = zeros(numel(x),1);
for ist = 1:numel(members)
    S = members{ist};
    if isempty(S) || ~isfinite(c(ist))
        continue
    end
    X = sum(x(S));
    if X > c(ist)
        SS = Sigma(S,S);
        row = sum(SS, 2);
        tot = sum(row);
        bh(S) = c(ist) * (-row / X^2 + x(S) * tot / X^3);
    end
end
end

function alpha = fluid_ddpp_steplimit(x, dx)
% largest step in (0,1] that keeps the state nonnegative, backed off by 0.9
alpha = 1;
neg = dx < 0 & x + dx < 0;
if any(neg)
    alpha = min(1, 0.9 * min(-x(neg) ./ dx(neg)));
end
end

function [QN, UN, TN] = fluid_ddpp_metrics(x, th, st, cl, exitRate, c, M, K, sn)
QN = zeros(M,K); UN = zeros(M,K); TN = zeros(M,K);
for a = 1:numel(x)
    ist = st(a); r = cl(a);
    QN(ist,r) = QN(ist,r) + x(a);
    TN(ist,r) = TN(ist,r) + exitRate(a) * th(a);
    if isfinite(c(ist))
        UN(ist,r) = UN(ist,r) + th(a) / c(ist);
    end
end
for ist = 1:M
    if sn.sched(ist) == SchedStrategy.INF
        UN(ist,:) = QN(ist,:);
    end
end
end
