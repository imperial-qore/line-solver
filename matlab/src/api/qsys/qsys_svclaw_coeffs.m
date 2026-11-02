function [cn, Smean] = qsys_svclaw_coeffs(svc, theta, tol, nmaxCap)
% [CN, SMEAN] = QSYS_SVCLAW_COEFFS(SVC, THETA, TOL, NMAXCAP)
%
% Uniformization coefficients of a service-time descriptor, shared by the
% qsys functions that take the law exactly rather than as a PH fit
% (QSYS_MAPG1K, QSYS_MGCK_SYNC). SVC is the descriptor documented in
% QSYS_MAPG1K ('gamma', 'det', 'ph', 'density'). For any matrix M with
% I + M/THETA nonnegative, E[exp(M*S)] = sum_n CN(n+1)*(I+M/THETA)^n.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

% c_n = E[exp(-theta*S)*(theta*S)^n/n!] for n = 0..nmax, and the mean S.
% sum_{n>=0} c_n = E[exp(-theta*S)*exp(theta*S)] = 1 exactly, which both
% sets the truncation order and certifies it.
if ~isfield(svc, 'type')
    line_error(mfilename, 'Service descriptor must have a ''type'' field.');
end
Smean = i_svcmean(svc);
switch lower(svc.type)
    case 'gamma'
        al = svc.alpha; th = svc.theta;
        fn = @(nn) exp(nn*log(theta*th) - gammaln(nn+1) + gammaln(al+nn) ...
            - gammaln(al) - (al+nn)*log1p(th*theta));
    case 'det'
        d = svc.d;
        fn = @(nn) exp(-theta*d + nn*log(theta*d) - gammaln(nn+1));
    case 'ph'
        alv = svc.alpha(:).'; T = svc.T;
        tv = -T*ones(size(T,1), 1);
        % c_n = theta^n * alpha * (theta*I-T)^{-(n+1)} * t
        Minv = inv(theta*eye(size(T)) - T);
        fn = @(nn) i_phblk(nn, alv, Minv, tv, theta);
    case 'density'
        if isfield(svc, 'tmax'); tmax = svc.tmax; else; tmax = Inf; end
        fn = @(nn) i_cquad(svc.pdf, theta, nn, tmax);
    otherwise
        line_error('LINE:unsupported:Distribution', mfilename, sprintf('Unsupported service type ''%s''.', svc.type));
end
cn = i_grow(fn, tol, nmaxCap, i_guess(theta*Smean, nmaxCap));
if abs(1 - sum(cn)) > 1e-6
    line_warning(mfilename, sprintf(['Uniformization series truncated at n=%d with ' ...
        'residual %g; increase ''nmax''.'], numel(cn)-1, abs(1 - sum(cn))));
end
end

% -------------------------------------------------------------------------
function Smean = i_svcmean(svc)
% Mean service time S of the descriptor.
switch lower(svc.type)
    case 'gamma'
        Smean = svc.alpha*svc.theta;
    case 'det'
        Smean = svc.d;
    case 'ph'
        Smean = -svc.alpha(:).'*(svc.T\ones(size(svc.T,1),1));
    case 'density'
        if isfield(svc, 'tmax'); tmax = svc.tmax; else; tmax = Inf; end
        Smean = i_dquad(@(x) x, svc.pdf, tmax);
    otherwise
        line_error('LINE:unsupported:Distribution', mfilename, sprintf('Unsupported service type ''%s''.', svc.type));
end
end

% -------------------------------------------------------------------------
function cn = i_grow(fn, tol, cap, n0)
% Build c_0..c_N in blocks, stopping when the series sums to 1 within tol or
% when a whole block adds nothing in floating point, i.e. the representable
% series is exhausted. The second criterion terminates paths whose terms are
% known only to quadrature accuracy, where the first can never be met.
cn = fn((0:n0).');
while numel(cn) < cap
    if abs(1 - sum(cn)) <= tol
        break
    end
    n = numel(cn);
    add = fn((n:min(cap-1, n + 63)).');
    cn = [cn; add];
    if sum(add) <= eps*sum(cn)
        break
    end
end
cn = cn(:);
end

% -------------------------------------------------------------------------
function v = i_phblk(nn, alv, Minv, tv, theta)
v = zeros(numel(nn), 1);
for i = 1:numel(nn)
    v(i) = theta^nn(i)*(alv*(Minv^(nn(i)+1))*tv);
end
end

% -------------------------------------------------------------------------
function v = i_cquad(pdf, theta, nn, tmax)
v = zeros(numel(nn), 1);
for i = 1:numel(nn)
    n = nn(i);
    v(i) = i_dquad(@(x) exp(-theta*x + n*log(theta*x) - gammaln(n+1)), pdf, tmax);
end
end

% -------------------------------------------------------------------------
function v = i_dquad(w, pdf, tmax)
% E[w(S)] for a service law given by a density, under the substitution
% x = exp(u). An integrable density may diverge at the origin (the gamma
% density behaves as x^(alpha-1), i.e. x^(-0.75) at the CV=2 shape used in
% [1]), which caps adaptive quadrature on [0,tmax] at a few digits. The
% Jacobian exp(u) turns x^(alpha-1)dx into exp(alpha*u)du, which decays
% smoothly as u -> -Inf for any alpha > 0, so the singularity disappears
% rather than being resolved.
%
% The transformed integrand tends to 0 at both ends: w is bounded and
% integrability of pdf forces x*pdf(x) -> 0 as x -> 0 and as x -> Inf. In
% floating point those limits are reached as 0*Inf, since exp(u) underflows
% while pdf(exp(u)) overflows, so the NaN produced there is an artifact of
% the substitution and is replaced by the analytic limit.
if isfinite(tmax)
    ulim = log(tmax);
else
    ulim = Inf;
end
v = integral(@(u) i_finite(w(exp(u)).*pdf(exp(u)).*exp(u)), -Inf, ulim, ...
    'AbsTol', 1e-300, 'RelTol', 1e-13);
end

% -------------------------------------------------------------------------
function y = i_finite(y)
y(~isfinite(y)) = 0;
end

% -------------------------------------------------------------------------
function n = i_guess(m, cap)
% Initial uniformization order: mean plus a generous deviation allowance.
n = min(cap, max(32, ceil(m + 10*sqrt(max(m, 1)) + 32)));
end
