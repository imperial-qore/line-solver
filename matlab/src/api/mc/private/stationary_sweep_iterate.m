function [p,flag,relres,iter,omega] = stationary_sweep_iterate(kind,Q,tol,maxiter,omega,p0)
% [P,FLAG,RELRES,ITER,OMEGA]=STATIONARY_SWEEP_ITERATE(KIND,Q,TOL,MAXITER,OMEGA,P0)
%
% Shared loop of the classical stationary solvers CTMC_POWER, CTMC_JACOBI,
% CTMC_GAUSSSEIDEL and CTMC_SOR (Stewart 1994, ch. 3; Haverkort 1998, sec.
% 15.1.3). KIND is 'power', 'jacobi', 'gaussseidel' or 'sor'.
%
% The loop is, for k = 0..MAXITER:
%   r = x*Q, RELRES = norm(r,1)/max|q_ii|   (x normalised to sum 1)
%   RELRES <= TOL  -> FLAG 0, return x
%   k == MAXITER   -> FLAG 1, return x
%   x <- sweep(x), renormalised to sum 1; ITER = k+1
% so ITER is the number of sweeps that produced the returned vector. A sweep
% whose sum is zero or non-finite stops with FLAG 4 and the last good iterate.
%
% Sweeps, with A = Q' split as A = D + L + U (diagonal, strict lower, strict
% upper) and x a column vector:
%   power        x <- x + (x'*Q)'/q, q = 1.1*max|q_ii| (as CTMC_UNIFORMIZATION)
%   jacobi       x <- -D\((L+U)*x)
%   gaussseidel  x <- -(D+L)\(U*x)
%   sor          x <- (D+omega*L)\(((1-omega)*D - omega*U)*x)
%
% SOR with OMEGA empty or <= 0 adapts the relaxation factor (Carre 1961; Young
% 1971, ch. 6). It starts at omega = 1 (Gauss-Seidel) and every ADAPT_EVERY
% sweeps estimates the SOR spectral radius as lambda = d_k/d_{k-1}, the ratio
% of the last two successive-iterate differences d_k = norm(x_k-x_{k-1},1).
% Young's relation lambda + omega - 1 = omega*mu*sqrt(lambda) then gives the
% Jacobi radius mu^2 = (lambda+omega-1)^2/(lambda*omega^2), and the optimum
% omega_opt = 2/(1+sqrt(1-mu^2)), capped at OMEGA_CAP. The factor only grows
% (a monotone scheme), and if RELRES ever exceeds DIVERGE_FACTOR times its
% value at the last change, omega is reset to 1 and adaptation stops. A fixed
% OMEGA must lie in (0,2).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ADAPT_EVERY = 10;
OMEGA_CAP = 1.95;
DIVERGE_FACTOR = 100;

n = size(Q,1);
Q = sparse(Q);
if isempty(p0)
    x = ones(n,1)/n;
else
    x = reshape(full(double(p0)),[],1);
    x = x/sum(x);
end
adaptive = strcmp(kind,'sor') && (isempty(omega) || omega <= 0);
if strcmp(kind,'sor')
    if adaptive
        omega = 1;
    elseif ~(omega > 0 && omega < 2)
        line_error(mfilename,'SOR relaxation factor omega must lie in (0,2), got %g.', omega);
    end
elseif strcmp(kind,'gaussseidel')
    omega = 1;
else
    omega = [];
end

dq = full(diag(Q));
qmax = max(abs(dq));
iter = 0;
if qmax == 0
    % No transitions: every distribution is stationary, P0 is returned as is
    p = x'; flag = 0; relres = 0;
    return
end
if ~strcmp(kind,'power') && any(dq == 0)
    % A state with zero outflow leaves the diagonal splitting undefined
    p = x'; flag = 2; relres = norm(x'*Q,1)/qmax;
    return
end

A = Q';
switch kind
    case 'power'
        q = 1.1*qmax;
    case 'jacobi'
        D = spdiags(dq,0,n,n);
        R = A - D;
    otherwise
        D = spdiags(dq,0,n,n);
        Lo = tril(A,-1);
        Up = triu(A,1);
end
frozen = false;
dPrev = NaN; dCur = NaN;
relresRef = [];
for k = 0:maxiter
    r = x'*Q;
    relres = norm(r,1)/qmax;
    if isempty(relresRef)
        relresRef = relres;
    end
    if relres <= tol
        flag = 0; p = x';
        return
    end
    if k == maxiter
        break
    end
    if adaptive && ~frozen && relres > DIVERGE_FACTOR*relresRef
        omega = 1; frozen = true;
    end
    switch kind
        case 'power'
            xn = x + r'/q;
        case 'jacobi'
            xn = -(R*x)./dq;
        otherwise
            xn = (D + omega*Lo) \ (((1-omega)*D - omega*Up)*x);
    end
    s = sum(xn);
    if ~isfinite(s) || s == 0 || any(~isfinite(xn))
        flag = 4; p = x';
        return
    end
    xn = xn/s;
    dPrev = dCur;
    dCur = norm(xn-x,1);
    x = xn;
    iter = k+1;
    if adaptive && ~frozen && mod(iter,ADAPT_EVERY) == 0 && dPrev > 0
        lambda = dCur/dPrev;
        if lambda > 0 && lambda < 1
            mu2 = (lambda+omega-1)^2/(lambda*omega^2);
            if mu2 >= 0 && mu2 < 1
                omegaNew = min(2/(1+sqrt(1-mu2)), OMEGA_CAP);
                if omegaNew > omega
                    omega = omegaNew;
                    relresRef = norm(x'*Q,1)/qmax;
                end
            end
        end
    end
end
flag = 1; p = x';
end
