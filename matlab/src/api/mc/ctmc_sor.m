function [p,flag,relres,iter,omega] = ctmc_sor(Q,tol,maxiter,omega,p0)
% [P,FLAG,RELRES,ITER,OMEGA]=CTMC_SOR(Q,TOL,MAXITER,OMEGA,P0)
%
% Stationary distribution of a CTMC by successive over-relaxation on
% Q'*x = 0 (Stewart 1994, sec. 3.2; Haverkort 1998, sec. 15.1.3). With
% Q' = D + L + U each sweep is
%   x <- (D + omega*L) \ (((1-omega)*D - omega*U)*x),
% renormalised to sum 1; omega = 1 is Gauss-Seidel.
%
% OMEGA: a fixed relaxation factor in (0,2), or empty / <= 0 (the default) for
% the adaptive choice. Adaptive SOR starts as Gauss-Seidel and every 10 sweeps
% estimates the SOR spectral radius lambda from the ratio of successive
% iterate differences, recovers the Jacobi radius mu from Young's relation
% mu^2 = (lambda+omega-1)^2/(lambda*omega^2), and moves omega up to
% 2/(1+sqrt(1-mu^2)) (Carre 1961; Young 1971), capped at 1.95. If the residual
% grows a hundredfold after a change, omega returns to 1 and stays there. The
% optimum formula is exact for consistently ordered matrices and a heuristic
% otherwise; the safeguard keeps it no worse than Gauss-Seidel. The OMEGA
% output is the factor in use when the iteration stopped.
%
% Periodic chains: as for CTMC_GAUSSSEIDEL.
%
% Q is an infinitesimal generator (rows sum to zero), dense or sparse. The
% stationary row vector P solves P*Q = 0, sum(P) = 1.
%
% Defaults: TOL=1e-12, MAXITER=10000, P0=ones(1,n)/n. RELRES is the scaled
% residual norm(P*Q,1)/max|q_ii| of the returned P, and TOL is tested against
% it, so the four classical solvers and the four codebases stop on one
% comparable quantity.
%
% FLAG: 0 converged, 1 MAXITER reached, 2 a state has zero outflow (diagonal
% splitting undefined, Jacobi/Gauss-Seidel/SOR only), 4 breakdown (a sweep
% summed to zero or to a non-finite value). ITER is the number of sweeps that
% produced P. Callers must check FLAG, as for CTMC_GMRES and CTMC_BICGSTAB.
%
% Reducible chains: with a single closed class the iteration converges to the
% unique stationary vector; with several closed classes the stationary vector
% is not unique and the iteration converges to the one reached from P0, the
% same non-uniqueness CTMC_GMRES and CTMC_BICGSTAB meet as a singular system.
% CTMC_SOLVE decomposes disconnected generators before calling any of them.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin<2 || isempty(tol), tol = 1e-12; end
if nargin<3 || isempty(maxiter), maxiter = 10000; end
if nargin<4, omega = []; end
if nargin<5, p0 = []; end
[p,flag,relres,iter,omega] = stationary_sweep_iterate('sor',Q,tol,maxiter,omega,p0);
end
