function [p,flag,relres,iter] = ctmc_jacobi(Q,tol,maxiter,p0)
% [P,FLAG,RELRES,ITER]=CTMC_JACOBI(Q,TOL,MAXITER,P0)
%
% Stationary distribution of a CTMC by the point Jacobi iteration on Q'*x = 0
% (Stewart 1994, sec. 3.2; Haverkort 1998, sec. 15.1.3). With Q' = D + L + U
% each sweep is x <- -D\((L+U)*x), renormalised to sum 1. Componentwise,
% x_j <- sum_{i~=j} x_i q_ij / |q_jj|, i.e. one step of the embedded jump chain
% weighted by the mean holding times.
%
% Periodic chains: the Jacobi iteration matrix is similar to the transition
% matrix of the embedded jump chain, so when that chain is periodic (every
% birth-death chain, every two-state chain) it has eigenvalues of modulus one
% besides the unit eigenvalue and the iteration oscillates instead of
% converging; it then stops with FLAG 1. Use CTMC_POWER, whose uniformised
% matrix carries self-loops, or CTMC_GAUSSSEIDEL in that case.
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
if nargin<4, p0 = []; end
[p,flag,relres,iter] = stationary_sweep_iterate('jacobi',Q,tol,maxiter,[],p0);
end
