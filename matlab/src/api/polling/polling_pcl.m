function [lhsw,rhs,pcl]=polling_pcl(arvMAPs,svcMAPs,switchMAPs,disc)
% [LHSW,RHS,PCL]=POLLING_PCL(ARVMAPS,SVCMAPS,SWITCHMAPS,DISC)
%
% Pseudo-conservation law of a cyclic polling system with Poisson arrivals
% (Boxma and Groenendijk 1987; Takagi, ACM Computing Surveys, Vol. 20, No. 1,
% March 1988, eq (10)). The law is exact for any mix of exhaustive, gated,
% 1-limited and decrementing queues and reads
%
%    SUM_i LHSW(i) * E[W_i] = RHS
%
% where E[W_i] is the mean waiting time (excluding service) of queue i.
%
% DISC is a cell array (or a single PollingType id applied to all queues) of
% per-queue disciplines: PollingType.EXHAUSTIVE, PollingType.GATED,
% PollingType.KLIMITED with K=1 (1-limited), PollingType.GLIMITED with K=1
% (identical to 1-limited) and PollingType.DECREMENTING. Limited service with
% K>1 has no pseudo-conservation law of this form and is refused.
% A disc entry may also be the character 'E','G','L' or 'D'.
%
% Weights LHSW(i):  E,G: rho_i;  L: rho_i*(1-lambda_i*R/(1-rho));
%                   D: rho_i*(1-lambda_i*(1-rho_i)*R/(1-rho)).
%
% PCL is RHS/SUM(LHSW), the workload-weighted mean waiting time when all
% weights are rho_i. A candidate solution W can be checked by
% abs(LHSW*W(:)-RHS).
%
% Each entry of arvMAPs, svcMAPs and switchMAPs may also be a numeric moment
% vector instead of a MAP: lambda_i, [E[S_i] E[S_i^2]] and [E[R_i] Var[R_i]]
% respectively (see private/polling_moments.m).
%
% Example:
% [w,r]=polling_pcl({0.2,0.3},{[1 2],[0.5 0.5]},{[0.3 0.09],[0.5 0.25]},PollingType.EXHAUSTIVE)

n = length(arvMAPs);
[lambda,b,b2,r1,delta2] = polling_moments(arvMAPs,svcMAPs,switchMAPs);
code = polling_pcl_codes(disc,n);
[lhsw,rhs] = polling_pcl_terms(lambda,b,b2,r1,delta2,code);
pcl = rhs/sum(lhsw);
end
