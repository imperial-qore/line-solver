function W=polling_qsys_klimited(arvMAPs,svcMAPs,switchMAPs,K)
% W=polling_qsys_klimited(arvMAPs,svcMAPs,switchMAPs,K)
%
% Approximate mean waiting time of a cyclic polling system with open
% arrivals in which queue i is served K_i-limited: a visit ends after K_i
% services or when the queue empties, whichever comes first (arrivals during
% the visit are eligible, as in SolverCTMC's KLIMITED discipline).
%
% K is a scalar (the same limit at every queue) or a vector with one positive
% integer per queue. The approximation is Fuhrmann's bound for symmetric
% k-limited systems (Haverkort, eq. 9.27; Takagi 1988, eq. 27),
%
%   E[W_i] + b_i = (1-rho) / (1 - rho - lambda_i*R/K_i) * (E[W_i^E] + b_i),
%
% applied queue by queue, where E[W_i^E] is the EXACT exhaustive mean waiting
% time of the same system (polling_qsys_exhaustive) and R the mean total
% switchover time per cycle. In the symmetric case it is exact for K=1
% (Takagi eq. 25) and as K grows to infinity (Takagi eq. 14), and so tight in
% between that Haverkort recommends it as an approximation. For an
% asymmetric system it is the same queue-by-queue scaling; polling_qsys_1limited
% (Boxma-Meister) remains the dedicated approximation for K=1.
%
% Stability requires rho + lambda_i*R/K_i < 1 at every queue.
%
% Each entry of arvMAPs, svcMAPs and switchMAPs may also be a numeric moment
% vector instead of a MAP: lambda_i, [E[S_i] E[S_i^2]] and [E[R_i] Var[R_i]]
% respectively (see private/polling_moments.m).
%
% Example:
% W=polling_qsys_klimited({map_exponential(1/0.3),map_exponential(1/0.3)},{map_exponential(1),map_exponential(1)},{map_exponential(1),map_exponential(1)},2)

n = length(arvMAPs);
if isscalar(K)
    K = K*ones(1,n);
end
K = K(:)';
if numel(K) ~= n || any(K < 1) || any(K ~= round(K))
    line_error('LINE:input:Argument', mfilename, 'K must be a positive integer, or one positive integer per queue.');
end
[lambda,b] = polling_moments(arvMAPs,svcMAPs,switchMAPs);
[~,~,~,r1] = polling_moments(arvMAPs,svcMAPs,switchMAPs);
rho = sum(lambda.*b);
R = sum(r1);
den = 1 - rho - lambda.*R./K;
if any(den <= 0)
    line_error('LINE:numerical:Instability', mfilename, 'The k-limited polling system is unstable: rho + lambda_i*R/K_i >= 1 at some queue.');
end
WE = polling_qsys_exhaustive(arvMAPs,svcMAPs,switchMAPs);
W = (1-rho)./den .* (WE + b) - b;
end
