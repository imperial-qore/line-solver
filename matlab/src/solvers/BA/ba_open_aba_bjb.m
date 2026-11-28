function [Q,U,R,T,C,X] = ba_open_aba_bjb(sn, method)
% [Q,U,R,T,C,X] = BA_OPEN_ABA_BJB(SN, METHOD)
%
% Asymptotic (ABA) and balanced job (BJB) bounds for a single-class OPEN
% (transaction) workload, Lazowska et al. (1984), Tables 5.1 and 5.2; the
% balanced bounds are Zahorjan et al. (1982).
%
% With arrival rate lambda, queueing-station demands D_k = V_k/mu_k, their sum
% D, their maximum Dmax and the mean Davg = D/K+ over the K+ stations with
% positive demand:
%
%   throughput   X = lambda, exact, for lambda < 1/Dmax (lambda_sat = 1/Dmax)
%   ABA          R >= D, and no finite pessimistic bound exists
%   BJB          D/(1-lambda*Davg) <= R <= D/(1-lambda*Dmax)
%
% The BJB pair follows from R = sum_k D_k/(1-lambda*D_k) on a separable
% single-server network: each term is at most D_k/(1-lambda*Dmax), and
% x/(1-lambda*x) is convex, so Jensen over the K+ loaded stations gives the
% balanced lower bound. Delay stations add their demand Z to both sides.
%
% Per station, T = lambda*V and U = lambda*D are exact on both sides. The
% per-visit residence time is bracketed by 1/mu <= R_k <= (1/mu)/(1-lambda*Dmax)
% under BJB (the balanced lower bound holds for the sum, not station by
% station, so the per-station lower side stays the ABA one), and by
% 1/mu <= R_k <= Inf under ABA. C is the system response time.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

M = sn.nstations;
Q = zeros(M,1); U = zeros(M,1); R = zeros(M,1); T = zeros(M,1);

isSource = false(M,1);
for i = 1:M
    isSource(i) = (sn.nodetype(sn.stationToNode(i)) == NodeType.Source);
end
src = find(isSource, 1);
if isempty(src)
    line_error('LINE:unsupported:ClosedClass', mfilename, sprintf(['Method ''%s'' on an open ' ...
        'network needs a Source station.'], method));
end
lambda = sn.rates(src, 1);

Vsf = sn.visits{1}(:);
V = Vsf(sn.stationToStateful(1:M));
V(isSource) = 0;
isInf = (sn.sched(:) == SchedStrategy.INF) & ~isSource;
isQ = ~isInf & ~isSource;
S = zeros(M,1);
S(~isSource) = 1 ./ sn.rates(~isSource, 1);
S(~isfinite(S)) = 0;
Dk = V .* S;

Z = sum(Dk(isInf));
Dq = sum(Dk(isQ));
Dmax = max([Dk(isQ); 0]);
Kplus = sum(Dk(isQ) > 0);

if lambda * Dmax >= 1
    line_error('LINE:numerical:Instability', mfilename, sprintf(['Method ''%s'': the open ' ...
        'workload saturates the bottleneck (lambda*Dmax = %.4g >= 1, lambda_sat = 1/Dmax = %.4g), ' ...
        'so no finite response-time bound exists.'], method, lambda * Dmax, 1/Dmax));
end

T(~isSource) = lambda * V(~isSource);
T(src) = lambda;
U(isQ) = lambda * Dk(isQ);
X = lambda;

R(isInf) = S(isInf);
switch method
    case 'aba.lower'
        R(isQ) = S(isQ);
        C = Z + Dq;
    case 'aba.upper'
        R(isQ) = Inf;
        C = Inf;
    case 'bjb.lower'
        R(isQ) = S(isQ);
        if Kplus > 0
            C = Z + Dq / (1 - lambda * Dq / Kplus);
        else
            C = Z;
        end
    case 'bjb.upper'
        R(isQ) = S(isQ) / (1 - lambda * Dmax);
        C = Z + Dq / (1 - lambda * Dmax);
    otherwise
        line_error('LINE:unsupported:Method', mfilename, sprintf(['Method ''%s'' has no ' ...
            'open-network form.'], method));
end
% a station the class never visits holds nothing, whatever its bound on R
Q = T .* R;
Q(T == 0) = 0;
R(T == 0 & ~isSource) = 0;
U(isInf) = Q(isInf);
end
