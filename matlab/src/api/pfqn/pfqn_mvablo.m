%{
%{
 % @file pfqn_mvablo.m
 % @brief MVABLO: approximate MVA for closed networks with Blocking-After-Service (BAS).
%}
%}

function [X,Q,U,R,BT,iter,converged]=pfqn_mvablo(N,S,P,K,isdelay,tol,iter_max)
%{
%{
 % @brief MVABLO: approximate MVA for closed networks with Blocking-After-Service (BAS).
 %
 % Implements the MVABLO algorithm of I. F. Akyildiz, "Mean Value Analysis
 % for Blocking Queueing Networks", IEEE TSE 14(4):418-428, 1988 (Sec. III-IV).
 %
 % Model: a closed single-class network of M stations with exponential
 % service. A queue is a single server with total capacity K(i) (jobs waiting
 % plus the one in service). Blocking is Blocking-After-Service (BAS): a job
 % completing service at j whose next station i is full stays at j, and j's
 % server stops, until i releases a job.
 % Delay (infinite-server) stations are a LINE extension the paper does not
 % cover: they have no queueing term and are never full, but can be blocked.
 %
 % The population recursion is exact MVA until a mean queue length exceeds
 % its capacity, Q(i) > K(i) + tol. The pass is then repeated with station i
 % marked full (its arriving job's own "+1" term is dropped, eq. 15) and each
 % upstream station j charged the blocking time S(i)*P(j,i)*e(j)/e(i)
 % (eq. 14, mean residual of the exponential service at i). Passes repeat
 % until no capacity is exceeded. The full marks and blocking times carry
 % over to the next population, as in the paper's algorithm summary.
 %
 % Results follow the paper, so a blocked job is counted at the station
 % holding it (the SOURCE), whereas LINE's CTMC/JMT/LDES count it at the
 % full destination.
 %
 % @fn pfqn_mvablo(N, S, P, K, isdelay, tol, iter_max)
 % @param N Population (positive integer scalar).
 % @param S Mean service time per visit at each station (M x 1).
 % @param P Station routing matrix (M x M, row-stochastic, irreducible).
 % @param K Station capacity (M x 1, Inf for unbounded; ignored at delays).
 % @param isdelay True at infinite-server stations (M x 1, default all false).
 % @param tol Slack on the capacity test Q(i) > K(i)+tol (default 1e-4).
 % @param iter_max Maximum passes at one population (default 1000).
 % @return X Throughput of each station (M x 1).
 % @return Q Mean number of jobs at each station, blocked jobs at the source (M x 1).
 % @return U Utilization X.*S, blocked time excluded (M x 1).
 % @return R Mean residence time per visit, blocking time included (M x 1).
 % @return BT Per-visit blocking time BT(j,i) at station j caused by a full station i (M x M).
 % @return iter Total number of passes over all populations.
 % @return converged False if a population exhausted iter_max passes (the paper's deadlock outcome).
%}
%}
S = S(:);
K = K(:);
M = numel(S);
if nargin<5 || isempty(isdelay)
    isdelay = false(M,1);
end
isdelay = logical(isdelay(:));
if nargin<6 || isempty(tol)
    tol = 1e-4;
end
if nargin<7 || isempty(iter_max)
    iter_max = 1000;
end
if ~isscalar(N) || N<=0 || N~=floor(N) || ~isfinite(N)
    line_error('LINE:input:Argument',mfilename,'MVABLO requires a positive integer population N.');
end
if any(size(P)~=[M,M]) || numel(K)~=M || numel(isdelay)~=M
    line_error('LINE:input:Argument',mfilename,'MVABLO requires S, K and isdelay of length M and an M x M routing matrix P.');
end
if any(S<0) || any(~isfinite(S))
    line_error('LINE:input:Argument',mfilename,'MVABLO requires finite nonnegative service times.');
end
if any(K(~isdelay)<1)
    line_error('LINE:input:Argument',mfilename,'MVABLO requires every queue capacity K(i) to be at least 1.');
end
if any(P(:)<0) || any(abs(sum(P,2)-1)>1e-8)
    line_error('LINE:input:Argument',mfilename,'MVABLO requires a row-stochastic routing matrix P.');
end
reach = (P>0) | eye(M);
for h=1:ceil(log2(max(M,2)))+1
    reach = reach | (double(reach)*double(reach)>0);
end
if ~all(reach(:))
    line_error('LINE:input:Argument',mfilename,'MVABLO requires a routing matrix that is irreducible on the stations.');
end
if ~any(isdelay) && N>=sum(K)
    line_error('LINE:unsupported:Structure',mfilename,sprintf(['MVABLO requires N < sum(K) = %g to rule out a deadlock ' ...
        'of the blocking network; N = %d.'], sum(K), N));
end

% visit ratios e = e*P, normalized at station 1; every output is invariant to the scale
A = P' - eye(M);
A(1,:) = 0;
A(1,1) = 1;
b = zeros(M,1);
b(1) = 1;
e = A\b;

Q = zeros(M,1);
z = ones(M,1);
BT = zeros(M,M);
iter = 0;
converged = true;
for k=1:N
    Qprev = Q;
    passes = 0;
    while true
        passes = passes + 1;
        iter = iter + 1;
        R = S.*(z + Qprev) + sum(BT,2);
        R(isdelay) = S(isdelay) + sum(BT(isdelay,:),2);
        lambda = k / (e'*R);
        Q = e.*lambda.*R;
        full = find(~isdelay & Q > K + tol);
        if isempty(full)
            break
        end
        if passes >= iter_max
            converged = false;
            break
        end
        for i = full(:)'
            z(i) = 0;
            for j=1:M
                if j~=i && P(j,i)>0
                    BT(j,i) = BT(j,i) + S(i)*P(j,i)*e(j)/e(i);
                end
            end
        end
    end
end
X = e.*lambda;
U = X.*S;
end
