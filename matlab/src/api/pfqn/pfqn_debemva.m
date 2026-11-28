%{
%{
 % @file pfqn_debemva.m
 % @brief debeMVA: MVA-based approximation of closed networks with finite (BAS) buffers.
%}
%}

function [X,Q,U,R,BT,z,theta,iter,converged]=pfqn_debemva(N,S,P,K,isdelay,tol,iter_max)
%{
%{
 % @brief debeMVA: MVA-based approximation of closed networks with finite (BAS) buffers.
 %
 % Implements debeMVA (Algorithms 1 and 2) of S. de Nitto Persone and
 % P. Di Lonardo, "Approximating finite resources: An approach based on MVA",
 % Performance Evaluation 131:1-21, 2019.
 %
 % Model: a closed single-class network of M stations. A queue is a single
 % exponential server with total capacity K(i) (jobs waiting plus the one in
 % service); a delay is an infinite server of any service distribution, never
 % full. Blocking is Blocking-After-Service with first-blocked-first-unblocked
 % release: a job completing at i whose next station j is full stays at i.
 %
 % The recursion is MVA on the population k = 1..N with the residence time
 % t(i) = S(i)*(z(i) + n(i,k-1)) + BT(i) at a queue and S(i) + BT(i)/k at a
 % delay. z(i), the "arrival job function", starts at 1 and BT(i), the blocking
 % time, at 0; both carry over from one population to the next.
 % At each population, Algorithm 2 first adjusts z and BT around the slowest
 % finite stations once k > K(j)+1. A pass then computes t, X and n and, for
 % every station j with n(j) > K(j)+tol, moves the share beta = 1-K(j)/k of
 % z(j) to each upstream station i that is a delay or is not full (weighted by
 % P(i,j)), and charges i the blocking time P(i,j)*S(j)*S(j)/(S(i)+S(j)).
 % A station whose queue fell below its value at k-1 is restored to it and the
 % difference is taken from its upstream stations in proportion to P(i,j).
 % Passes repeat until no capacity is exceeded.
 %
 % The default tol = 0 is the strict test of the paper, and is needed to
 % reproduce its tables to the printed digit. A finite capacity K(i) >= N can
 % never bind and is treated as Inf, so it does not compete for the slowest
 % finite station of Algorithm 2.
 %
 % Results follow the paper: a blocked job is counted at the station holding
 % it (the SOURCE), whereas LINE's CTMC/JMT/LDES count it at the full
 % destination. Q is the vector n after the last pass, including its
 % restoration step, so Q may differ from X.*R where that step acted.
 %
 % @fn pfqn_debemva(N, S, P, K, isdelay, tol, iter_max)
 % @param N Population (positive integer scalar).
 % @param S Mean service time per visit at each station (M x 1).
 % @param P Station routing matrix (M x M, row-stochastic, irreducible).
 % @param K Station capacity (M x 1, Inf for unbounded; ignored at delays).
 % @param isdelay True at infinite-server stations (M x 1, default all false).
 % @param tol Slack on the capacity test n(j) > K(j)+tol (default 0).
 % @param iter_max Maximum passes at one population (default 1e5).
 % @return X Throughput of each station (M x 1).
 % @return Q Mean number of jobs at each station, blocked jobs at the source (M x 1).
 % @return U Utilization X.*S, blocked time excluded (M x 1).
 % @return R Mean residence time per visit, blocking time included (M x 1).
 % @return BT Blocking time accumulated at each station (M x 1).
 % @return z Arrival job function at each station (M x 1).
 % @return theta Number of capacity violations corrected (the paper's theta).
 % @return iter Total number of passes over all populations.
 % @return converged False if a population exhausted iter_max passes.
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
    tol = 0;
end
if nargin<7 || isempty(iter_max)
    iter_max = 1e5;
end
if ~isscalar(N) || N<=0 || N~=floor(N) || ~isfinite(N)
    line_error('LINE:input:Argument',mfilename,'debeMVA requires a positive integer population N.');
end
if any(size(P)~=[M,M]) || numel(K)~=M || numel(isdelay)~=M
    line_error('LINE:input:Argument',mfilename,'debeMVA requires S, K and isdelay of length M and an M x M routing matrix P.');
end
if any(S<0) || any(~isfinite(S))
    line_error('LINE:input:Argument',mfilename,'debeMVA requires finite nonnegative service times.');
end
if any(K(~isdelay)<1)
    line_error('LINE:input:Argument',mfilename,'debeMVA requires every queue capacity K(i) to be at least 1.');
end
if any(P(:)<0) || any(abs(sum(P,2)-1)>1e-8)
    line_error('LINE:input:Argument',mfilename,'debeMVA requires a row-stochastic routing matrix P.');
end
reach = (P>0) | eye(M);
for h=1:ceil(log2(max(M,2)))+1
    reach = reach | (double(reach)*double(reach)>0);
end
if ~all(reach(:))
    line_error('LINE:input:Argument',mfilename,'debeMVA requires a routing matrix that is irreducible on the stations.');
end

B = K;
B(isdelay | B>=N) = Inf;
fin = isfinite(B);
% a directed cycle of finite stations holding N >= sum of their capacities
% can fill and block itself for good: min cycle weight by Floyd-Warshall
W = Inf(M,M);
for i=1:M
    for j=1:M
        if i~=j && P(i,j)>0 && fin(j)
            W(i,j) = B(j);
        end
    end
end
for h=1:M
    W = min(W, W(:,h) + W(h,:));
end
cyc = min(diag(W));
if N >= cyc
    line_error('LINE:unsupported:Structure',mfilename,sprintf(['debeMVA requires N below the total capacity %g of ' ...
        'every cycle of finite stations, to rule out a deadlock of the blocking network; N = %d.'], cyc, N));
end

% visit ratios e = e*P, normalized at station 1; every output is invariant to the scale
A = P' - eye(M);
A(1,:) = 0;
A(1,1) = 1;
b = zeros(M,1);
b(1) = 1;
e = A\b;

offd = P>0 & ~eye(M);
nd = sum(P>0,2);           % number of destinations, self-loop included
if any(fin)
    slow = find(fin & S==max(S(fin)))';
else
    slow = [];
end
nu = @(i,j) S(j)/(S(j)+S(i));

z = ones(M,1);
BT = zeros(M,1);
n = zeros(M,1);
first = false(M,1);
theta = 0;
iter = 0;
converged = true;
for k=1:N
    nprev = n;
    beta = zeros(M,1);
    beta(B<k) = 1 - B(B<k)/k;
    % Algorithm 2: initialization around the slowest finite stations
    for j=slow
        if k > B(j)+1 && ~first(j)
            first(j) = true;
            for i=find(offd(:,j))'
                z(i) = z(i) + P(i,j)*z(j)*beta(j);
                BT(i) = BT(i) + P(i,j)*S(j)*nu(i,j);
            end
            z(j) = z(j) - z(j)*beta(j);
        end
    end
    for j=slow
        if k > B(j)+1
            for i=find(offd(:,j))'
                if nd(i) > 1
                    for l=find(P(i,:)>0)
                        if l~=j
                            z(l) = z(l) + z(i)*beta(j)*P(i,l);
                        end
                    end
                    z(i) = z(i) - z(i)*beta(j);
                end
            end
        end
    end
    % Algorithm 1: passes until no capacity is exceeded
    passes = 0;
    while true
        passes = passes + 1;
        iter = iter + 1;
        t = S.*(z + nprev) + BT;
        t(isdelay) = S(isdelay) + BT(isdelay)/k;
        X = k*e/(e'*t);
        n = t.*X;
        rep = false;
        for j=1:M
            if n(j) > B(j) + tol
                rep = true;
                theta = theta + 1;
                for i=find(offd(:,j))'
                    if isdelay(i) || n(i) < B(i)
                        z(i) = z(i) + P(i,j)*z(j)*beta(j);
                        BT(i) = BT(i) + P(i,j)*S(j)*nu(i,j);
                    end
                end
                z(j) = z(j) - z(j)*beta(j);
            elseif n(j) < nprev(j)
                d = nprev(j) - n(j);
                n(j) = nprev(j);
                up = find(offd(:,j))';
                den = sum(P(up,j));
                if den > 0
                    for i=up
                        n(i) = n(i) - P(i,j)*d/den;
                    end
                end
            end
        end
        if ~rep
            break
        end
        if passes >= iter_max
            converged = false;
            break
        end
    end
end
Q = n;
R = t;
U = X.*S;
end
