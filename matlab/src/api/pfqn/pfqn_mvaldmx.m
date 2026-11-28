%{
%{
 % @file pfqn_mvaldmx.m
 % @brief Load-dependent MVA for mixed open/closed networks with limited load dependence.
%}
%}

%{
%{
 % @brief Load-dependent MVA for mixed open/closed networks with limited load dependence.
 % @fn pfqn_mvaldmx(lambda, D, N, Z, mu, S)
 % @param lambda Arrival rate vector.
 % @param D Service demand matrix.
 % @param N Population vector.
 % @param Z Think time vector.
 % @param mu Load-dependent rate matrix.
 % @param S Number of servers per station.
 % @return XN System throughput.
 % @return QN Mean queue lengths.
 % @return UN Utilization.
 % @return CN Cycle times.
 % @return lGN Logarithm of normalizing constant.
 % @return Pc Marginal queue-length probabilities.
%}
%}
function [XN,QN,UN,CN,lGN,Pc] = pfqn_mvaldmx(lambda,D,N,Z,mu,S)
% [XN,QN,UN,CN,lGN,Pc] = PFQN_MVALDMX(LAMBDA,D,N,Z,MU,S)

if nargin<5
    mu=ones(size(D,1),sum(N(isfinite(N))));
    S=ones(size(D,1),1);
end
if size(mu,2) < sum(N(isfinite(N)))
    line_error(mfilename,'MVALDMX requires to specify the load-dependent rates with one job more than the maximum closed population.');
end
if any(N(find(lambda))>0 & isfinite(N(find(lambda))))
    line_error(mfilename,'Arrival rate cannot be specified on closed classes.');
end
[M,R] = size(D);
openClasses = find(isinf(N));
closedClasses = setdiff(1:length(N), openClasses);

XN = zeros(1,R);
UN = zeros(M,R);
CN = zeros(M,R);
QN = zeros(M,R);
lGN = 0;
mu = [mu, mu(:,size(mu,2))]; % we need up to sum(N)+1, but there is limited load dep
[EC,E,Eprime,Lo] = pfqn_ldmx_ec(lambda,D,mu);
C = length(closedClasses); % number of closed classes
Dc = D(:,closedClasses);
Nc = N(closedClasses);
Zc = Z(closedClasses);
prods = zeros(1,C); % needed for fast hashing
for r=1:C
    prods(r)=prod(Nc(1:r-1)+1);
end
% Start at nc=(0,...,0)
nvec = pprod(Nc);
% Initialize Pc
Pc = zeros(M,1+sum(Nc),prod(1+Nc));
x = zeros(C,prod(1+Nc));
w = zeros(M,C,prod(1+Nc));
for ist=1:M
    Pc(ist, 1 + 0, hashpop(nvec,Nc,C,prods)) = 1.0;
end
u = zeros(M,C);
% Population recursion
while nvec>=0
    hnvec = hashpop(nvec,Nc,C,prods);
    nc = sum(nvec);
    for ist=1:M
        for c=1:C
            if nvec(c)>0
                hnvec_c = hashpop(oner(nvec,c),Nc,C,prods);
                % Compute mean residence times
                for n=1:nc
                    w(ist,c,hnvec) = w(ist,c,hnvec) + Dc(ist,c) * n * EC(ist,n) * Pc(ist, 1+(n-1), hnvec_c);
                end
            end
        end
    end
    % Compute tput
    for c=1:C
        x(c,hnvec) = nvec(c) / (Zc(c)+sum(w(1:M,c,hnvec)));
    end
    for ist=1:M
        for n=1:nc
            for c=1:C
                if nvec(c)>0
                    hnvec_c = hashpop(oner(nvec,c),Nc,C,prods);
                    Pc(ist, 1 + n, hnvec) = Pc(ist, 1 + n, hnvec) + Dc(ist,c) * EC(ist,n) * x(c,hnvec) * Pc(ist, 1+(n-1), hnvec_c);
                end
            end
        end
        Pc(ist, 1 + 0, hnvec) = max(eps,1-sum(Pc(ist, 1 + (1:nc), hnvec)));
    end
    
    % Accumulate the closed-conditional log normalizing constant along the
    % canonical lattice path (fill class 1, then class 2, ...). On that path
    % G(nvec)/G(nvec-e_c) = 1/x(c,nvec), so lG += log x(c,nvec). The reference
    % throughput x(c,hnvec) is the one just computed for the current nvec.
    last_nnz_vec = find(nvec>0, 1, 'last' );
    if ~isempty(last_nnz_vec)
        last_nnz = last_nnz_vec(1);
        if sum(nvec(1:last_nnz-1)) == sum(Nc(1:last_nnz-1)) && sum(nvec((last_nnz+1):C))==0
            xref = x(last_nnz,hnvec);
            if xref>0
                lGN = lGN - log(xref);
            end
        end
    end

    nvec = pprod(nvec, Nc);
end

% compute performance indexes at Nc for closed classes
hnvec = hashpop(Nc,Nc,C,prods);
for c=1:C
    hnvec_c = hashpop(oner(Nc,c),Nc,C,prods);
    for ist=1:M
        u(ist,c) = 0;
        for n=1:sum(Nc) % closed class utilization
            u(ist,c) = u(ist,c) + Dc(ist,c) * x(c,hnvec) * Eprime(ist,1+n-1) / E(ist,1+n-1) * Pc(ist, 1+n-1, hnvec_c);
        end
    end
end

% Throughput
XN(closedClasses) = x(1:C,hnvec);
% Utilization
UN(1:M,closedClasses) = u(1:M,1:C);
% Response time
CN(1:M,closedClasses) = w(1:M,1:C,hnvec);
% Queue-length
QN(1:M,closedClasses) = repmat(XN(closedClasses),M,1) .* CN(1:M,closedClasses);

% Compute performance indexes at Nc for open classes
for ridx=1:length(openClasses)
    r = openClasses(ridx);
    % Throughput
    XN(r) = lambda(r);
    for ist=1:M
        % Queue-length
        QN(ist,r) = 0;   
        for n=0:sum(Nc)             
            QN(ist,r) = QN(ist,r) + lambda(r) * D(ist,r) * (n+1) * EC(ist,n+1) * Pc(ist, 1+n, hnvec);
        end
        % Response time
        CN(ist,r) = QN(ist,r) / lambda(r);
        % Utilization - the formula from Bruell-Balbo-Ashfari does not
        % match simulation, this appears to be simly lambda_r*D_{ir}
        UN(ist,r) = 0;
        for n=0:sum(Nc)
            UN(ist,r) = UN(ist,r) + lambda(r) * Eprime(ist,1+n+1) / E(ist,1+n+1) * Pc(ist, 1+n, hnvec);
        end
    end
end

% A station whose open load reaches its peak service rate, Lo(ist) >=
% mu(ist,end), is unstable: the series behind E diverges there (it converges
% only for Lo*C(ist,b) < 1) and the finite values computed above are not a
% solution. As in the solver-level saturation rule (NetworkSolver.getAvg),
% the open classes it serves get an infinite queue and response time; the
% utilization is the offered load over the peak rate, uncapped.
for ist=1:M
    if Lo(ist) >= mu(ist,end)
        for ridx=1:length(openClasses)
            r = openClasses(ridx);
            if D(ist,r) > 0
                QN(ist,r) = Inf;
                CN(ist,r) = Inf;
                UN(ist,r) = lambda(r) * D(ist,r) / mu(ist,end);
            end
        end
    end
end

Pc = Pc(1:M,:,hnvec);
end
