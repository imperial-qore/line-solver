%{
%{
 % @file pfqn_oqnrc.m
 % @brief Approximate MVA for open queueing networks with restricted capacity (OQN-RC).
%}
%}

function [Q,T,U,R,X,Qext,Ploss,iter]=pfqn_oqnrc(lambda,A,S,SCV,nservers,isps,pool,Ncap,waitq,tol,iter_max)
%{
%{
 % @brief Approximate MVA for open queueing networks with restricted capacity (OQN-RC).
 %
 % Implements the method of R. Buitenhek, G.-J. van Houtum, H. Zijm,
 % "Approximate MVA algorithms for open queueing networks with restricted
 % capacity", University of Twente, 1997 (Cases 1-5).
 %
 % Model: an open network whose inner system holds at most N_g jobs of the
 % classes in token pool g (N_g tokens). A job arriving to a full pool either
 % waits in an external FIFO queue until a token frees (waitq = true, the
 % paper's model) or is lost (waitq = false). One pool holding every class is
 % a global cap (paper Cases 1-4); one pool per class is a per-class cap
 % (Case 5); a partition of the classes into pools is the hybrid Case 6.
 %
 % Method: the tokens of pool g form a closed chain through the inner
 % stations and a synchronization station M+g. The synchronization station is
 % replaced by a load-dependent exponential server with rate nu(n) = lambda_g
 % for n >= 2 free tokens and nu(1) = lambda_g/q_g, q_g = 1 - lambda_g /
 % TH_g^C(N_g), where TH_g^C(k) is the chain-g throughput of the complement
 % network (synchronization station g removed, chain g closed with k tokens).
 % With waitq = false a job never waits for a token, so q_g = 1. The resulting
 % closed network is solved by the approximate MVA recursion of the paper's
 % Appendix (A.2-A.4): FCFS stations with c servers use the residual-life
 % term with the second moment of the service time (SCV), PS stations the
 % exact load-dependent form, INF stations a pure delay. Classes sharing a
 % pool are aggregated into one chain with constant class mix. With several
 % pools q_g is iterated to a fixed point. The external queue of pool g is the
 % birth-death process with birth rate lambda_g and death rate
 % TH_g^C(min(K,N_g)).
 %
 % The recursion is exact MVA for exponential single-class FCFS stations with
 % class-independent rates and for PS and INF stations; the waitq = false case
 % is then exact, and the waitq = true case is the paper's approximation.
 %
 % @fn pfqn_oqnrc(lambda, A, S, SCV, nservers, isps, pool, Ncap, waitq, tol, iter_max)
 % @param lambda External arrival rate of each class (1 x R).
 % @param A Arrival rate of class r at station m, lambda times visits (M x R).
 % @param S Mean service time of class r at station m (M x R).
 % @param SCV Squared coefficient of variation of the service time (M x R).
 % @param nservers Servers at each station, Inf at a delay (M x 1).
 % @param isps True at processor-sharing stations (M x 1).
 % @param pool Token pool of each class, integers 1..G (1 x R).
 % @param Ncap Tokens of each pool (1 x G, positive integers).
 % @param waitq True: blocked arrivals wait (paper); false: they are lost.
 % @param tol Tolerance of the multi-pool fixed point (default 1e-8).
 % @param iter_max Maximum fixed-point iterations (default 1000).
 % @return Q Mean number of class-r jobs at station m, inner system only (M x R).
 % @return T Throughput of class r at station m (M x R).
 % @return U Utilization per server (M x R; mean busy servers at a delay).
 % @return R Residence time per visit, Q./T (M x R).
 % @return X Carried throughput of each class (1 x R).
 % @return Qext Mean number of class-r jobs waiting outside the region (1 x R).
 % @return Ploss Probability that a class-r arrival is lost (1 x R).
 % @return iter Fixed-point iterations performed.
%}
%}
if nargin < 10 || isempty(tol)
    tol = 1e-8;
end
if nargin < 11 || isempty(iter_max)
    iter_max = 1000;
end
lambda = lambda(:)';
pool = pool(:)';
Ncap = Ncap(:)';
nservers = nservers(:);
isps = logical(isps(:));
[M,Rn] = size(A);
G = numel(Ncap);
if any(Ncap < 1) || any(Ncap ~= round(Ncap))
    line_error('LINE:input:Argument', mfilename, 'Every token pool needs a positive integer number of tokens.');
end
lam = zeros(1,G);
for g = 1:G
    lam(g) = sum(lambda(pool == g));
end
if any(lam <= 0)
    line_error('LINE:input:Argument', mfilename, 'Every token pool needs a positive arrival rate.');
end

% chain (pool) aggregation with a constant class mix
isdelay = isinf(nservers);
D = zeros(M,G); V = zeros(M,G); ES = zeros(M,G); ESrem = zeros(M,G);
for g = 1:G
    cls = find(pool == g);
    for m = 1:M
        a = A(m,cls);
        if sum(a) <= 0
            continue
        end
        V(m,g) = sum(a) / lam(g);
        D(m,g) = sum(a .* S(m,cls)) / lam(g);
        ES(m,g) = D(m,g) / V(m,g);
        if ~isdelay(m) && ES(m,g) > 0
            c = nservers(m);
            ES2 = sum(a .* (1 + SCV(m,cls)) .* S(m,cls).^2) / sum(a);
            ESrem(m,g) = (c-1)/(c+1) * ES(m,g)/c + 2/(c+1) * (1/c) * ES2/(2*ES(m,g));
        end
    end
end
cs.lam = lam; cs.D = D; cs.V = V; cs.ES = ES; cs.ESrem = ESrem;
cs.A = A; cs.S = S; cs.pool = pool; cs.nservers = nservers;
cs.isdelay = isdelay; cs.isps = isps;

% synchronization parameters q_g
q = ones(1,G);
THC = cell(1,G);
iter = 0;
if waitq
    for it = 1:iter_max
        iter = it;
        qnew = q;
        for g = 1:G
            hasSync = true(1,G); hasSync(g) = false;
            out = oqnrc_lattice(cs, Ncap, hasSync, q, false);
            % complement throughputs TH_g^C(k), k = 1..N_g, other pools full
            base = 1 + sum((Ncap .* out.stride) .* (1:G ~= g));
            THC{g} = out.TH(base + (1:Ncap(g)) * out.stride(g), g)';
            if lam(g) >= THC{g}(end) * (1 - 1e-12)
                line_error('LINE:numerical:Instability', mfilename, sprintf(['Token pool %d is unstable: its arrival rate %g ' ...
                    'is not below the throughput %g of the region holding N=%d tokens, so the queue of waiting arrivals grows without bound.'], ...
                    g, lam(g), THC{g}(end), Ncap(g)));
            end
            qnew(g) = 1 - lam(g) / THC{g}(end);
        end
        delta = max(abs(qnew - q));
        q = qnew;
        if G == 1 || delta < tol
            break
        end
    end
end

% main closed network with every synchronization station
out = oqnrc_lattice(cs, Ncap, true(1,G), q, true);
THN = out.TH(end,:);
ETr = out.ETr;

Q = zeros(M,Rn); T = zeros(M,Rn); U = zeros(M,Rn); R = zeros(M,Rn);
X = zeros(1,Rn); Qext = zeros(1,Rn); Ploss = zeros(1,Rn);
Xg = zeros(1,G); Qg = zeros(1,G); Pg = zeros(1,G);
for g = 1:G
    if waitq
        Xg(g) = lam(g);
        pik = cumprod([1, lam(g) ./ THC{g}]);   % k = 0..N_g
        rho = lam(g) / THC{g}(end);
        Z = sum(pik(1:end-1)) + pik(end) / (1 - rho);
        Qg(g) = pik(end) * rho / (1 - rho)^2 / Z;
    else
        Xg(g) = THN(g);
        Pg(g) = max(0, 1 - THN(g) / lam(g));
    end
end
for r = 1:Rn
    g = pool(r);
    T(:,r) = A(:,r) * Xg(g) / lam(g);
    Q(:,r) = THN(g) * A(:,r) / lam(g) .* ETr(:,r);
    X(r) = lambda(r) * Xg(g) / lam(g);
    Qext(r) = Qg(g) * lambda(r) / lam(g);
    Ploss(r) = Pg(g);
end
for m = 1:M
    if isdelay(m)
        U(m,:) = T(m,:) .* S(m,:);
    else
        U(m,:) = T(m,:) .* S(m,:) / nservers(m);
    end
end
R(T > 0) = Q(T > 0) ./ T(T > 0);
end

function out = oqnrc_lattice(cs, Npop, hasSync, q, wantET)
% Approximate MVA recursion over the population lattice 0..Npop of the
% pool chains, with a load-dependent synchronization station for each pool
% g where hasSync(g) is true. Returns the chain throughputs TH at every
% lattice point (mixed-radix index, pool 1 fastest) and, when wantET, the
% per-class residence times per visit ETr at the full population.
M = size(cs.D,1);
G = numel(Npop);
Rn = numel(cs.pool);
dims = Npop + 1;
stride = cumprod([1, dims(1:end-1)]);
P = prod(dims);
c = cs.nservers;
cfin = c(~cs.isdelay);
cmax = max([1; cfin(:)]);
pm = zeros(P, M, cmax);      % p(l|n), l = 0..c-1
pm(1,:,1) = 1;
Qh = zeros(P, M, G);         % per-chain share of P(all servers busy)
ELh = zeros(P, M, G);        % per-chain share of the mean number waiting
sp0 = ones(P, G);            % synchronization station: P(no free token)
sQ = zeros(P, G);            % P(at least one free token)
sL = zeros(P, G);            % mean number of free tokens
TH = zeros(P, G);
ETr = zeros(M, Rn);
n = zeros(1,G);
for idx = 2:P
    % digits of idx-1 in mixed radix
    rr = idx - 1;
    for g = G:-1:1
        n(g) = floor(rr / stride(g));
        rr = rr - n(g) * stride(g);
    end
    for g = 1:G
        if n(g) == 0
            continue
        end
        prev = idx - stride(g);
        Qall = sum(Qh(prev,:,:),3);
        ELall = sum(ELh(prev,:,:),3);
        den = 0;
        for m = 1:M
            if cs.V(m,g) <= 0
                continue
            end
            if cs.isdelay(m)
                base = 0; fac = 1;
            elseif cs.isps(m)
                base = 0; fac = 1 + (Qall(m) + ELall(m)) / c(m);
            else
                base = sum(squeeze(Qh(prev,m,:))' .* cs.ESrem(m,:)) + ...
                    sum(squeeze(ELh(prev,m,:))' .* cs.ES(m,:)) / c(m);
                fac = 1;
            end
            den = den + cs.V(m,g) * (base + fac * cs.ES(m,g));
            if wantET && idx == P
                for r = find(cs.pool == g)
                    ETr(m,r) = base + fac * cs.S(m,r);
                end
            end
        end
        if hasSync(g)
            den = den + (sL(prev,g) + sQ(prev,g) + sp0(prev,g) * q(g)) / cs.lam(g);
        end
        TH(idx,g) = n(g) / den;
    end
    % marginal updates of the queueing stations
    for m = 1:M
        if cs.isdelay(m)
            continue
        end
        cm = c(m);
        for h = 1:G
            if n(h) == 0 || cs.D(m,h) <= 0
                continue
            end
            prev = idx - stride(h);
            Qp = sum(Qh(prev,m,:));
            ELp = sum(ELh(prev,m,:));
            coef = cs.D(m,h) * TH(idx,h);
            Qh(idx,m,h) = coef / cm * (Qp + pm(prev,m,cm));
            ELh(idx,m,h) = coef / cm * (ELp + Qp);
            for l = 1:cm-1
                pm(idx,m,l+1) = pm(idx,m,l+1) + coef / l * pm(prev,m,l);
            end
        end
        pm(idx,m,1) = max(0, 1 - sum(pm(idx,m,2:cm)) - sum(Qh(idx,m,:)));
    end
    % synchronization stations
    for g = 1:G
        if hasSync(g) && n(g) > 0
            prev = idx - stride(g);
            ETs = (sL(prev,g) + sQ(prev,g) + sp0(prev,g) * q(g)) / cs.lam(g);
            sQ(idx,g) = min(1, TH(idx,g) / cs.lam(g) * (sQ(prev,g) + sp0(prev,g) * q(g)));
            sL(idx,g) = TH(idx,g) * ETs;
            sp0(idx,g) = 1 - sQ(idx,g);
        end
    end
end
out.TH = TH;
out.stride = stride;
out.ETr = ETr;
end
