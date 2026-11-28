%{
%{
 % @file pfqn_sens_momldmx.m
 % @brief Exact higher queue-length moments (up to order three) of mixed
 %        open/closed product-form queueing networks with limited load
 %        dependence, by second-order differentiation of the mixed
 %        load-dependent MVA recursion.
%}
%}

function mom = pfqn_sens_momldmx(lambda,D,N,Z,mu,S,groups)
%{
%{
 % @brief Exact moments E[Q], E[Q^2], E[Q^3], the variances, the skewness and
 %        the covariances of the queue lengths of a mixed open/closed
 %        product-form queueing network with limited load-dependent service
 %        rates. This is the load-dependent and mixed counterpart of
 %        pfqn_sens_mom (closed, load-independent) and the higher-order
 %        counterpart of pfqn_sens_mvaldmx (second moments only).
 %
 %        The method is the moment analysis of Akyildiz and Strelen. Their
 %        Theorem 1, equation (11), states that one further factor Q_(j,T) in a
 %        moment costs one derivative with respect to a parameter y_j that
 %        scales the service demands of the classes in the subset T at station
 %        j:
 %
 %          E[Q_jT^k] = d/dy_j E[Q_jT^(k-1)]|_{y_j=1} + nbar_jT E[Q_jT^(k-1)]
 %
 %        Iterating from E[Q_jT^0] = 1 with m = nbar_jT gives
 %
 %          Var[Q_jT]  = dm/dy_j
 %          E[Q_jT^2]  = dm/dy_j + m^2
 %          E[Q_jT^3]  = d^2m/dy_j^2 + (1 + 3m) dm/dy_j + m^3
 %          Cov[Q_iT,Q_jT'] = dm_iT/dy_(j,T')
 %
 %        so the third moment needs the second derivative of the recursion.
 %        This routine carries, for every parameter, the value together with
 %        its first and second derivatives through the Bruell-Balbo-Afshari
 %        mixed load-dependent MVA, i.e. through exactly the recursion of
 %        pfqn_mvaldmx: the residence times (eq. (12)-(13) of the paper), the
 %        throughputs (18), the conditional marginal probabilities (14)-(17),
 %        the effective capacities (19), (24)-(31) (second derivatives from
 %        pfqn_sens_ldmx_ec), and the closed (32) and open (33) queue lengths.
 %        The paper writes out the first derivatives only; the second-order
 %        equations follow from them by the Leibniz and quotient rules, using
 %        the fact that the open load Lo(i) = sum_o lambda_o D(i,o) is linear in
 %        every demand-scaling parameter.
 %
 %        GROUPS supplies the class subsets T, exactly as in pfqn_sens_mom:
 %          groups = ones(1,R)  per-station TOTALS (default);
 %          groups = 1:R        PER-CLASS moments;
 %          groups = chain(r)   PER-CHAIN moments.
 %        Groups may mix open and closed classes.
 %
 %        Reference: I. F. Akyildiz and J. C. Strelen, "Moment Analysis for
 %        Load-Dependent Mixed Product Form Queueing Networks", IEEE Trans.
 %        Communications 39(6):828-832, 1991, Theorem 1 and eq. (12)-(33).
 %
 % @fn pfqn_sens_momldmx(lambda, D, N, Z, mu, S, groups)
 % @param lambda Arrival rate vector (1 x R). Must be zero on closed classes.
 % @param D Service demand matrix (M x R).
 % @param N Population vector (1 x R). Inf entries denote open classes.
 % @param Z Think time vector (1 x R).
 % @param mu Load-dependent rate matrix (M x max(1,sum(N(closed)))), limited
 %        load dependence, as in pfqn_mvaldmx.
 % @param S Number of servers per station (M x 1). Accepted for signature
 %        compatibility with pfqn_mvaldmx, which likewise does not read it.
 % @param groups (Optional) Class-to-group map (1 x R), labels 1..G with no
 %        empty group. Default: ones(1,R).
 % @return mom A struct with the same fields as pfqn_sens_mom:
 %   .X (1 x R), .Q (M x R), .U (M x R), .R (M x R)  base measures, identical
 %       to pfqn_mvaldmx(lambda,D,N,Z,mu,S).
 %   .m (M x G)     m(i,g) = E[Q_(i,g)].
 %   .d2m (M x G)   pure second derivative of m(i,g) w.r.t. the parameter of
 %       (i,g), at y = 1.
 %   .Var, .M2, .M3, .Skew (M x G)  variance, second and third raw moments,
 %       skewness (NaN where Var is zero) of Q_(i,g).
 %   .Cov, .dm      Cov((i,g),(j,g')) and the first derivative it comes from,
 %       (M x G x M x G), collapsed to (M x M) when G == 1.
 %   .CovAsym (scalar)  raw asymmetry of Cov before symmetrization, a live
 %       residual of the recursion that should sit at roundoff.
 %
 % Notes:
 %  - With groups = 1:R the second moments coincide with
 %    pfqn_sens_mvaldmx(...).QCovFull; with closed load-independent input the
 %    results coincide with pfqn_sens_mom.
 %  - Purely open networks (no closed class) are supported: the closed lattice
 %    then reduces to the empty population and the open-class formula (33)
 %    applies directly to the load-dependent station.
%}
%}
if nargin<5 || isempty(mu)
    mu=ones(size(D,1),max(1,sum(N(isfinite(N)))));
end
if nargin<6 || isempty(S)
    S=ones(size(D,1),1); %#ok<NASGU>
end
[M,R] = size(D);
if nargin<7 || isempty(groups)
    groups = ones(1,R);
end
groups = round(groups(:)');
if length(groups) ~= R || any(groups < 1)
    line_error(mfilename,'groups must be a (1 x R) vector of group labels starting at 1');
end
G = max(groups);
if ~isequal(unique(groups), 1:G)
    line_error(mfilename,'groups must label the classes consecutively from 1 to max(groups), with no empty group');
end
if size(mu,2) < max(1,sum(N(isfinite(N))))
    line_error(mfilename,'PFQN_SENS_MOMLDMX requires to specify the load-dependent rates with one job more than the maximum closed population.');
end
if any(N(find(lambda))>0 & isfinite(N(find(lambda)))) %#ok<*FNDSB>
    line_error(mfilename,'Arrival rate cannot be specified on closed classes.');
end
lambda = lambda(:)';
N = N(:)';
Z = Z(:)';
openClasses = find(isinf(N));
closedClasses = setdiff(1:length(N), openClasses);
C = length(closedClasses);

mu = [mu, mu(:,size(mu,2))]; % up to sum(N)+1, limited load dependence
[EC,E,Eprime,~,dEC_dLo,~,~,d2EC_dLo] = pfqn_sens_ldmx_ec(lambda,D,mu);

Dc = D(:,closedClasses);
Nc = N(closedClasses);
Zc = Z(closedClasses);
NCtot = sum(Nc);

% ---- parameter list: y(h,g) multiplies D(h,r) for every r in group g -------
P = M*G;
pidx = zeros(M,G);
pj = zeros(1,P); pg = zeros(1,P);
p = 0;
for j = 1:M
    for g = 1:G
        p = p + 1;
        pidx(j,g) = p; pj(p) = j; pg(p) = g;
    end
end
% eq. (21): Lo(i) is linear in the open-class demands at station i, hence its
% second derivative is zero and only dLo is needed
dLo = zeros(M,P);
for p = 1:P
    for o = openClasses
        if groups(o) == pg(p)
            dLo(pj(p),p) = dLo(pj(p),p) + lambda(o) * D(pj(p),o);
        end
    end
end

% ---- population recursion --------------------------------------------------
if C > 0
    prods = zeros(1,C);
    for r = 1:C
        prods(r) = prod(Nc(1:r-1)+1);
    end
    NT = prod(1+Nc);
else
    prods = [];
    NT = 1;
end
Pc   = zeros(M,1+NCtot,NT);
dPc  = zeros(M,1+NCtot,NT,P);
d2Pc = zeros(M,1+NCtot,NT,P);
x   = zeros(C,NT);
dx  = zeros(C,NT,P);
d2x = zeros(C,NT,P);
w   = zeros(M,C,NT);
dw  = zeros(M,C,NT,P);
d2w = zeros(M,C,NT,P);

if C == 0
    Pc(:,1,1) = 1.0;
else
    nvec = pprod(Nc);
    for ist = 1:M
        Pc(ist, 1+0, hashpop(nvec,Nc,C,prods)) = 1.0;   % eq. (16)
    end
    while nvec >= 0
        hnvec = hashpop(nvec,Nc,C,prods);
        nc = sum(nvec);

        % ---- residence times, eq. (12)-(13) and second derivative -------
        for ist = 1:M
            for c = 1:C
                if nvec(c) > 0
                    hnvec_c = hashpop(oner(nvec,c),Nc,C,prods);
                    gc = groups(closedClasses(c));
                    acc = 0;
                    dacc = zeros(1,P);
                    d2acc = zeros(1,P);
                    for n = 1:nc
                        Pprev = Pc(ist, 1+(n-1), hnvec_c);
                        acc = acc + n * EC(ist,n) * Pprev;
                        for q = 1:P
                            dL = dLo(ist,q);
                            dPp = dPc(ist,1+(n-1),hnvec_c,q);
                            dacc(q) = dacc(q) + n * ( dEC_dLo(ist,n)*dL*Pprev + EC(ist,n)*dPp );
                            d2acc(q) = d2acc(q) + n * ( d2EC_dLo(ist,n)*dL^2*Pprev ...
                                + 2*dEC_dLo(ist,n)*dL*dPp + EC(ist,n)*d2Pc(ist,1+(n-1),hnvec_c,q) );
                        end
                    end
                    w(ist,c,hnvec) = Dc(ist,c) * acc;
                    for q = 1:P
                        I = (pj(q) == ist && pg(q) == gc);   % d(D*y)/dy = D
                        dw(ist,c,hnvec,q) = Dc(ist,c) * (dacc(q) + I*acc);
                        d2w(ist,c,hnvec,q) = Dc(ist,c) * (d2acc(q) + 2*I*dacc(q));
                    end
                end
            end
        end

        % ---- throughputs, eq. (18) --------------------------------------
        for c = 1:C
            den = Zc(c) + sum(w(1:M,c,hnvec));
            x(c,hnvec) = nvec(c) / den;
            if nvec(c) > 0
                for q = 1:P
                    dden = sum(dw(1:M,c,hnvec,q));
                    d2den = sum(d2w(1:M,c,hnvec,q));
                    dx(c,hnvec,q) = -nvec(c) * dden / den^2;
                    d2x(c,hnvec,q) = -nvec(c) * d2den / den^2 + 2*nvec(c) * dden^2 / den^3;
                end
            end
        end

        % ---- conditional marginal probabilities, eq. (14)-(17) ----------
        for ist = 1:M
            for n = 1:nc
                for c = 1:C
                    if nvec(c) > 0
                        hnvec_c = hashpop(oner(nvec,c),Nc,C,prods);
                        gc = groups(closedClasses(c));
                        Pprev = Pc(ist, 1+(n-1), hnvec_c);
                        xc = x(c,hnvec);
                        t = EC(ist,n) * xc * Pprev;
                        Pc(ist, 1+n, hnvec) = Pc(ist, 1+n, hnvec) + Dc(ist,c) * t;
                        for q = 1:P
                            dL = dLo(ist,q);
                            dE1 = dEC_dLo(ist,n)*dL;
                            d2E1 = d2EC_dLo(ist,n)*dL^2;
                            dxc = dx(c,hnvec,q);
                            dPp = dPc(ist,1+(n-1),hnvec_c,q);
                            dt = dE1*xc*Pprev + EC(ist,n)*dxc*Pprev + EC(ist,n)*xc*dPp;
                            d2t = d2E1*xc*Pprev + EC(ist,n)*d2x(c,hnvec,q)*Pprev ...
                                + EC(ist,n)*xc*d2Pc(ist,1+(n-1),hnvec_c,q) ...
                                + 2*(dE1*dxc*Pprev + dE1*xc*dPp + EC(ist,n)*dxc*dPp);
                            I = (pj(q) == ist && pg(q) == gc);
                            dPc(ist,1+n,hnvec,q) = dPc(ist,1+n,hnvec,q) + Dc(ist,c) * (dt + I*t);
                            d2Pc(ist,1+n,hnvec,q) = d2Pc(ist,1+n,hnvec,q) + Dc(ist,c) * (d2t + 2*I*dt);
                        end
                    end
                end
            end
            % eq. (17): the primal keeps pfqn_mvaldmx's max(eps,.) floor; the
            % derivatives are the exact negated sums
            Pc(ist, 1+0, hnvec) = max(eps, 1-sum(Pc(ist, 1+(1:nc), hnvec)));
            for q = 1:P
                dPc(ist,1+0,hnvec,q) = -sum(dPc(ist,1+(1:nc),hnvec,q));
                d2Pc(ist,1+0,hnvec,q) = -sum(d2Pc(ist,1+(1:nc),hnvec,q));
            end
        end

        nvec = pprod(nvec, Nc);
    end
end

% ---- measures and their derivatives at the full population -----------------
if C > 0
    hnvec = hashpop(Nc,Nc,C,prods);
else
    hnvec = 1;
end
XN = zeros(1,R); QN = zeros(M,R); UN = zeros(M,R); CN = zeros(M,R);
dQN = zeros(M,R,P);
d2QN = zeros(M,R,P);

% closed classes, eq. (32)
for c = 1:C
    cls = closedClasses(c);
    XN(cls) = x(c,hnvec);
    hnvec_c = hashpop(oner(Nc,c),Nc,C,prods);
    for ist = 1:M
        CN(ist,cls) = w(ist,c,hnvec);
        QN(ist,cls) = XN(cls) * CN(ist,cls);
        for q = 1:P
            dQN(ist,cls,q) = dx(c,hnvec,q)*w(ist,c,hnvec) + x(c,hnvec)*dw(ist,c,hnvec,q);
            d2QN(ist,cls,q) = d2x(c,hnvec,q)*w(ist,c,hnvec) ...
                + 2*dx(c,hnvec,q)*dw(ist,c,hnvec,q) + x(c,hnvec)*d2w(ist,c,hnvec,q);
        end
        if Nc(c) > 0
            uacc = 0;
            for n = 1:NCtot
                uacc = uacc + Dc(ist,c) * x(c,hnvec) * Eprime(ist,1+n-1) / E(ist,1+n-1) ...
                       * Pc(ist, 1+n-1, hnvec_c);
            end
            UN(ist,cls) = uacc;
        end
    end
end

% open classes, eq. (33)
for r = openClasses
    XN(r) = lambda(r);
    for ist = 1:M
        acc = 0;
        dacc = zeros(1,P);
        d2acc = zeros(1,P);
        for n = 0:NCtot
            Pn = Pc(ist, 1+n, hnvec);
            acc = acc + (n+1) * EC(ist,n+1) * Pn;
            for q = 1:P
                dL = dLo(ist,q);
                dPn = dPc(ist,1+n,hnvec,q);
                dacc(q) = dacc(q) + (n+1) * ( dEC_dLo(ist,n+1)*dL*Pn + EC(ist,n+1)*dPn );
                d2acc(q) = d2acc(q) + (n+1) * ( d2EC_dLo(ist,n+1)*dL^2*Pn ...
                    + 2*dEC_dLo(ist,n+1)*dL*dPn + EC(ist,n+1)*d2Pc(ist,1+n,hnvec,q) );
            end
        end
        QN(ist,r) = lambda(r) * D(ist,r) * acc;
        if lambda(r) > 0
            CN(ist,r) = QN(ist,r) / lambda(r);
        end
        for q = 1:P
            I = (pj(q) == ist && pg(q) == groups(r));
            dQN(ist,r,q) = lambda(r) * D(ist,r) * (dacc(q) + I*acc);
            d2QN(ist,r,q) = lambda(r) * D(ist,r) * (d2acc(q) + 2*I*dacc(q));
        end
        uacc = 0;
        for n = 0:NCtot
            uacc = uacc + lambda(r) * Eprime(ist,1+n+1) / E(ist,1+n+1) * Pc(ist, 1+n, hnvec);
        end
        UN(ist,r) = uacc;
    end
end

% ---- group moments -----------------------------------------------------------
m = zeros(M,G); dm = zeros(M,G,M,G); d2m = zeros(M,G);
for i = 1:M
    for r = 1:R
        g = groups(r);
        m(i,g) = m(i,g) + QN(i,r);
        for j = 1:M
            for g2 = 1:G
                dm(i,g,j,g2) = dm(i,g,j,g2) + dQN(i,r,pidx(j,g2));
            end
        end
        d2m(i,g) = d2m(i,g) + d2QN(i,r,pidx(i,g));
    end
end

mom = pack(XN,QN,UN,CN,m,dm,d2m,G);
end

function mom = pack(X,Q,U,C,m,dm,d2m,G)
% identical to the packing of pfqn_sens_mom, so that both routines return the
% same struct
M = size(Q,1);
mom.X = X; mom.Q = Q; mom.U = U; mom.R = C;
mom.m = m; mom.d2m = d2m;
flat = reshape(dm, M*G, M*G);
mom.CovAsym = max(max(abs(flat - flat.')));
if isempty(mom.CovAsym)
    mom.CovAsym = 0;
end
flat = (flat + flat.') / 2;
if G == 1
    mom.Cov = reshape(flat, M, M);
    mom.dm = reshape(dm, M, M);
else
    mom.Cov = reshape(flat, M, G, M, G);
    mom.dm = dm;
end
Var = zeros(M,G); M2 = zeros(M,G); M3 = zeros(M,G); Skew = zeros(M,G);
for i = 1:M
    for g = 1:G
        d1 = dm(i,g,i,g);
        Var(i,g) = d1;
        M2(i,g) = d1 + m(i,g)^2;
        M3(i,g) = d2m(i,g) + (1 + 3*m(i,g))*d1 + m(i,g)^3;
        mu3 = M3(i,g) - 3*m(i,g)*M2(i,g) + 2*m(i,g)^3;
        if Var(i,g) > 0
            Skew(i,g) = mu3 / Var(i,g)^1.5;
        else
            Skew(i,g) = NaN;
        end
    end
end
mom.Var = Var; mom.M2 = M2; mom.M3 = M3; mom.Skew = Skew;
end
