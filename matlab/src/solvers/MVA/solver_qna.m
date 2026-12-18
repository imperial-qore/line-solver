function [Q,U,R,T,C,X,lG,totiter] = solver_qna(sn, options)
% [Q,U,R,T,C,X,lG,totiter] = SOLVER_QNA(QN, OPTIONS)
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
%
% Implementation as per Section 7.2.3 of N. Gautaum, Analysis of Queues, CRC Press, 2012.
% Minor corrections applied in discussion with the author.
%
% Decomposition-aggregation structure: each sweep superposes the flows into
% every station (da_traffic_superpos aggregation), solves the stations in
% isolation, and splits the departure flows; the sweeps are driven to a
% fixed point on the queue lengths by da_fpi.

config = options.config;
config.space_max = 1;

K = sn.nclasses;
% sn.rt and sn.visits are indexed by stateful node: project them onto stations
[rt, V] = sn_rt_stations(sn);
S = 1./sn.rates;
scv = sn.scv; scv(isnan(scv))=0;

%% immediate feedback elimination
% this is adapted for class-switching, an alternative implementation would
% rescale by sum(rt((i-1)*K+r,(i-1)*K+1:K)) rather than rt((i-1)*K+r,(i-1)*K+r)
% for i=1:size(rt,1)
%     for r=1:K
%         for j=1:size(rt,2)
%             for s=1:K
%                 if i~=j
%                     rt((i-1)*K+r, (j-1)*K+s) = rt((i-1)*K+r, (j-1)*K+s) / (1-rt((i-1)*K+r,(i-1)*K+r));
%                 end
%             end
%         end
%         S(i,r) = S(i,r) / (1-rt((i-1)*K+r,(i-1)*K+r));
%         scv(i,r) = rt((i-1)*K+r,(i-1)*K+r) + (1-rt((i-1)*K+r,(i-1)*K+r))*scv(i,r);
%         rt((i-1)*K+r,(i-1)*K+r) = 0;
%     end
% end

%% generate local state spaces
I = sn.nnodes;
M = sn.nstations;
C = sn.nchains;
Q = zeros(M,K);

U = zeros(M,K);
R = zeros(M,K);
T = zeros(M,K);
X = zeros(1,K);

lambda = zeros(1,C);

% The station update below has an arm for INF, PS and FCFS and none for any
% other discipline, so a SIRO, LCFS, LCFS-PR, HOL or priority station used to
% leave its whole row of Q, U, R and T at zero and the table was returned as a
% solution. SolverMVA.getMethodFeatureSet withholds 'qna' for exactly these
% disciplines; refusing here too keeps the report and the run in step.
for ist=1:M
    ind = sn.stationToNode(ist);
    if ind >= 1 && ind <= numel(sn.nodetype) && sn.nodetype(ind) == NodeType.Join
        continue % a Join station carries no service; the loop below skips it
    end
    switch sn.sched(ist)
        case {SchedStrategy.EXT, SchedStrategy.INF, SchedStrategy.PS, SchedStrategy.FCFS}
            % served by the station update below
        otherwise
            line_error('LINE:unsupported:Scheduling', mfilename, sprintf(['QNA decomposes every station as a GI/G/m centre ' ...
                'and has no arm for %s scheduling. Use the ''default'' or ''lin'' methods.'], ...
                SchedStrategy.toText(sn.sched(ist))));
    end
end

%% chain bookkeeping
% A closed chain's throughput is not an input: it is the rate at which the
% decomposed stations hold exactly the chain's population (see qna_closed_rate
% below). Self-looping chains never leave their reference station and are
% written in closed form after the iteration.
chainOf = zeros(1,K);
isClosedChain = false(1,C);
isSlcChain = false(1,C);
for c=1:C
    inchain = sn.inchain{c};
    chainOf(inchain) = c;
    isClosedChain(c) = all(isfinite(sn.njobs(inchain)));
    isSlcChain(c) = any(sn.isslc(inchain));
end
closedIdx = find(isClosedChain & ~isSlcChain);
openIdx = find(~isClosedChain);

%% compute departure process at source
d2 = ones(M,1); % departure SCV of each station; the stations update it each sweep
d2c = zeros(1,C);
refstatchain = sn_get_refstat_chain(sn);
for c=1:C
    inchain = sn.inchain{c};
    refStatIdx = refstatchain(c);
    if isClosedChain(c)
        % initial iterate only: the sweeps overwrite it
        Q(refStatIdx,:)=State.toMarginal(sn,sn.stationToNode(refStatIdx));
    else
        lambdas_inchain = sn.rates(refStatIdx,inchain);
        scvs_inchain = scv(refStatIdx,inchain);
        lambda(c) = sum(lambdas_inchain(isfinite(lambdas_inchain)));
        d2c(c) = da_traffic_superpos(lambdas_inchain,scvs_inchain);
        T(refStatIdx,inchain') = lambdas_inchain;
    end
end
if ~isempty(openIdx) && sum(lambda(openIdx)) > 0
    for c=openIdx
        refStatIdx = refstatchain(c);
        d2(refStatIdx) = d2c(openIdx)*lambda(openIdx)'/sum(lambda(openIdx));
    end
end

% deterministic (round-robin) split degrees, k=1 where the split is Markovian
kRR = npfqn_traffic_split_rr(sn);
% scv of each flow pair (i,r) -> (j,s), from the departure SCVs above, so the
% Source SCV enters the very first sweep
f2 = zeros(M*K,M*K);
qna_split();

%% main iteration
fpopts = options;
fpopts.iter_max = options.iter_max + 1; % legacy while-loop executed one extra sweep at the cap
fpopts.config.da_nanstop = true; % a saturated open station gives an Inf queue, hence a NaN measure
[Q, totiter] = da_fpi(@qna_sweep, Q, fpopts);

    function [Qnew, Qref] = qna_sweep(Qin, ~)
        Qref = Qin;
        % closed chains: Gauss-Seidel over the chains, each one's throughput
        % solved for its population given the others' current throughputs
        if ~isempty(closedIdx)
            for pass=1:options.iter_max
                for cc=closedIdx
                    lambda(cc) = qna_closed_rate(cc);
                end
                Qp = qna_eval(lambda);
                poperr = 0;
                for cc=closedIdx
                    Ncc = sum(sn.njobs(sn.inchain{cc}));
                    poperr = max(poperr, abs(sum(sum(Qp(:,sn.inchain{cc}))) - Ncc) / Ncc);
                end
                if numel(closedIdx) == 1 || poperr < GlobalConstants.FineTol
                    break
                end
            end
        end
        [Q,U,R,T,d2] = qna_eval(lambda);
        qna_split();
        Qnew = Q;
    end

    function qna_split()
        % splitting - update flow scvs
        for ist=1:M
            for jst=1:M
                if sn.nodetype(sn.stationToNode(jst)) ~= NodeType.Source
                    for r=1:K
                        for s=1:K
                            if rt((ist-1)*K+r, (jst-1)*K+s)>0
                                % k-fold convolution then Bernoulli thinning at q=k*p: C^2 = (q/k)*d2+1-q
                                f2((ist-1)*K+r, (jst-1)*K+s) = 1 + rt((ist-1)*K+r, (jst-1)*K+s) * (d2(ist)-kRR(ist,r)); % C^2ij,r
                            end
                        end
                    end
                end
            end
        end
    end

    function x = qna_closed_rate(c)
        % Throughput of closed chain c at which the stations, solved in
        % isolation with the current flow SCVs, hold exactly N_c jobs. The
        % population is increasing in the rate and diverges as a station the
        % chain visits saturates, so it is bracketed by the first saturation
        % and found by bisection.
        inc = sn.inchain{c};
        Nc = sum(sn.njobs(inc));
        hi = Inf;
        for jst=1:M
            switch sn.sched(jst)
                case {SchedStrategy.FCFS, SchedStrategy.PS}
                    Dj = 0;
                    for kk=inc
                        if V(jst,kk) > 0 && isfinite(S(jst,kk))
                            Dj = Dj + V(jst,kk)*S(jst,kk);
                        end
                    end
                    if Dj > 0
                        if sn.sched(jst) == SchedStrategy.PS
                            hi = min(hi, 1/Dj);
                        else
                            hi = min(hi, sn.nservers(jst)/Dj);
                        end
                    end
            end
        end
        if isinf(hi) % only infinite servers: the population is linear in the rate
            hi = 1;
            while qna_chain_pop(c, hi) < Nc
                hi = 2*hi;
            end
        end
        lo = 0;
        for b=1:200
            mid = (lo+hi)/2;
            if qna_chain_pop(c, mid) < Nc
                lo = mid;
            else
                hi = mid;
            end
            if hi - lo <= 4*eps(hi)
                break
            end
        end
        x = lo;
    end

    function pop = qna_chain_pop(c, x)
        lamtry = lambda;
        lamtry(c) = x;
        [Qe,~,~,~,~,sat] = qna_eval(lamtry);
        inc = sn.inchain{c};
        if any(sat & any(V(:,inc) > 0, 2))
            pop = Inf;
        else
            pop = sum(sum(Qe(:,inc)));
        end
    end

    function [Qe,Ue,Re,Te,d2e,sat] = qna_eval(lam)
        % One decomposition at chain throughputs lam: superpose the flows into
        % every station, then solve each station in isolation.
        Qe = zeros(M,K); Ue = zeros(M,K); Re = zeros(M,K); Te = zeros(M,K);
        d2e = d2;
        sat = false(M,1);
        for kk=1:K
            if chainOf(kk) > 0
                Te(:,kk) = V(:,kk) * lam(chainOf(kk));
            end
        end
        % superposition
        Tvec = reshape(Te',1,M*K);
        a1 = reshape(Tvec * rt, K, M)';
        a2 = reshape(Tvec * (f2 .* rt), K, M)';
        for jst=1:M
            lambda_j = sum(Te(jst,:));
            if lambda_j > 0
                a2(jst,:) = a2(jst,:) / lambda_j;
            else
                a2(jst,:) = 0;
            end
        end

        % update flow through queueing stations
        for ind=1:I
            if sn.isstation(ind)
                ist = sn.nodeToStation(ind);
                if sn.nodetype(ind) == NodeType.Join
                    continue
                end
                switch sn.sched(ist)
                    case SchedStrategy.INF
                        % an infinite server passes its input SCV through
                        d2e(ist) = sum(a2(ist,:));
                        for k=1:K
                            if a1(ist,k) > 0
                                Te(ist,k) = a1(ist,k);
                                Qe(ist,k) = Te(ist,k)*S(ist,k);
                                Ue(ist,k) = Qe(ist,k);
                                Re(ist,k) = S(ist,k);
                            else
                                Te(ist,k) = 0;
                            end
                        end
                    case SchedStrategy.PS
                        for k=1:K
                            if a1(ist,k) > 0
                                Te(ist,k) = a1(ist,k);
                                Ue(ist,k) = S(ist,k)*Te(ist,k);
                            else
                                Te(ist,k) = 0;
                            end
                        end
                        usum = sum(Ue(ist,:));
                        sat(ist) = usum >= 1-options.tol;
                        Uden = min([1-options.tol,usum]);
                        for k=1:K
                            if Te(ist,k) > 0
                                Nk = sum(sn.njobs(sn.inchain{chainOf(k)})); % chain population, Inf if open
                                Qe(ist,k) = (Ue(ist,k)-Ue(ist,k)^(Nk+1))/(1-Uden); % geometric bound type approximation
                                Re(ist,k) = Qe(ist,k)/Te(ist,k);
                            end
                        end
                        % PS is quasi-reversible and insensitive to the
                        % service law, so the departure SCV interpolates
                        % between the input SCV and the Poisson value 1
                        if ~sat(ist)
                            d2e(ist) = 1 + (1-usum^2)*(sum(a2(ist,:))-1);
                        else
                            d2e(ist) = 1;
                        end
                    case SchedStrategy.FCFS
                        mu_ist = sn.rates(ist,1:K);
                        mu_ist(isnan(mu_ist))=0;
                        rho_ist_class = a1(ist,1:K)./(GlobalConstants.FineTol+sn.rates(ist,1:K));
                        rho_ist_class(isnan(rho_ist_class))=0;
                        lambda_ist = sum(a1(ist,:));
                        mi = sn.nservers(ist);
                        rho_ist = sum(rho_ist_class) / mi;
                        if lambda_ist <= 0
                            d2e(ist) = 1;
                        elseif rho_ist < 1-options.tol
                            if rho_ist > 0.7
                                alpha_mi = (rho_ist^mi+rho_ist) / 2;
                            else
                                alpha_mi = rho_ist^((mi+1)/2);
                            end
                            mubar = lambda_ist ./ rho_ist;
                            c2 = -1;
                            for r=1:K
                                if mu_ist(r)>0
                                    c2 = c2 + a1(ist,r)/lambda_ist * (mubar/mi/mu_ist(r))^2 * (scv(ist,r)+1 );
                                end
                            end
                            Wiq = (alpha_mi / mubar) * 1/ (1-rho_ist) * (sum(a2(ist,:))+c2)/2;
                            for k=1:K
                                if a1(ist,k) > 0 && mu_ist(k) > 0
                                    Qe(ist,k) = a1(ist,k) / mu_ist(k) + a1(ist,k)*Wiq;
                                end
                            end
                            d2e(ist) = 1 + rho_ist^2*(c2-1)/sqrt(mi) + (1 - rho_ist^2) *(sum(a2(ist,:))-1);
                        else
                            sat(ist) = true;
                            for k=1:K
                                Qe(ist,k) = sn.njobs(k);
                            end
                            d2e(ist) = 1;
                        end
                        for k=1:K
                            Te(ist,k) = a1(ist,k);
                            if Te(ist,k) > 0
                                Ue(ist,k) = Te(ist,k) * S(ist,k) /sn.nservers(ist);
                                Re(ist,k) = Qe(ist,k) ./ Te(ist,k);
                            end
                        end
                end
            end
        end
    end

for k=1:K
    if sn.isslc(k)
        Q(:,k) = 0;
        ist = sn.refstat(k);
        Q(ist,k) = sn.njobs(k);
        T(ist,k) = sn.njobs(k)*sn.rates(ist,k);
        R(ist,k) = Q(ist,k) ./ T(ist,k);
        U(ist,k) = S(ist,k)*T(ist,k);
    end
end
C = sum(R,1);
Q = abs(Q);
Q(isnan(Q))=0;
U(isnan(U))=0;
R(isnan(R))=0;
C(isnan(C))=0;
X(isnan(X))=0;
lG = 0;
end
