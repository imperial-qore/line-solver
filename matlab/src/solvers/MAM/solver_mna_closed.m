function [Q,U,R,T,C,X,lG,totiter] = solver_mna_closed(sn, options)

config = options.config;
config.space_max = 16;

K = sn.nclasses;
rt = sn.rt;
S = 1./sn.rates;
scv = sn.scv; scv(isnan(scv))=0;
N = sn.njobs';
PH = sn.proc;
I = sn.nnodes;
M = sn.nstations;
C = sn.nchains;
V = cellsum(sn.visits);
Q = zeros(M,K);


U = zeros(M,K);
R = zeros(M,K);
T = zeros(M,K);
X = zeros(1,K);

lambda = zeros(1,C);


pie = {};
D0 = {};
% get service process
for ist=1:M
    switch sn.sched(ist)
        case {SchedStrategy.FCFS, SchedStrategy.INF,SchedStrategy.PS}
            for k=1:K
                pie{ist}{k} = map_pie(PH{ist}{k});
                D0{ist,k} = PH{ist}{k}{1};
                if any(isnan(D0{ist,k}))
                    D0{ist,k} = -GlobalConstants.Immediate;
                    pie{ist}{k} = 1;
                    PH{ist}{k} = map_exponential(GlobalConstants.Immediate);
                end
            end
    end
end

QNc = sn.njobs;
lambda_lb = zeros(1,K);
lambda_ub = zeros(1,K);
% The bracket is the bottleneck bound on the throughput at the reference
% station: a finite-server station i saturates class k at
% nservers(i)*rate(i,k)/V(i,k). With unit visits this is the former
% min(rates); the former ignored the visits, so a class visiting a station 3.3
% times per cycle started at U = 3.3 there, the PS geometric term U - U^(N+1)
% went negative, the bisection read that as "too few jobs" and never left the
% infeasible bound.
for k=1:K
    best = Inf;
    for ist=1:M
        vik = V(sn.stationToStateful(ist),k); % sn.visits rows are stateful nodes
        if vik > 0 && isfinite(sn.rates(ist,k)) && sn.rates(ist,k) > 0 && isfinite(sn.nservers(ist))
            best = min(best, sn.nservers(ist)*sn.rates(ist,k)/vik);
        end
    end
    if isfinite(best)
        lambda_ub(k) = best;
    end
end
lambda_ub0 = lambda_ub;

QN = zeros(1,K);
mubar = [];
c2 = [];
a1 = []; a2 = []; % flow iterates shared with the nested sweeps
d2 = []; f2 = [];

%% main iteration
% outer bisection on the per-class throughputs, driven against the closed
% population target QNc by the generic DA driver; each sweep runs the inner
% flow fixed point on the arrival rates a1 and SCVs a2
outopts = options;
outopts.config.da_nanstop = true; % legacy while-loop exited on NaN convergence measure
[~, it_out] = da_fpi(@mna_outer_sweep, QN, outopts);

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

for c=1:C
    inchain = sn.inchain{c};
    if isfinite(sn.njobs(c))
        Q(:,c) = sn.njobs(c) .* Q(:,c) / sum(Q(:,c));
    end
end
for ist=1:sn.nstations
    switch sn.sched(ist)
        case SchedStrategy.INF
            U(ist,:) = Q(ist,:);
    end
end

%it_out
C = sum(R,1);
Q = abs(Q);
Q(isnan(Q))=0;
U(isnan(U))=0;
R(isnan(R))=0;
C(isnan(C))=0;
X(isnan(X))=0;
lG = 0;
totiter = it_out;

    function [xnew, xref] = mna_outer_sweep(~, itout)
    if itout ~= 1
        for k=1:K
            if QN(k) < QNc(k)
                lambda_lb(k) = lambda(k);
            else
                lambda_ub(k) = lambda(k);
            end
            % the classes share stations, so a bracket end set while the other
            % classes' throughputs were still far off can go stale: once the
            % bracket has collapsed with the population target still missed,
            % reopen the side that was crossed, else the class freezes at the
            % stale end and the run ends at iter_max with QN ~= N
            if lambda_ub(k) - lambda_lb(k) <= GlobalConstants.FineTol * lambda_ub0(k) && abs(QN(k) - QNc(k)) > options.iter_tol
                if QN(k) < QNc(k)
                    lambda_ub(k) = lambda_ub0(k);
                else
                    lambda_lb(k) = 0;
                end
            end
            lambda(k) = (lambda_ub(k) + lambda_lb(k)) / 2;
        end
    else
        lambda = lambda_ub;
    end
    Q = zeros(M,K);


    U = zeros(M,K);
    R = zeros(M,K);
    T = zeros(M,K);
    X = zeros(1,K);

    a1 = zeros(M,K);
    a2 = zeros(M,K);

    d2 = zeros(M,1);
    f2 = zeros(M*K,M*K);
    for ist=1:M
        for jst=1:M
            if sn.nodetype(sn.stationToNode(jst)) ~= NodeType.Source
                for r=1:K
                    for s=1:K
                        if rt((ist-1)*K+r, (jst-1)*K+s)>0
                            f2((ist-1)*K+r, (jst-1)*K+s) = 1; % C^2ij,r
                        end
                    end
                end
            end
        end
    end

    inopts = options;
    inopts.iter_max = options.iter_max + 1; % legacy while-loop executed one extra sweep at the cap
    inopts.config.da_nanstop = true;
    da_fpi(@mna_flow_sweep, [a1(:); a2(:)], inopts);

    for ind=1:I
        if sn.isstation(ind)
            ist = sn.nodeToStation(ind);
            switch sn.sched(ist)
                case {SchedStrategy.FCFS}
                    mu_ist = sn.rates(ist,1:K);
                    mu_ist(isnan(mu_ist))=0;
                    rho_ist_class = a1(ist,1:K)./(GlobalConstants.FineTol+sn.rates(ist,1:K));
                    rho_ist_class(isnan(rho_ist_class))=0;
                    lambda_ist = sum(a1(ist,:));
                    mi = sn.nservers(ist);
                    rho_ist = sum(rho_ist_class) / mi;
                    if rho_ist < 1-options.tol
                        for k=1:K

                            if a1(ist,k)==0
                                arri_class = map_exponential(Inf);
                            else
                                arri_class = APH.fitMeanAndSCV(1/a1(ist,k),a2(ist,k)).getProcess; % MMAP repres of arrival process for class k at node ist
                                %arri_class = map_exponential(1/a1(ist,k));
                                arri_class = {arri_class{1},arri_class{2},arri_class{2}};
                            end
                            if k==1
                                arri_node = arri_class;
                            else
                                %arri_node = mmap_super(arri_node,arri_class,  'default');

                                arri_node = mmap_super_safe({arri_node,arri_class}, config.space_max, 'default'); % combine arrival process from different class
                            end

                        end
                        Qret = cell(1,K);
                        maxLevel = sum(N(isfinite(N)))+1;
                        D = {arri_node{[1,3:end]}};
                        pdistr = cell(1,K);
                        if map_lambda(D)< GlobalConstants.FineTol
                            for k=1:K
                                pdistr = [1-GlobalConstants.FineTol, GlobalConstants.FineTol];
                                Qret{k} = GlobalConstants.FineTol / sn.rates(ist);
                            end
                        else
                            [pdistr] = MMAPPH1FCFS(D, {pie{ist}{:}}, {D0{ist,:}}, 'ncDistr', maxLevel);
                            % rough approximation
                            for k=1:K
                                pdistr_k = abs(pdistr(1:(N(k)+1)));
                                pdistr_k(end) = abs(1-sum(pdistr(1:end-1)));
                                pdistr_k = pdistr_k / sum(pdistr_k(1:(N(k)+1)));
                                Qret{k} = max(0,min(N(k),(0:N(k))*pdistr_k(1:(N(k)+1))'));
                            end

                        end
                        Q(ist,:) = cell2mat(Qret);
                    else
                        for k=1:K
                            Q(ist,k) = sn.njobs(k);
                        end
                    end

                    for k=1:K
                        R(ist,k) = Q(ist,k) ./ T(ist,k);
                    end
            end
        end
    end
    QN = sum(Q,1);
    xnew = QN;
    xref = QNc;
    end

    function [xnew, xref] = mna_flow_sweep(~, itnum)
    xref = [a1(:); a2(:)];
        for c=1:C
            inchain = sn.inchain{c};
            Q(:,c) = sn.njobs(c) .* Q(:,c) / sum(Q(:,c));
        end
        Q_1 = Q;

        for k=1:K
            if sn.isslc(k)
                Q(:,k) = 0;
                Q(sn.refstat(k),k) = sn.njobs(k);
            end
        end

        a1_1 = a1;
        a2_1 = a2;


        % update throughputs at all stations
        if itnum==1
            for c=1:C
                inchain = sn.inchain{c};
                for m=1:M
                    T(m,inchain) = V(m,inchain) .* lambda(c);
                end
            end
        end

        % superposition
        for ist=1:M
            a1(ist,:) = 0;
            a2(ist,:) = 0;
            lambda_i = sum(T(ist,:));
            for jst=1:M
                for r=1:K
                    for s=1:K
                        a1(ist,r) = a1(ist,r) + T(jst,s)*rt((jst-1)*K+s, (ist-1)*K+r);
                        a2(ist,r) = a2(ist,r) + (1/lambda_i) * f2((jst-1)*K+s, (ist-1)*K+r)*T(jst,s)*rt((jst-1)*K+s, (ist-1)*K+r);
                    end
                end
            end
        end

        % update flow trhough queueing station
        for ind=1:I
            if sn.isstation(ind)
                ist = sn.nodeToStation(ind);
                switch sn.nodetype(ind)
                    case NodeType.Join
                        % no-op

                    otherwise
                        switch sn.sched(ist)
                            case SchedStrategy.INF
                                for r=1:K
                                    for s=1:K
                                        d2(ist,s) = a2(ist,s);
                                    end
                                end
                                for c=1:C
                                    inchain = sn.inchain{c};
                                    for k=inchain
                                        T(ist,k) = a1(ist,k);
                                        U(ist,k) = S(ist,k)*T(ist,k);
                                        Q(ist,k) = T(ist,k).*S(ist,k); % T is already visit-weighted
                                        R(ist,k) = Q(ist,k)/T(ist,k);
                                    end
                                end
                            case SchedStrategy.PS
                                for c=1:C
                                    inchain = sn.inchain{c};
                                    for k=inchain
                                        T(ist,k) = lambda(c)*V(ist,k);
                                        U(ist,k) = S(ist,k)*T(ist,k);
                                    end
                                    %Nc = sum(sn.njobs(inchain)); % closed population
                                    Uden = min([1-GlobalConstants.FineTol,sum(U(ist,:))]);
                                    for k=inchain
                                        % geometric approximation truncated at the chain population:
                                        % the station's total queue Uden(1-Uden^Nc)/(1-Uden) split in
                                        % proportion to U(ist,k); for one class it is (U-U^(Nc+1))/(1-U).
                                        % The former per-class numerator U-U^(Nc+1) is zero at U = 1,
                                        % negative above it and, with several classes, not monotone in
                                        % U(ist,k), so the throughput bisection stalled or never converged
                                        Q(ist,k) = U(ist,k)*(1-Uden^sum(sn.njobs(inchain)))/(1-Uden);
                                        %Q(ist,k) = UN(ist,k)/(1-Uden);
                                        R(ist,k) = Q(ist,k)/T(ist,k);
                                    end
                                end
                            case {SchedStrategy.FCFS}
                                mu_ist = sn.rates(ist,1:K);
                                mu_ist(isnan(mu_ist))=0;
                                rho_ist_class = a1(ist,1:K)./(GlobalConstants.FineTol+sn.rates(ist,1:K));
                                rho_ist_class(isnan(rho_ist_class))=0;
                                lambda_ist = sum(a1(ist,:));
                                mi = sn.nservers(ist);
                                rho_ist = sum(rho_ist_class) / mi;
                                if rho_ist < 1-options.tol

                                    for k=1:K
                                        mubar(ist) = lambda_ist ./ rho_ist;
                                        c2(ist) = -1;
                                        for r=1:K
                                            if mu_ist(r)>0
                                                c2(ist) = c2(ist) + a1(ist,r)/lambda_ist * (mubar(ist)/mi/mu_ist(r))^2 * (scv(ist,r)+1 );
                                            end
                                        end
                                    end

                                    d2(ist) = 1 + rho_ist^2*(c2(ist)-1)/sqrt(mi) + (1 - rho_ist^2) *(sum(a2(ist,:))-1);
                                else
                                    for k=1:K
                                        Q(ist,k) = sn.njobs(k);
                                    end
                                    d2(ist) = 1;
                                end
                                for k=1:K
                                    T(ist,k) = a1(ist,k);
                                    U(ist,k) = T(ist,k) * S(ist,k) /sn.nservers(ist);
                                    R(ist,k) = Q(ist,k) ./ T(ist,k);
                                end

                        end
                end
            else % not a station
                switch sn.nodetype(ind)
                    case NodeType.Fork
                        line_error('LINE:unsupported:Fork', mfilename,'Fork nodes not supported yet by QNA solver.');
                end
            end
        end


        % splitting - update flow scvs
        for ist=1:M
            for jst=1:M
                if sn.nodetype(sn.stationToNode(jst)) ~= NodeType.Source
                    for r=1:K
                        for s=1:K
                            if rt((ist-1)*K+r, (jst-1)*K+s)>0
                                f2((ist-1)*K+r, (jst-1)*K+s) = 1 + rt((ist-1)*K+r, (jst-1)*K+s) * (d2(ist)-1);
                            end
                        end
                    end
                end
            end
        end
    xnew = [a1(:); a2(:)];
    end
end
