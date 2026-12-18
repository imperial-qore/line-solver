function [Wchain, STeff] = solver_amvald_forward(M, K, nservers, schedparam, lldscaling, cdscaling, jdscaling, sched, classprio, gamma, tau, Xchain_ref, Qchain_in, Xchain_in, Uchain_in, STchain_in, Vchain_in, Nchain_in, SCVchain_in, options, fjauxchain, relax)

% Xchain_ref is the throughput vector the tau differences were taken against.
% tau(s,r) = X_r(N-1_s) - Xchain_ref(r), so Xchain_ref(r) + tau(s,r) is an
% arrival-instant throughput from one and the same sweep; adding tau to the
% moving inner iterate instead mixes two sweeps and can exceed the service
% capacity. Empty when no Linearizer recursion runs, i.e. when tau is zero.
%
% fjauxchain is a (1,K) mask of chains that are open only because the fork-join
% transform made them so; empty or all-false means no chain is.
%
% relax (default false) turns on the saturation relaxation at the end of this
% function. solver_amvald sets it only on the rerun it makes when the plain
% iteration did not converge, so every model that converges without it keeps
% its answer bit for bit.

%Uhiprio = zeros(M,K); % utilization due to "permanent jobs" in DPS

if isempty(gamma)
    gamma = zeros(M,K);
end

if isempty(Xchain_ref)
    Xchain_ref = Xchain_in;
end

Nt = sum(Nchain_in(isfinite(Nchain_in)));
if all(isinf(Nchain_in))
    delta = 1;
else
    delta = (Nt - 1) / Nt;
end

deltaclass = (Nchain_in - 1) ./ Nchain_in;
deltaclass(isinf(Nchain_in)) = 1;

ocl = find(isinf(Nchain_in));
% Split the open chains into the EXOGENOUS ones and the fork-join auxiliary
% ones; only the former are open in the sense the arrival theorem means.
if nargin < 21 || isempty(fjauxchain)
    ocl_exo = ocl;
    ocl_aux = [];
else
    ocl_aux = ocl(fjauxchain(ocl));
    ocl_exo = ocl(~fjauxchain(ocl));
end
ccl = find(isfinite(Nchain_in) & Nchain_in>0);
nnzclasses = find(Nchain_in>0);
nnzclasses_eprio = cell(1,length(nnzclasses));
nnzclasses_hprio = cell(1,length(nnzclasses));
nnzclasses_ehprio = cell(1,length(nnzclasses));
nnzclasses_lprio = cell(1,length(nnzclasses));
if max(classprio) ~= min(classprio)
    for r = nnzclasses
        nnzclasses_eprio{r} = intersect(nnzclasses, find(classprio == classprio(r))); % equal prio
        nnzclasses_hprio{r} = intersect(nnzclasses, find(classprio < classprio(r))); % higher prio (lower value = higher priority)
        nnzclasses_ehprio{r} = intersect(nnzclasses, find(classprio <= classprio(r))); % equal or higher prio
        nnzclasses_lprio{r} = intersect(nnzclasses, find(classprio > classprio(r))); % strictly lower prio
    end
else
    for r = nnzclasses
    nnzclasses_eprio{r} = nnzclasses;
    nnzclasses_hprio{r} = [];
    nnzclasses_ehprio{r} = nnzclasses; % all classes tie, so HOL degenerates to FCFS
    nnzclasses_lprio{r} = [];
    end
end

%% evaluate lld and cd correction factors
totArvlQlenSeenByOpen = zeros(K,M,1);
interpTotArvlQlen = zeros(M,1);
totArvlQlenSeenByClosed = zeros(M,K);
stationaryQlen = zeros(M,K);
selfArvlQlenSeenByClosed = zeros(M,K);
for k=1:M
    % delta = (Nt-1)/Nt is the arrival theorem's CLOSED-population correction, so it
    % may deflate only the closed classes' share. An open class has no such
    % correction (deltaclass is 1 for it, and delta itself is forced to 1 when every
    % chain is open), and deflating its queue length is what makes a mixed model with
    % Nt = 1 read delta = 0 -- the multiserver term then evaluates at n = 1 and a
    % c-server station serves the open traffic as if it had ONE server, diverging
    % whenever the open demand exceeds it.
    % An MMT AUXILIARY chain is the exception and counts as CLOSED here: it is
    % open only as a modelling device, its arrivals being the sibling tasks of a job
    % drawn from the finite population, so the correction does apply to it.
    interpTotArvlQlen(k) = delta * (sum(Qchain_in(k,ccl)) + sum(Qchain_in(k,ocl_aux))) + sum(Qchain_in(k,ocl_exo));
    for r = nnzclasses
        selfArvlQlenSeenByClosed(k,r) = deltaclass(r) * Qchain_in(k,r); % qlen of same class as arriving one
        switch sched(k)
            case {SchedStrategy.HOL, SchedStrategy.FCFSPRPRIO}
                totArvlQlenSeenByOpen(r,k) = sum(Qchain_in(k,nnzclasses_ehprio{r}));
                totArvlQlenSeenByClosed(k,r) = deltaclass(r) * Qchain_in(k,r) + sum(Qchain_in(k,setdiff(nnzclasses_ehprio{r},r)));
            otherwise
                totArvlQlenSeenByOpen(r,k) = sum(Qchain_in(k,nnzclasses));
                totArvlQlenSeenByClosed(k,r) = deltaclass(r) * Qchain_in(k,r) + sum(Qchain_in(k,nnzclasses)) - Qchain_in(k,r);
        end
        stationaryQlen(k,r) = Qchain_in(k,r); % qlen of same class as arriving one
    end
end

%% all methods use limited-load dependent (LLD) and class-dependent (CD) corrections from QD-AMVA
if isempty(lldscaling)
    lldscaling = ones(M,ceil(Nt));
end

switch options.method
    case {'lin', 'qdlin'}
        if isempty(nnzclasses) || isempty(ccl)
            % gamma is populated only for closed classes, so with none the
            % Linearizer correction is identically zero and the lld term
            % degenerates to the uncorrected one.
            lldterm = pfqn_lldfun(1 + interpTotArvlQlen, lldscaling);
        else
            lldterm = ones(M,K);
            Ncl = Nchain_in(ccl); Ncl = Ncl(:); % |ccl| x 1
            for r=nnzclasses
                % Linearizer fraction correction seen by an arriving class-r
                % job, evaluated at every station: entry k uses gamma(r,k,:).
                gcorr = reshape(gamma(r,:,ccl), M, numel(ccl)) * Ncl - reshape(gamma(r,:,r), M, 1);
                lldterm(:,r) = pfqn_lldfun(1 + interpTotArvlQlen + gcorr, lldscaling);
            end
        end
    otherwise
        lldterm = pfqn_lldfun(1 + interpTotArvlQlen, lldscaling);
end

cdterm = ones(M,K);
switch options.method
    case {'lin', 'qdlin'}
        for r=nnzclasses
            if ~isempty(cdscaling)
                if isfinite(Nchain_in(r))
                    % self-fraction correction per station: entry k uses gamma(r,k,r)
                    gself = (Nchain_in(r) - 1) * reshape(gamma(r,:,r), M, 1);
                    cdterm(:,r) = pfqn_cdfun(1 + selfArvlQlenSeenByClosed + gself, cdscaling, r); % qd-amva class-dependence term beta_{i,r}
                else
                    % gamma is zero for open classes, so the correction vanishes
                    % (the (Nchain-1) factor would otherwise be Inf*0 = NaN)
                    cdterm(:,r) = pfqn_cdfun(1 + stationaryQlen, cdscaling, r); % qd-amva class-dependence term beta_{i,r}
                end
            end
        end
    otherwise
        for r=nnzclasses
            if ~isempty(cdscaling)
                if isfinite(Nchain_in(r))
                    cdterm(:,r) = pfqn_cdfun(1 + selfArvlQlenSeenByClosed, cdscaling, r); % qd-amva class-dependence term beta_{i,r}
                else
                    cdterm(:,r) = pfqn_cdfun(1 + stationaryQlen, cdscaling, r); % qd-amva class-dependence term beta_{i,r}
                end
            end
        end
end

% joint-dependence term eta_i (non-product-form). It is NOT evaluated like
% cdterm, and cannot be: beta_{k,r} reads only its OWN marginal, so the phantom
% +1 cdterm puts on the non-arriving classes is inert there, while eta reads the
% WHOLE occupancy row and every coordinate of the evaluation point matters. The
% arrival theorem gives the arriving class-r job ONE extra job of its own class
% and leaves the others at their full mean, so the point is
%   eta_k(Q_{k,1}, ..., 1 + delta_r Q_{k,r}, ..., Q_{k,R}),
% with only coordinate r shifted. Incrementing every coordinate made the tagged
% job count itself once per class and forced full support on a support-rank eta:
% on the IS+2xOI order-independent model it inflated the OI-AMVA misplaced-jobs
% error from 1.33% to 9.23% at N=(1,1) and from 0.35% to 5.92% at N=(3,3), the
% latter worse than the class-dependent closure that joint dependence exists to
% beat. Python had this right; MATLAB and the JAR did not. Only cd and jd are
% mutually exclusive per station, so at most one of cdterm/jdterm differs from 1
% at any station. See _kb/06-solver-catalog.md (joint-dependence section).
jdterm = ones(M,K);
if ~isempty(jdscaling)
    for r=nnzclasses
        jdarg = stationaryQlen; % every class s ~= r stays at its full mean Q_{k,s}
        if isfinite(Nchain_in(r))
            jdarg(:,r) = 1 + selfArvlQlenSeenByClosed(:,r);
            switch options.method
                case {'lin', 'qdlin'}
                    % Linearizer self-fraction correction, on the tagged class only
                    jdarg(:,r) = jdarg(:,r) + (Nchain_in(r) - 1) * reshape(gamma(r,:,r), M, 1);
            end
        else
            jdarg(:,r) = 1 + stationaryQlen(:,r);
        end
        jdterm(:,r) = pfqn_jdfun(jdarg, jdscaling, r);
    end
end

switch options.config.multiserver
    case 'softmin' % softmin on every station, may not always converge
        switch options.method
            case {'lin', 'qdlin'}
                g = 0;
                for r=ccl
                    g = g + ((Nt-1)/Nt) * Nchain_in(r) * gamma(ccl,:,r);
                end
                msterm = pfqn_lldfun(1 + interpTotArvlQlen + mean(g, 1)', [], nservers); % if native qd then account for multiserver in the correction terms
            otherwise
                msterm = pfqn_lldfun(1 + interpTotArvlQlen + (Nt-1)*mean(gamma(ccl,:), 1)', [], nservers); % if native qd then account for multiserver in the correciton terms
        end
    case 'seidmann'
        msterm = ones(M,1) ./ nservers(:);
        msterm(msterm==0) = 1; % infinite server case
    case 'default' % softmin on ps stations, seidmann on fcfs stations
        switch options.method
            case {'lin', 'qdlin'}
                g = 0;
                for r=ccl
                    g = g + ((Nt-1)/Nt) * Nchain_in(r) * gamma(ccl,:,r);
                end
                msterm = pfqn_lldfun(1 + interpTotArvlQlen + mean(g,1)', [], nservers); % if native qd then account for multiserver in the correction terms
            otherwise
                g = 0;
                for r=ccl
                    g = g + (Nt-1)*gamma(r,:);
                end
                msterm = pfqn_lldfun(1 + interpTotArvlQlen + mean(g), [], nservers); % if native qd then account for multiserver in the correction terms
        end        
        fcfstypeset = find(sched==SchedStrategy.FCFS | sched==SchedStrategy.SIRO | sched==SchedStrategy.LCFSPR);
        msterm(fcfstypeset) = 1 ./ nservers(fcfstypeset);
    case 'suri'
        msterm = ones(M,1); % No demand scaling; multiserver handled via suriFactor in Wchain
    otherwise
        line_error('LINE:unsupported:Method', mfilename,'Unrecognized multiserver approximation method');
end
% a finite pool solver_amvald re-marked INF (servers >= jobs) serves each job at full rate
msterm(sched == SchedStrategy.INF) = 1;

% Compute Suri correction factor per station
suriFactor = ones(M,1);
if strcmp(options.config.multiserver, 'suri')
    suri_alpha = 4.464;
    suri_beta = 0.676;
    for k=1:M
        c = nservers(k);
        if c > 1 && isfinite(c)
            rho_k = min(sum(Uchain_in(k,:), 'omitnan') / c, 1 - options.tol);
            if rho_k > 0
                suriFactor(k) = rho_k^(suri_alpha * (c^suri_beta - 1)) / c;
            else
                suriFactor(k) = 1 / c;
            end
        elseif isinf(c) || c == 0
            suriFactor(k) = 0;
        end
    end
end

Wchain = zeros(M,K);

STeff = zeros(size(STchain_in)); % effective service time
lldterm = repmat(lldterm, 1, K);
for r=nnzclasses
    for k=1:M
        STeff(k,r) = STchain_in(k,r) * lldterm(k,r) * msterm(k) * cdterm(k,r) * jdterm(k,r);
    end
end

%% if amva.qli or amva.fli, update now totArvlQlenSeenByClosed with STeff
switch options.method
    case 'qli' % Wang-Sevcik queue line
        infset = sched == SchedStrategy.INF;
        for k=1:M
            switch sched(k)
                case {SchedStrategy.HOL}
                    for r = nnzclasses
                        if Nchain_in(r) == 1
                            totArvlQlenSeenByClosed(k,r) = sum(Qchain_in(k,nnzclasses_ehprio{r})) - Qchain_in(k,r);
                        else
                            qlinum = STeff(k,r) * (1+sum(Qchain_in(k,nnzclasses_ehprio{r})) - Qchain_in(k,r));
                            qliden = sum(STeff(infset,r));
                            for m=1:M
                                qliden = qliden + STeff(m,r) * (1+sum(Qchain_in(m,nnzclasses_ehprio{r})) - Qchain_in(m,r));
                            end
                            totArvlQlenSeenByClosed(k,r) = sum(Qchain_in(k,nnzclasses_ehprio{r})) - (1/(Nchain_in(r)-1))*(Qchain_in(k,r) - qlinum/qliden);
                        end
                    end
                otherwise
                    for r = nnzclasses
                        if Nchain_in(r) == 1
                            totArvlQlenSeenByClosed(k,r) = sum(Qchain_in(k,nnzclasses)) - Qchain_in(k,r);
                        else
                            qlinum = STeff(k,r) * (1+sum(Qchain_in(k,nnzclasses)) - Qchain_in(k,r));
                            qliden = sum(STeff(infset,r));
                            for m=1:M
                                qliden = qliden + STeff(m,r) * (1+sum(Qchain_in(m,nnzclasses)) - Qchain_in(m,r));
                            end
                            totArvlQlenSeenByClosed(k,r) = sum(Qchain_in(k,nnzclasses)) - (1/(Nchain_in(r)-1))*(Qchain_in(k,r) - qlinum/qliden);
                        end
                    end
            end
        end
    case 'fli' % Wang-Sevcik fraction line
        infset = sched == SchedStrategy.INF;
        for k=1:M
            switch sched(k)
                case {SchedStrategy.HOL}
                    for r = nnzclasses
                        if Nchain_in(r) == 1
                            totArvlQlenSeenByClosed(k,r) = sum(Qchain_in(k,nnzclasses_ehprio{r})) - Qchain_in(k,r);
                        else
                            qlinum = STeff(k,r) * (1+sum(Qchain_in(k,nnzclasses_ehprio{r})) - Qchain_in(k,r));
                            qliden = sum(STeff(infset,r));
                            for m=1:M
                                qliden = qliden + STeff(m,r) * (1+sum(Qchain_in(m,nnzclasses_ehprio{r})) - Qchain_in(m,r));
                            end
                            totArvlQlenSeenByClosed(k,r) = sum(Qchain_in(k,nnzclasses_ehprio{r})) - (2/Nchain_in(r))*Qchain_in(k,r) + qlinum/qliden;
                        end
                    end
                otherwise
                    for r = nnzclasses
                        if Nchain_in(r) == 1
                            totArvlQlenSeenByClosed(k,r) = sum(Qchain_in(k,nnzclasses)) - Qchain_in(k,r);
                        else
                            qlinum = STeff(k,r) * (1+sum(Qchain_in(k,nnzclasses)) - Qchain_in(k,r));
                            qliden = sum(STeff(infset,r));
                            for m=1:M
                                qliden = qliden + STeff(m,r) * (1+sum(Qchain_in(m,nnzclasses)) - Qchain_in(m,r));
                            end
                            totArvlQlenSeenByClosed(k,r) = sum(Qchain_in(k,nnzclasses)) - (2/Nchain_in(r))*Qchain_in(k,r) + qlinum/qliden;
                        end
                    end

            end
        end
end

%% interlocked flow (Franks 1999, Eq. 4.7)
% A request cannot queue behind work that its own submission caused, so the
% arrival-instant queue drops the interlocked share of every other chain. The
% own-class term is never removed. IL is empty for every model but the layers
% of SolverLN, where it is set from the interlock path tables.
if isfield(options.config,'interlock_chain') && ~isempty(options.config.interlock_chain)
    IL = options.config.interlock_chain;
    if size(IL,1)~=K || size(IL,2)~=K
        line_error('LINE:input:Option', mfilename, sprintf('the interlock matrix is %dx%d but the model has %d chains.', size(IL,1), size(IL,2), K));
    end
    for k=1:M
        for r = nnzclasses
            ilqlen = 0;
            for s = nnzclasses
                if s ~= r
                    ilqlen = ilqlen + IL(r,s) * Qchain_in(k,s);
                end
            end
            if ilqlen > 0
                totArvlQlenSeenByClosed(k,r) = max(selfArvlQlenSeenByClosed(k,r), totArvlQlenSeenByClosed(k,r) - ilqlen);
            end
        end
    end
end

%% compute response times from current queue-lengths
for ir=1:length(nnzclasses)
    r=nnzclasses(ir);
    sd = nnzclasses;
    sd(ir)=[];
    %sdprio = setdiff(nnzclasses_ehprio{r},r);

    for k=1:M

        switch sched(k)
            case SchedStrategy.INF
                Wchain(k,r) = STeff(k,r);

            case SchedStrategy.PS
                switch options.method
                    case {'qd', 'lin', 'qdlin'} % QD-LIN interpolation
                        switch options.config.multiserver
                            case 'seidmann' % in this case, qd handles only lld and cd scalings
                                Wchain(k,r) = STeff(k,r) * (nservers(k)-1); % multi-server correction with serial think time, (1/nservers(k)) term already in STeff
                                if ismember(r,ocl)
                                    Wchain(k,r) = Wchain(k,r) + STeff(k,r) * (1 + totArvlQlenSeenByOpen(r,k));
                                else
                                    Wchain(k,r) = Wchain(k,r) + STeff(k,r) * (1 + totArvlQlenSeenByClosed(k,r) + Nchain_in(ccl)*permute(gamma(r,k,ccl),3:-1:1) - gamma(r,k,r));
                                end
                            case {'default','softmin'}
                                if ismember(r,ocl)
                                    Wchain(k,r) = STeff(k,r) * (1 + totArvlQlenSeenByOpen(r,k));
                                else
                                    switch options.method
                                        case {'lin', 'qdlin'} % Linearizer
                                            Wchain(k,r) = Wchain(k,r) + STeff(k,r) * (1 + totArvlQlenSeenByClosed(k,r) + Nchain_in(ccl)*permute(gamma(r,k,ccl),3:-1:1) - gamma(r,k,r));
                                        otherwise
                                            Wchain(k,r) = STeff(k,r) * (1 + totArvlQlenSeenByClosed(k,r) + (Nt-1)*gamma(r,k));
                                    end
                                end
                            case 'suri'
                                if ismember(r,ocl)
                                    Wchain(k,r) = STeff(k,r) * (1 + totArvlQlenSeenByOpen(r,k) * suriFactor(k));
                                else
                                    switch options.method
                                        case {'lin', 'qdlin'}
                                            Wchain(k,r) = STeff(k,r) * (1 + (totArvlQlenSeenByClosed(k,r) + Nchain_in(ccl)*permute(gamma(r,k,ccl),3:-1:1) - gamma(r,k,r)) * suriFactor(k));
                                        otherwise
                                            Wchain(k,r) = STeff(k,r) * (1 + (totArvlQlenSeenByClosed(k,r) + (Nt-1)*gamma(r,k)) * suriFactor(k));
                                    end
                                end
                        end
                    otherwise
                        switch options.config.multiserver
                            case 'seidmann'
                                Wchain(k,r) = STeff(k,r) * (nservers(k)-1); % multi-server correction with serial think time, (1/nservers(k)) term already in STeff
                                if ismember(r,ocl)
                                    Wchain(k,r) = Wchain(k,r) + STeff(k,r) * (1 + totArvlQlenSeenByOpen(r,k));
                                else
                                    Wchain(k,r) = Wchain(k,r) + STeff(k,r) * (1 + totArvlQlenSeenByClosed(k,r) + (Nt-1)*gamma(r,k));
                                end
                            case {'default','softmin'}
                                if ismember(r,ocl)
                                    Wchain(k,r) = Wchain(k,r) + STeff(k,r) * (1 + totArvlQlenSeenByOpen(r,k));
                                else
                                    Wchain(k,r) = Wchain(k,r) + STeff(k,r) * (1 + totArvlQlenSeenByClosed(k,r) + (Nt-1)*gamma(r,k));
                                end
                            case 'suri'
                                if ismember(r,ocl)
                                    Wchain(k,r) = STeff(k,r) * (1 + totArvlQlenSeenByOpen(r,k) * suriFactor(k));
                                else
                                    Wchain(k,r) = STeff(k,r) * (1 + (totArvlQlenSeenByClosed(k,r) + (Nt-1)*gamma(r,k)) * suriFactor(k));
                                end
                        end
                end

            case SchedStrategy.DPS
                w = schedparam; % DPS weight
                tss = Inf; % time-scale separation threshold, this was originally at 5, presently it is disabled

                if nservers(k) > 1
                    % Multi-server DPS: seidmann-style correction
                    % STeff already contains 1/nservers(k) factor from chain aggregation
                    Wchain(k,r) = STeff(k,r) * (nservers(k) - 1); % serial think time correction
                end

                Wchain(k,r) = Wchain(k,r) + STeff(k,r) * (1 + selfArvlQlenSeenByClosed(k,r)); % class-r
                for s=sd  % slowdown due to classes s!=r
                    if w(k,s) == w(k,r) % handle gracefully 0/0 case
                        Wchain(k,r) = Wchain(k,r) + STeff(k,r) * stationaryQlen(k,s);
                    elseif w(k,s)/w(k,r)<=tss
                        Wchain(k,r) = Wchain(k,r) + STeff(k,r) * stationaryQlen(k,s) * w(k,s)/w(k,r);
                    elseif w(k,s)/w(k,r)>tss
                        % if there is time-scale separation, do nothing
                        % all is accounted for by 1/(1-Uhiprio)
                    end
                end

            case {SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.LCFSPR}
                if STeff(k,r) > 0
                    Uchain_r = Uchain_in ./ repmat(Xchain_in,M,1) .* repmat(Xchain_ref + tau(r,:),M,1); % utilization seen at arrival

                    if nservers(k)>1
                        deltaclass_r = ones(size(Xchain_in));
                        deltaclass_r(r) = deltaclass(r);
                        % all-servers-busy is a station property, so Bk reads the TOTAL utilization for every class;
                        % a per-class rho_s^(c-1) vanishes with K classes and lets the station exceed its capacity
                        Utot = sum(deltaclass_r .* Xchain_in .* Vchain_in(k,:) .* STeff(k,:)); % in 0-1 as a utilization
                        % NOT Rolia's U^c (MOL as in Franks-Woodside MASCOTS'04 eq. 5): steeper at U=1, the fixed point
                        % stops converging on a saturated station (see _kb/06-solver-catalog.md, Bk bullet)
                        if Utot < 0.75 % light-load case
                            Bk = Utot * ones(1,K);
                        else % high-load case
                            % Bk is P(all servers busy): a transient Utot > 1 must not be raised to c-1
                            % (it diverged a saturated station, see _kb/06-solver-catalog.md)
                            Bk = min(Utot,1)^(nservers(k)-1) * ones(1,K);
                        end
                    else
                        Bk = ones(1,K);
                    end

                    if nservers(k)==1 && (~isempty(lldscaling) || ~isempty(cdscaling) || ~isempty(jdscaling))
                        switch options.config.highvar % high SCV
                            case 'hvmva'
                                Wchain(k,r) = STeff(k,r) * (1-sum(Uchain_r(k,ccl)));
                                for s=ccl
                                    Wchain(k,r) = Wchain(k,r) + STeff(k,s) * Uchain_r(k,s) * (1 + SCVchain_in(k,s))/2; % high SCV
                                end
                            otherwise % default
                                Wchain(k,r) = STeff(k,r);
                        end
                        if any(ismember(ocl,r))
                            Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * stationaryQlen(k,r) + STeff(k,sd)*stationaryQlen(k,sd)');
                        else
                            switch options.method
                                %case {'default', 'amva.lin', 'lin', 'amva.qdlin','qdlin'} % Linearizer
                                %    Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * selfArvlQlenSeenByClosed(k,r) + STeff(k,sd)*stationaryQlen(k,sd)') + (STeff(k,ccl).*Nchain(ccl)*permute(gamma(r,k,ccl),3:-1:1) - STeff(k,r)*gamma(r,k,r));
                                %case {'default', 'amva.lin', 'lin', 'amva.qdlin', 'qdlin'}
                                %    fraction = Qchain_in ./ repmat(Nchain_in, size(Qchain_in, 1), 1);
                                %    Wchain(k, r) = Wchain(k, r) + STeff(k, r) * (Nchain_in(ccl) * fraction(k, ccl)' - fraction(k, r)) + STeff(k, r) * (Nchain_in(ccl)*permute(gamma(r,k,ccl),3:-1:1) - gamma(r,k,r));
                                otherwise
                                    Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * selfArvlQlenSeenByClosed(k,r) + STeff(k,sd)*stationaryQlen(k,sd)');
                            end
                        end
                    else
                        switch options.config.multiserver
                            case 'softmin'
                                % own service is the full S = STeff/msterm; of the nB jobs found, softmin(n,c)-1 hold other
                                % servers, so only (nB+1-softmin)/nB of the backlog queues. With one class this is S(1+nB)/softmin
                                if any(ismember(ocl,r))
                                    selfQ = stationaryQlen(k,r);
                                else
                                    selfQ = selfArvlQlenSeenByClosed(k,r);
                                end
                                nB = selfQ + sum(stationaryQlen(k,sd));
                                Wq = STeff(k,r) * selfQ + STeff(k,sd) * stationaryQlen(k,sd)';
                                Wchain(k,r) = STeff(k,r) / msterm(k);
                                if nB > 0
                                    Wchain(k,r) = Wchain(k,r) + Wq * max(0, nB + 1 - 1/msterm(k)) / nB;
                                end
                            case {'default','seidmann'}
                                Wchain(k,r) = STeff(k,r) * (nservers(k)-1); % multi-server correction with serial think time, (1/nservers(k)) term already in STeff
                                Wchain(k,r) = Wchain(k,r) + STeff(k,r); % high SCV
                                if any(ismember(ocl,r))
                                    Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * deltaclass(r) * stationaryQlen(k,r)*Bk(r) + STeff(k,sd).*Bk(sd)*stationaryQlen(k,sd)');
                                else
                                    % FCFS approximation + reducing backlog proportionally to server utilizations; somewhat similar to
                                    % Rolia-Sevcik -  method of layers - Sec IV. (1/nservers(k)) term already in STeff
                                    switch options.method
                                        %case {'default', 'amva.lin', 'lin', 'amva.qdlin','qdlin'} % Linearizer
                                        %    Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * selfArvlQlenSeenByClosed(k,r)*Bk(r) + STeff(k,sd).*Bk(sd)*stationaryQlen(k,sd)') + (STeff(k,ccl).*Nchain(ccl)*permute(gamma(r,k,ccl),3:-1:1) - STeff(k,r)*gamma(r,k,r));
                                        otherwise
                                            Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * selfArvlQlenSeenByClosed(k,r)*Bk(r) + STeff(k,sd).*Bk(sd)*stationaryQlen(k,sd)');
                                    end
                                end
                            case 'suri'
                                % Suri multiserver: W = S * (1 + L_m * suriFactor)
                                Wchain(k,r) = STeff(k,r);
                                if any(ismember(ocl,r))
                                    L_m = deltaclass(r) * stationaryQlen(k,r);
                                    for s=sd
                                        L_m = L_m + stationaryQlen(k,s);
                                    end
                                    Wchain(k,r) = Wchain(k,r) + STeff(k,r) * L_m * suriFactor(k);
                                else
                                    L_m = selfArvlQlenSeenByClosed(k,r);
                                    for s=sd
                                        L_m = L_m + stationaryQlen(k,s);
                                    end
                                    Wchain(k,r) = Wchain(k,r) + STeff(k,r) * L_m * suriFactor(k);
                                end
                        end
                    end
                end

            case {SchedStrategy.FCFSPRPRIO} % preemptive-resume priority (PRIOMVA)
                % Chandy-Lakshmi [ChaL83] applied where it was derived: a job in
                % service IS preempted by a higher-priority arrival. Two terms
                % separate this arm from the HOL arm below.
                %  (a) no non-preemptive residual -- the lower-priority job found
                %      in service is preempted, so it delays nobody;
                %  (b) the tagged job's OWN service is interrupted too, so it is
                %      scaled by 1/(1-sigma_{k-1}) as well as the queued work.
                % Together these give the classical preemptive-resume result
                %      E[T_k] = E[S_k]/(1-sigma_{k-1}) + <queued>/(1-sigma_{k-1}).
                %
                % ACCURACY, measured 2026-08-19 against SolverCTMC on closed two-class
                % networks (one FCFSPRPRIO station, one PS station):
                %   N=[1 1]  1.8%% QLen / 2.6%% RespT      N=[2 2]  28.6%% / 44.1%%
                %   N=[2 1]  7.5%% / 5.6%%                 N=[3 2]  59.9%% / 108%%
                % The error grows with population and is dominated by prioScaling, not
                % by the two terms above: LINE's existing HOL arm, measured the same way
                % on the same models, is no better (7.5/9.5, 9.0/8.4, 32.1/54.0,
                % 59.4/139.3). Treat both as indicative at high utilization; see [EagL88],
                % which is a study of exactly this approximation's accuracy.
                if STeff(k,r) > 0
                    if nservers(k) > 1
                        line_error('LINE:unsupported:MultiServer', mfilename, sprintf(['Station %d uses FCFSPRPRIO with %d servers. The ' ...
                            'preemptive-resume priority arm (priomva) is implemented for single-server ' ...
                            'stations only; use SolverCTMC or SolverSSA for multiserver PRS.'], k, nservers(k)));
                    end

                    % higher-priority utilization seen at the arrival instant
                    UHigherPrio = 0;
                    for h = nnzclasses_hprio{r}
                        UHigherPrio = UHigherPrio + Vchain_in(k,h)*STeff(k,h)*(Xchain_ref(h)+tau(r,h));
                    end
                    prioScaling = min([max([options.tol,1-UHigherPrio]),1-options.tol]);

                    % work of EQUAL OR HIGHER priority already queued ahead
                    sdprio = setdiff(nnzclasses_ehprio{r}, r);
                    if any(ismember(ocl,r))
                        queuedAhead = STeff(k,r) * stationaryQlen(k,r) + STeff(k,sdprio)*stationaryQlen(k,sdprio)';
                    else
                        queuedAhead = STeff(k,r) * selfArvlQlenSeenByClosed(k,r) + STeff(k,sdprio)*stationaryQlen(k,sdprio)';
                    end

                    Wchain(k,r) = (STeff(k,r) + queuedAhead) / prioScaling;
                end

            case {SchedStrategy.HOL} % non-preemptive priority
                if STeff(k,r) > 0
                    Uchain_r = Uchain_in ./ repmat(Xchain_in,M,1) .* repmat(Xchain_ref + tau(r,:),M,1); % utilization seen at arrival
                    % softmin and suri leave STeff above S/c, so the priority utilization and residual use the per-server time
                    STps = STeff(k,:);
                    if nservers(k)>1 && isfinite(nservers(k)) && any(strcmp(options.config.multiserver,{'softmin','suri'}))
                        STps = STeff(k,:) / msterm(k) / nservers(k);
                    end

                    switch options.config.np_priority
                        case {'default','cl'} % Chandy-Lakshmi [ChaL83], in the arrival-instant
                                              % utilization form of Eager-Lipscomb [EagL88]
                            UHigherPrio=0;
                            for h=nnzclasses_hprio{r}
                                UHigherPrio = UHigherPrio + Vchain_in(k,h)*STps(h)*(Xchain_ref(h)+tau(r,h));
                            end
                            prioScaling = min([max([options.tol,1-UHigherPrio]),1-options.tol]);
                        case 'shadow' % Sevcik's shadow server
                            UHigherPrio=0;
                            for h=nnzclasses_hprio{r}
                                UHigherPrio = UHigherPrio + Vchain_in(k,h)*STps(h)*Xchain_ref(h);
                            end
                            prioScaling = min([max([options.tol,1-UHigherPrio]),1-options.tol]);
                    end

                    if nservers(k)>1
                        % all-servers-busy is a station property: Bk reads the TOTAL utilization, the same for every class.
                        % default/seidmann use the FCFS factor itself (arrival discount on r only, power c-1, STeff already
                        % per server), so a station whose classes all tie in priority reproduces FCFS exactly
                        if strcmp(options.config.multiserver,'softmin')
                            Utot = sum(deltaclass .* Xchain_in .* Vchain_in(k,:) .* STeff(k,:)); % in 0-1 as a utilization
                        else
                            deltaclass_r = ones(size(Xchain_in));
                            deltaclass_r(r) = deltaclass(r);
                            Utot = sum(deltaclass_r .* Xchain_in .* Vchain_in(k,:) .* STeff(k,:)); % in 0-1 as a utilization
                        end
                        if Utot < 0.75 % light-load case
                            switch options.config.multiserver
                                case {'softmin','default','seidmann'}
                                    Bk = Utot * ones(1,K);
                                case 'suri'
                                    Bk = ones(1,K); % not used; suriFactor handles multiserver correction
                            end
                        else % high-load case
                            switch options.config.multiserver
                                case 'softmin'
                                    Bk = min(Utot,1)^nservers(k) * ones(1,K); % Rolia
                                case {'default','seidmann'}
                                    Bk = min(Utot,1)^(nservers(k)-1) * ones(1,K); % Rolia, as at FCFS, capped as a probability
                                case 'suri'
                                    Bk = ones(1,K); % not used; suriFactor handles multiserver correction
                            end
                        end
                    else
                        Bk = ones(1,K);
                    end

                    % Work of EQUAL OR HIGHER priority queued ahead of the arriving job. It is
                    % disjoint from the 1/prioScaling inflation, which counts only the higher
                    % priority work that overtakes the job while it waits; see _kb/06-solver-catalog.md
                    sdprio = setdiff(nnzclasses_ehprio{r}, r);

                    % Non-preemptive residual: the job found in service may have strictly
                    % lower priority and is not preempted, so it is in neither of the above
                    npResidual = 0;
                    if ~strcmp(options.config.highvar,'hvmva') % hvmva already spans every class
                        for l=nnzclasses_lprio{r}
                            npResidual = npResidual + Vchain_in(k,l)*STps(l)*(Xchain_ref(l)+tau(r,l)) * STps(l) * Bk(l);
                        end
                    end

                    if nservers(k)==1 && (~isempty(lldscaling) || ~isempty(cdscaling) || ~isempty(jdscaling))
                        switch options.config.highvar % high SCV
                            case 'hvmva'
                                Wchain(k,r) = STeff(k,r) * (1-sum(Uchain_r(k,ccl)));
                                for s=ccl
                                    UHigherPrio_s=0;
                                    for h=nnzclasses_hprio{s}
                                        UHigherPrio_s = UHigherPrio_s + Vchain_in(k,h)*STeff(k,h)*(Xchain_ref(h)+tau(r,h));
                                    end
                                    prioScaling_s = min([max([options.tol,1-UHigherPrio_s]),1-options.tol]);
                                    Wchain(k,r) = Wchain(k,r) + (STeff(k,s) / prioScaling_s) * Uchain_r(k,s) * (1 + SCVchain_in(k,s))/2; % high SCV correction
                                end
                            otherwise % default
                                Wchain(k,r) = STeff(k,r);
                        end

                        if any(ismember(ocl,r))
                            Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * stationaryQlen(k,r) + STeff(k,sdprio)*stationaryQlen(k,sdprio)' + npResidual) / prioScaling;
                        else
                            Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * selfArvlQlenSeenByClosed(k,r) + STeff(k,sdprio)*stationaryQlen(k,sdprio)' + npResidual) / prioScaling;
                        end
                    else
                        switch options.config.multiserver
                            case 'softmin'
                                % own service is the full S (STeff/msterm): only the backlog sees softmin(n,c), discounted by Bk
                                Wchain(k,r) = STps(r) * nservers(k); % own service is not overtaken
                                if any(ismember(ocl,r))
                                    Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * stationaryQlen(k,r) * Bk(r) + STeff(k,sdprio) * (stationaryQlen(k,sdprio) .* Bk(sdprio))' + npResidual) / prioScaling;
                                else
                                    % FCFS approximation + reducing backlog proportionally to server utilizations; somewhat similar to
                                    % Rolia-Sevcik -  method of layers - Sec IV.
                                    Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * selfArvlQlenSeenByClosed(k,r) * Bk(r) + STeff(k,sdprio) * (stationaryQlen(k,sdprio) .* Bk(sdprio))' + npResidual) / prioScaling;
                                end
                            case {'default','seidmann'}
                                Wchain(k,r) = STeff(k,r) * (nservers(k)-1); % multi-server correction with serial think time, (1/nservers(k)) term already in STeff
                                Wchain(k,r) = Wchain(k,r) + STeff(k,r); % own service is not overtaken
                                if any(ismember(ocl,r))
                                    Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * stationaryQlen(k,r)*Bk(r) + STeff(k,sdprio).*Bk(sdprio)*stationaryQlen(k,sdprio)' + npResidual)/prioScaling;
                                else
                                    Wchain(k,r) = Wchain(k,r) + (STeff(k,r) * selfArvlQlenSeenByClosed(k,r)*Bk(r) + STeff(k,sdprio).*Bk(sdprio)*stationaryQlen(k,sdprio)' + npResidual)/prioScaling;
                                end
                            case 'suri'
                                % Suri multiserver: W = S + (queued work) * suriFactor / prioScaling
                                Wchain(k,r) = STeff(k,r);
                                if any(ismember(ocl,r))
                                    Wchain(k,r) = Wchain(k,r) + ((STeff(k,r) * stationaryQlen(k,r) + STeff(k,sdprio)*stationaryQlen(k,sdprio)') * suriFactor(k) + npResidual) / prioScaling;
                                else
                                    Wchain(k,r) = Wchain(k,r) + ((STeff(k,r) * selfArvlQlenSeenByClosed(k,r) + STeff(k,sdprio)*stationaryQlen(k,sdprio)') * suriFactor(k) + npResidual) / prioScaling;
                                end
                        end
                    end
                end

        end
    end
end

%% fixed-point-preserving relaxation at a loaded FCFS multiserver station
% Only on solver_amvald's rerun of a non-converged solve (relax = true).
% Near saturation Bk = min(U,1)^(c-1) makes W a very steep function of the
% throughput (slope ~ (c-1)*Bk), and the 0.5 under-relaxation of the outer loop
% cannot contain it: Delay Z=2 + FCFS c=24 S=10 N=72 ('qd') cycles with period
% 3 (X 2.741 -> 2.138 -> 3.661) and the answer depends on iter_max. The waiting
% time is therefore moved from the one the previous iterate implies,
% Q_in/(X_in*V), towards the new one by theta = 1/(1+(c-1)*min(U,1)^(c-1)),
% the inverse of that slope. Every fixed point of the loop has
% Q = X*V*W, so the relaxation leaves the fixed points where they were and
% changes only the path to them (and so, where there are several, which one is
% reached). U is the station load of the previous iterate.
if nargin >= 22 && ~isempty(relax) && relax
    switch options.config.multiserver
        case {'default','seidmann'}
            for k=1:M
                if isfinite(nservers(k)) && nservers(k) > 1 && ...
                        any(sched(k) == [SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.LCFSPR])
                    Uk = sum(Xchain_in(nnzclasses) .* Vchain_in(k,nnzclasses) .* STeff(k,nnzclasses));
                    if Uk >= 0.75
                        theta = 1 / (1 + (nservers(k)-1) * min(Uk,1)^(nservers(k)-1));
                        for r=ccl
                            if Xchain_in(r) > 0 && Vchain_in(k,r) > 0
                                Wprev = Qchain_in(k,r) / (Xchain_in(r) * Vchain_in(k,r));
                                Wchain(k,r) = Wprev + theta * (Wchain(k,r) - Wprev);
                            end
                        end
                    end
                end
            end
    end
end
end
