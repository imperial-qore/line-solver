function [Q,U,R,T,C,X,lG,totiter,converged] = solver_amvald(sn, Lchain,STchain,Vchain,alpha,Nchain,SCVchain,refstatchain, options)
totiter = 0;
max_totiter = min(options.iter_max, 10000); % Hard cap for stability

M = sn.nstations;
K = sn.nchains;
Nt = sum(Nchain(isfinite(Nchain)));
delta  = (Nt - 1) / Nt;
deltaclass = (Nchain - 1) ./ Nchain;
deltaclass(isinf(Nchain)) = 1;
tol = options.iter_tol;
nservers = sn.nservers;
schedparam = sn.schedparam;
lldscaling = sn.lldscaling;
cdscaling = sn.cdscaling;
jdscaling = sn.jdscaling;
sched = sn.sched;
% The forward pass is indexed by CHAIN, so each chain takes the highest priority
% (lowest value) of its classes; reading sn.classprio by chain index paired a
% chain with an unrelated class whenever class switching merged classes.
classprio = zeros(1,K);
for c = 1:K
    inchain = sn.chains(c,:) > 0;
    if any(inchain)
        classprio(c) = min(sn.classprio(inchain));
    end
end

% A station with at least as many servers as the closed jobs that can ever reach it never
% queues, whatever its (single-server-per-job) discipline, so the forward pass treats it
% as the exact delay it is. The multiserver terms err there: a 6-server FCFS station
% visited by 4 jobs read R = 1.177 against the exact S = 1.1085, enough to give each
% layer of an LQN its own chain throughput. Load-, class- and joint-dependent stations
% keep their own rates and are excluded.
schedfw = sched;
for k = 1:M
    vis = Vchain(k,:) > 0 & STchain(k,:) > 0;
    if ~isfinite(nservers(k)) || ~any(vis) || any(isinf(Nchain(vis))) || sum(Nchain(vis)) > nservers(k)
        continue;
    end
    if ~any(sched(k) == [SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.LCFS, SchedStrategy.LCFSPR, ...
            SchedStrategy.PS, SchedStrategy.HOL, SchedStrategy.FCFSPRPRIO])
        continue;
    end
    hasLD = ~isempty(lldscaling) && size(lldscaling,1) >= k && any(lldscaling(k,:) ~= 1);
    hasCD = ~isempty(cdscaling) && numel(cdscaling) >= k && ~isempty(cdscaling{k});
    hasJD = ~isempty(jdscaling) && numel(jdscaling) >= k && ~isempty(jdscaling{k});
    if ~hasLD && ~hasCD && ~hasJD
        schedfw(k) = SchedStrategy.INF;
    end
end

% Which chains are open only because the fork-join transform made them so.
% A chain qualifies when EVERY class in it is an MMT auxiliary class: the
% transform gives the auxiliaries a chain of their own, and a chain mixing the
% two would carry real exogenous traffic that must not be deflated. Empty on
% every model the user actually wrote, and the forward pass then behaves
% exactly as before.
fjauxchain = false(1,K);
if isfield(sn,'fjauxclass') && any(sn.fjauxclass)
    for c = 1:K
        members = find(sn.chains(c,:));
        members = members(members <= length(sn.fjauxclass));
        fjauxchain(c) = ~isempty(members) && all(sn.fjauxclass(members));
    end
end

Uchain = zeros(M,K);
Tchain = zeros(M,K);
Cchain_s = zeros(1,K);
% Initialized so an early wall-clock timeout (options.timeout) that breaks before
% any forward evaluation still yields a valid empty result instead of erroring.
Wchain = zeros(M,K);
Rchain = zeros(M,K);
STeff = STchain;

%% initialize Q,X, U
Qchain = options.init_sol;
if ~isempty(Qchain) && ~isequal(size(Qchain), [M K])
    % stale warm-start hint from a different station/chain basis
    Qchain = [];
end
if isempty(Qchain)
    % balanced initialization
    Qchain = ones(M,K);
    Qchain = Qchain ./ repmat(sum(Qchain,1),size(Qchain,1),1) .* repmat(Nchain,size(Qchain,1),1);
    Qchain(isinf(Qchain))=0; % open classes
    for r=find(isinf(Nchain)) % open classes
        Qchain(refstatchain(r),r)=0;
    end
end

nnzclasses = find(Nchain>0);
Xchain = 1./sum(STchain,1);
for r=find(isinf(Nchain)) % open classes
    if STchain(refstatchain(r),r) > 0
        Xchain(r) = 1 ./ STchain(refstatchain(r),r);
    else
        % Open chain with no arrivals (e.g. Disabled source arrival): the
        % throughput is 0, not 1/0 = Inf. An Inf here poisons the FCFS
        % utilization renormalization below and zeroes the utilization of
        % the other, active open classes.
        Xchain(r) = 0;
    end
end

for k=1:M
    for r=nnzclasses
        if isinf(nservers(k)) % infinite server
            Uchain(k,r) = Vchain(k,r)*STchain(k,r)*Xchain(r);
        else
            Uchain(k,r) = Vchain(k,r)*STchain(k,r)*Xchain(r)/nservers(k);
        end
    end
end

switch options.method
    case {'lin','qdlin'}
        gamma = zeros(K,M,K); % class-based customer fraction corrections
        tau = zeros(K,K); % throughput difference
        hasTau = true;
    otherwise
        gamma = zeros(K,M); % total customer fraction corrections
        tau = zeros(K,K); % throughput difference
        hasTau = false;
end

%% main loop
omicron = 0.5; % under-relaxation parameter
inner_resid = Inf; % residual of the last population-N sweep, drives `converged`
outer_iter = 0;
LineConsole.loop('running the AMVA fixed point (tolerance %g)', tol);
while (outer_iter < 2 || max(max(abs(Qchain-QchainOuter_1))) > tol) && outer_iter < sqrt(options.iter_max) && totiter <= max_totiter && ~lineTimeoutExceeded(options)
    outer_iter = outer_iter + 1;
    QchainOuter_1 = Qchain;
    XchainOuter_1 = Xchain;
    UchainOuter_1 = Uchain;
    % baseline the tau differences below are taken against; see solver_amvald_forward
    if hasTau
        Xchain_ref = XchainOuter_1;
    else
        Xchain_ref = [];
    end

    if isfinite(Nt) && Nt>0
        switch options.method
            %case {'aql','qdaql'}
            %line_error(mfilename,'AQL is currently disabled in SolverMVA, please use the SolverJMT implementation (method jmva.aql).');
            case {'lin','qdlin'}
                % iteration at population N-1_s
                for s=1:K
                    if isfinite(Nchain(s)) % don't recur on open classes
                        iter_s = 0;
                        Nchain_s = oner(Nchain,s);
                        Qchain_s = Qchain * (Nt-1)/Nt;
                        Xchain_s = Xchain * (Nt-1)/Nt;
                        Uchain_s = Uchain * (Nt-1)/Nt;
                        while (iter_s < 2 || max(max(abs(Qchain_s-Qchain_s_1))) > tol) && iter_s <= sqrt(options.iter_max) && ~lineTimeoutExceeded(options)
                            iter_s = iter_s + 1;

                            Qchain_s_1 = Qchain_s;
                            Xchain_s_1 = Xchain_s;
                            Uchain_s_1 = Uchain_s;

                            [Wchain_s, STeff_s] = solver_amvald_forward(M, K, nservers, schedparam, lldscaling, cdscaling, jdscaling, schedfw, classprio, gamma, tau, Xchain_ref, Qchain_s_1, Xchain_s_1, Uchain_s_1, STchain, Vchain, Nchain_s, SCVchain, options, fjauxchain);
                            totiter = totiter + 1;
                            if totiter >= max_totiter
                                break
                            end

                            %% update other metrics
                            for r=nnzclasses
                                if sum(Wchain_s(:,r)) == 0
                                    Xchain_s(r) = 0;
                                else
                                    if isinf(Nchain_s(r))
                                        Cchain_s(r) = Vchain(:,r)' * Wchain_s(:,r);
                                        % X(r) remains constant
                                    elseif Nchain(r)==0
                                        Xchain_s(r) = 0;
                                        Cchain_s(r) = 0;
                                    else
                                        Cchain_s(r) = Vchain(:,r)' * Wchain_s(:,r);
                                        Xchain_s(r) = omicron * Nchain_s(r) / Cchain_s(r) + (1-omicron) * Xchain_s_1(r);
                                    end
                                end
                                for k=1:M
                                    Rchain_s(k,r) = Vchain(k,r) * Wchain_s(k,r);
                                    Qchain_s(k,r) = omicron * Xchain_s(r) * Vchain(k,r) * Wchain_s(k,r) + (1-omicron) * Qchain_s_1(k,r);
                                    Tchain_s(k,r) = Xchain_s(r) * Vchain(k,r);
                                    Uchain_s(k,r) = omicron * Vchain(k,r) * STeff_s(k,r) * Xchain_s(r) + (1-omicron) * Uchain_s_1(k,r);
                                end
                            end
                        end

                        % Gamma update: only 'lin' takes the per-class form, 'qdlin'
                        % included takes the class-aggregate one. Do NOT add 'qdlin'
                        % to the 'lin' case without re-baselining the AMVA goldens.
                        % see _kb/06-solver-catalog.md (MVA section) for why.
                        switch options.method
                            case {'lin'}
                                for k=1:M
                                    for r=nnzclasses
                                        if ~isinf(Nchain(r)) && Nchain_s(r)>0
                                            gamma(s,k,r) = Qchain_s_1(k,r)./Nchain_s(r) - QchainOuter_1(k,r)./Nchain(r);
                                        end
                                    end
                                end
                            case {'qdlin'} % class-aggregate correction, see note above
                                for k=1:M
                                    gamma(s,k) = sum(Qchain_s_1(k,:),2)/(Nt-1) - sum(QchainOuter_1(k,:),2)/Nt;
                                end
                            otherwise
                                for k=1:M
                                    gamma(s,k) = sum(Qchain_s_1(k,:),2)/(Nt-1) - sum(QchainOuter_1(k,:),2)/Nt;
                                end
                        end

                        for r=nnzclasses
                            tau(s,r) = Xchain_s_1(r) - XchainOuter_1(r); % save throughput for priority AMVA
                        end
                    end
                    % Check if iteration limit exceeded (break out of for s loop)
                    if totiter >= max_totiter
                        break
                    end
                end
        end
    end
    % Check if iteration limit exceeded (break out of outer while loop)
    if totiter >= max_totiter
        break
    end

    iter = 0;
    % iteration at population N
    while (iter < 2 || max(max(abs(Qchain-Qchain_1))) > tol) && iter <= sqrt(options.iter_max) && ~lineTimeoutExceeded(options)
        iter = iter + 1;

        Qchain_1 = Qchain;
        Xchain_1 = Xchain;
        Uchain_1 = Uchain;

        [Wchain, STeff] = solver_amvald_forward(M, K, nservers, schedparam, lldscaling, cdscaling, jdscaling, schedfw, classprio, gamma, tau, Xchain_ref, Qchain_1, Xchain_1, Uchain_1, STchain, Vchain, Nchain, SCVchain, options, fjauxchain);
        totiter = totiter + 1;
        if totiter >= max_totiter
            break
        end


        %% update other metrics
        for r=nnzclasses
            if sum(Wchain(:,r)) == 0
                Xchain(r) = 0;
            else
                if isinf(Nchain(r))
                    Cchain_s(r) = Vchain(:,r)'*Wchain(:,r);
                    % X(r) remains constant
                elseif Nchain(r)==0
                    Xchain(r) = 0;
                    Cchain_s(r) = 0;
                else
                    Cchain_s(r) = Vchain(:,r)'*Wchain(:,r);
                    Xchain(r) = omicron * Nchain(r) / Cchain_s(r) + (1-omicron) *Xchain_1(r);
                end
            end
            for k=1:M
                Rchain(k,r) = Vchain(k,r) * Wchain(k,r);
                Qchain(k,r) = omicron * Xchain(r) * Vchain(k,r) * Wchain(k,r) + (1-omicron) * Qchain_1(k,r);
                Tchain(k,r) = Xchain(r) * Vchain(k,r);
                Uchain(k,r) = omicron * Vchain(k,r) * STeff(k,r) * Xchain(r) + (1-omicron) * Uchain_1(k,r);
            end
        end
        inner_resid = max(max(abs(Qchain - Qchain_1)));
        LineConsole.iter(totiter, 'AMVA sweep %d: queue-length residual %.3e, X = %.6g', ...
            totiter, inner_resid, sum(Xchain(isfinite(Xchain))));
    end
end


% the next block is a coarse approximation for LD and CD, would need
% cdterm and qterm in it but these are hidden within the iteration calls
for k=1:M
    for r=1:K
        if Vchain(k,r) * STeff(k,r) >0
            switch sn.sched(k)
                case {SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.PS, SchedStrategy.LCFSPR, SchedStrategy.DPS, SchedStrategy.HOL}
                    if sum(Uchain(k,:))>1
                        Uchain(k,r) = min(1,sum(Uchain(k,:))) * Vchain(k,r) * STeff(k,r) * Xchain(r) / ((Vchain(k,:) .* STeff(k,:)) * Xchain(:));
                    end
            end
        end
    end
end

Rchain = Qchain./Tchain;
Xchain(~isfinite(Xchain))=0;
Uchain(~isfinite(Uchain))=0;
%Qchain(~isfinite(Qchain))=0;
Rchain(~isfinite(Rchain))=0;

Xchain(Nchain==0)=0;
Uchain(:,Nchain==0)=0;
%Qchain(:,Nchain==0)=0;
Rchain(:,Nchain==0)=0;
Tchain(:,Nchain==0)=0;

if isempty(sn.lldscaling) && isempty(sn.cdscaling) && isempty(sn.jdscaling)
    [Q,U,R,T,C,X] = sn_deaggregate_chain_results(sn, Lchain, [], STchain, Vchain, alpha, [], [], Rchain, Tchain, [], Xchain);
else
    [Q,U,R,T,C,X] = sn_deaggregate_chain_results(sn, Lchain, [], STchain, Vchain, alpha, [], Uchain, Rchain, Tchain, [], Xchain);
end

% Stations with limited class dependence report utilization as T*S/peak,
% where peak is the user-declared peak rate scaling per class
% (sn.cdscalingpeak), matching the T*S/c convention of ordinary multiserver
% stations.
if ~isempty(sn.cdscaling) && ~any(isinf(sn.njobs))
    Kcls = sn.nclasses; % U and rates are class-indexed; K here counts chains
    for ist=1:M
        if length(sn.cdscaling) >= ist && ~isempty(sn.cdscaling{ist})
            for k=1:Kcls
                bmax = sn.cdscalingpeak(ist,k);
                if isfinite(sn.rates(ist,k)) && sn.rates(ist,k) > 0 && bmax > 0
                    U(ist,k) = T(ist,k) / sn.rates(ist,k) / bmax;
                else
                    U(ist,k) = 0;
                end
            end
        end
    end
end

% Stations with limited joint dependence report utilization as T*S/peak in
% the same way, using the user-declared peak rate scaling sn.jdscalingpeak.
if ~isempty(sn.jdscaling) && ~any(isinf(sn.njobs))
    Kcls = sn.nclasses;
    for ist=1:M
        if length(sn.jdscaling) >= ist && ~isempty(sn.jdscaling{ist})
            for k=1:Kcls
                bmax = sn.jdscalingpeak(ist,k);
                if isfinite(sn.rates(ist,k)) && sn.rates(ist,k) > 0 && bmax > 0
                    U(ist,k) = T(ist,k) / sn.rates(ist,k) / bmax;
                else
                    U(ist,k) = 0;
                end
            end
        end
    end
end

% estimate normalizing constant for closed classes
ccl = isfinite(Nchain);
Nclosed = Nchain(ccl);
Xclosed = Xchain(ccl);
lG = - Nclosed(Xclosed>options.tol) * log(Xclosed(Xclosed>options.tol))'; % asymptotic approximation

% Residual (not totiter, which aggregates nested sweeps) decides convergence.
% The inner residual must be tested too: a chaotic orbit can exit with a small
% OUTER delta while the population-N sweep never met tol (lqn_bpmn layer 10);
% see _kb/06-solver-catalog.md (MVA section) for AMVA convergence flag-vs-count
converged = inner_resid <= tol && max(max(abs(Qchain-QchainOuter_1))) <= tol;
if converged
    LineConsole.step('AMVA converged after %d sweeps, residual %.3e within tolerance %.3e', ...
        totiter, inner_resid, tol);
else
    LineConsole.step('AMVA stopped after %d sweeps with residual %.3e above tolerance %.3e', ...
        totiter, inner_resid, tol);
end
end