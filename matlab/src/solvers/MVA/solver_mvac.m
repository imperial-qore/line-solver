function [Q,U,R,T,C,X,lG] = solver_mvac(sn,options)
% [Q,U,R,T,C,X,LG] = SOLVER_MVAC(SN,OPTIONS)
%
% Exact mean value analysis by chain (MVAC, Conway-de Souza e Silva-Lavenberg
% 1989) via pfqn_mvac. Closed product-form networks of single-server
% fixed-rate (SSFR) queues and infinite-server centers only.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2
    options = SolverMVA.defaultOptions;
end

[Lchain,STchain,Vchain,alpha,Nchain,~,refstatchain] = sn_get_demands_chain(sn);

nservers = sn.nservers;
sched = sn.sched;
M = sn.nstations;
K = sn.nchains;

% One predicate for the gate and the run: SolverMVA.supportsModelMethod asks
% the same question before the report offers 'mvac', so a listed row is a row
% that runs and a refusal reads the same either way.
[mvacOk, mvacReason] = SolverMVA.supportsMvac(sn, 'mvac');
if ~mvacOk
    line_error('LINE:unsupported:Structure', mfilename, mvacReason);
end
if any(isinf(Nchain))
    line_error('LINE:unsupported:OpenClass', mfilename, 'MVAC supports closed models only; use method ''exact'' for open/mixed networks.');
end

infSET =[]; % set of infinite server stations
qSET =[]; % set of single-server fixed-rate stations
for ist=1:M
    switch sched(ist)
        case SchedStrategy.EXT
            % no-op
        case SchedStrategy.INF
            infSET(1,end+1) = ist;
        case {SchedStrategy.PS, SchedStrategy.LCFSPR, SchedStrategy.FCFS, SchedStrategy.SIRO}
            qSET(1,end+1) = ist;
        otherwise
            line_error('LINE:unsupported:Scheduling', mfilename, sprintf('MVAC does not support %s scheduling.',SchedStrategy.toText(sched(ist))));
    end
end

Uchain = zeros(M,K); Tchain = zeros(M,K); C = zeros(1,K); Wchain = zeros(M,K); Qchain = zeros(M,K);

% Zero-population chains carry no work; solve on the active set and re-expand.
rset = setdiff(1:K,find(Nchain==0));

Lq = STchain(qSET,:).*Vchain(qSET,:);
Zq = STchain(infSET,:).*Vchain(infSET,:);
[Xr,Qr] = pfqn_mvac(Lq(:,rset), Nchain(rset), sum(Zq(:,rset),1));
Xchain = zeros(1,K); Xchain(rset) = Xr;
Qchain(qSET,rset) = Qr;
Qchain(infSET,:) = repmat(Xchain,numel(infSET),1) .* STchain(infSET,:) .* Vchain(infSET,:);
lG = NaN; % MVAC forms no normalizing constant

ccl = find(isfinite(Nchain));
for r=rset
    for k=infSET(:)'
        Wchain(k,r) = STchain(k,r);
    end
    for k=qSET(:)'
        if isinf(nservers(k)) % infinite server
            Wchain(k,r) = STchain(k,r);
        else
            if Vchain(k,r) == 0 || Xchain(r) == 0
                Wchain(k,r) = 0;
            else
                Wchain(k,r) = Qchain(k,r) / (Xchain(r) * Vchain(k,r));
            end
        end
    end
end

for r=rset
    if sum(Wchain(:,r)) == 0
        Xchain(r) = 0;
    else
        if isinf(Nchain(r))
            C(r) = Vchain(:,r)'*Wchain(:,r);
            % X(r) remains constant
        elseif Nchain(r)==0
            Xchain(r) = 0;
            C(r) = 0;
        else
            C(r) = Vchain(:,r)'*Wchain(:,r);
            Xchain(r) = Nchain(r) / C(r);
        end
    end
    
    for k=1:M
        Qchain(k,r) = Xchain(r) * Vchain(k,r) * Wchain(k,r);
        Tchain(k,r) = Xchain(r) * Vchain(k,r);
    end
end

for k=1:M
    for r=rset
        if isinf(nservers(k)) % infinite server
            Uchain(k,r) = Vchain(k,r)*STchain(k,r)*Xchain(r);
        else
            Uchain(k,r) = Vchain(k,r)*STchain(k,r)*Xchain(r)/nservers(k);
        end
    end
end

for k=1:M
    for r=1:K
        if Vchain(k,r)*STchain(k,r) > options.tol
            switch sched(k)
                case {SchedStrategy.FCFS,SchedStrategy.PS}
                    if sum(Uchain(k,:))>1+options.tol
                        Uchain(k,r) = min(1,sum(Uchain(k,:))) * Vchain(k,r)*STchain(k,r)*Xchain(r) / ((Vchain(k,:).*STchain(k,:))*Xchain(:));
                    end
            end
        end
    end
end

%Vsink = cellsum(sn.nodevisits);
%Vsink = Vsink(find(sn.nodetype==NodeType.Sink),:);
%for r=find(isinf(Nchain)) % open classes
    %Xchain(r) = Vsink(r) ./ STchain(refstatchain(r),r);
%end

Rchain = Qchain./Tchain;
Xchain(~isfinite(Xchain))=0;
Uchain(~isfinite(Uchain))=0;
Qchain(~isfinite(Qchain))=0;
Rchain(~isfinite(Rchain))=0;

Xchain(Nchain==0)=0;
Uchain(:,Nchain==0)=0;
Qchain(:,Nchain==0)=0;
Rchain(:,Nchain==0)=0;
Tchain(:,Nchain==0)=0;
Wchain(:,Nchain==0)=0;

[Q,U,R,T,C,X] = sn_deaggregate_chain_results(sn, Lchain, [], STchain, Vchain, alpha, [], [], Rchain, Tchain, [], Xchain);
end
