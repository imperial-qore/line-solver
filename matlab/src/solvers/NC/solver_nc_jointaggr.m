function [Pr,G,lG,runtime] = solver_nc_jointaggr(sn, options)
% [PR,G,LG,RUNTIME] = SOLVER_NC_JOINTAGGR(QN, OPTIONS)
%
% LG is the LOG normalizing constant, returned in the same slot as in
% solver_nc_joint so that the two callers can be written alike. It is what the
% analyzer computes; G = exp(LG) is the derived value and underflows first.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

Tstart = tic;

V = cellsum(sn.visits);
M = sn.nstations;    %number of stations
C = sn.nchains;
Nchain = zeros(1,C);

for c=1:C
    inchain = sn.inchain{c};
    Nchain(c) = sum(sn.njobs(inchain));
end

% transform everything into a LD model
nservers = sn.nservers;
mu = ones(M,sum(Nchain));
for ist=1:M
    if isinf(nservers(ist)) % infinite server
        mu(ist,1:sum(Nchain)) = 1:sum(Nchain);
    else
        mu(ist,1:sum(Nchain)) = min(1:sum(Nchain), nservers(ist)*ones(1,sum(Nchain)));
    end
end
% a load-dependent station scales its rate by lldscaling(n) on top of the server count (see solver_nc_marg)
if isfield(sn,'lldscaling') && ~isempty(sn.lldscaling)
    Nt = sum(Nchain);
    for ist=1:M
        lld = sn.lldscaling(ist,:);
        lld = [lld, repmat(lld(end), 1, max(0, Nt-numel(lld)))];
        mu(ist,1:Nt) = mu(ist,1:Nt) .* lld(1:Nt);
    end
end
state = sn.state;

switch options.method
    case 'exact'
        Tstart = tic;
        [Lchain,~,~,~,Nchain] = sn_get_demands_chain(sn);
        lG = pfqn_ncld(Lchain, Nchain, 0*Nchain, mu);
        ST = 1 ./ sn.rates;
        ST(isnan(ST))=0;
    otherwise
        % The approximate solve supplies the EFFECTIVE service times (the FCFS
        % non-exponential correction); the constant is then taken on the same
        % load-dependent lattice mu as the per-station numerators below. Using
        % solver_nc's own lG instead mixed two normalizations: its constant is
        % the Seidmann surrogate at a multiserver station and ignores
        % lldscaling, while the numerators use mu(n) = min(n,c)*lld(n), so the
        % probabilities did not sum to one. Measured against SolverCTMC on
        % Delay -> PS -> PS(c=2), N=3: P(1,1,1) = 0.16518 exact, 0.15060 before;
        % with lldscaling [1 1.7 2.2 2.5] at the last queue 0.15697 against 0.10668.
        [~,~,~,~,~,~,~,ST] = solver_nc(sn, options);
        snEff = sn;
        rEff = 1 ./ ST;
        rEff(~isfinite(rEff)) = sn.rates(~isfinite(rEff));
        snEff.rates = rEff;
        [Lchain,~,~,~,Nchain] = sn_get_demands_chain(snEff);
        lG = pfqn_ncld(Lchain, Nchain, 0*Nchain, mu);
end
G = exp(lG);

lPr = 0;
for ist=1:M
    isf = sn.stationToStateful(ist);
    [~,nivec] = State.toMarginal(sn, ist, state{isf});
    nivec = unique(nivec,'rows');
    nivec_chain = nivec * sn.chains';
    if any(nivec_chain>0)
        lF_i = pfqn_ncld(ST(ist,:).*V(ist,:), nivec, 0*nivec, mu(ist,:), options);
        lPr = lPr + lF_i ;
    end
end
lPr = lPr - lG;
Pr = exp(lPr);

runtime = toc(Tstart);
return
end

