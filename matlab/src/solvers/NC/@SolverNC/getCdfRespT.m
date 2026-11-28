function RD = getCdfRespT(self, R)
% RD = GETCDFRESPT(R)

[served, RD] = LineBackend.serve(self, 'ncGetCdfRespT');
if served
    return
end

T0 = tic;
if nargin<2 || isempty(R) %~exist('R','var')
    R = self.getAvgRespTHandles;
end

config = self.getOptions.config;
if ~isfield(config,'algorithm')
	config.algorithm = 'exact';
end
RD = {};
sn = self.getStruct;
% Order-independent models take their own route: an open OI network has exact
% per-visit laws (solver_oi_open_cdfrespt, Gardner-Righter for nested
% collaborative pools); a closed or mixed one has no known response-time law,
% and the FCFS tagged-job passage below would silently treat its OI stations
% as something they are not.
if nc_is_oi_model(sn)
    if ~all(isinf(sn.njobs))
        line_error('LINE:unsupported:Analysis', mfilename, ['getCdfRespT has no exact law for a closed or mixed ' ...
            'network with order-independent stations; use SolverCTMC, SolverSSA or SolverLDES for this model.']);
    end
    RD = solver_oi_open_cdfrespt(sn, self.getOptions);
    self.setDistribResults(RD, toc(T0));
    return
end
% Every other open network takes the open product-form route: exact per-visit
% laws at FCFS and INF stations, and at single-server PS and LCFS-PR stations
% that no route feeds back to; anything outside product form is refused by
% name there. The tagged-job passage below is defined on a closed network.
if all(isinf(sn.njobs))
    RD = solver_nc_open_cdfrespt(sn, self.getOptions);
    self.setDistribResults(RD, toc(T0));
    return
end
[~,D,N,Z,~,S]= sn_get_product_form_params(sn);
fcfsNodes = find(sn.sched(sn.sched ~= SchedStrategy.INF) == SchedStrategy.FCFS);
fcfsNodeIds = find(sn.sched == SchedStrategy.FCFS);
delayNodeIds = find(sn.sched == SchedStrategy.INF);
if ~isempty(fcfsNodes)
    % The tagged-job passage time is defined on a CLOSED network: pfqn_stdf
    % conditions on a job circulating among a fixed population. Without this
    % gate an open class carried its infinite population into the quadrature
    % and MATLAB failed with the unspecific 'MATLAB:nonaninf' ("NaN and Inf not
    % allowed"), naming neither the model nor the requirement.
    if any(isinf(N))
        line_error('LINE:unsupported:OpenClass', mfilename, 'The tagged-job sojourn-time law is defined on a CLOSED network; this model has an open class. Use SolverFluid or SolverMAM for a response-time distribution with open classes.');
    end
    % THREE index spaces meet here and mixing them is a crash, not a wrong
    % number. sn.rates is indexed by STATION, so the horizon uses fcfsNodeIds.
    % fcfsNodes is relative to the NON-DELAY stations and is what pfqn_stdf
    % indexes L(k,:), S(k) and rates(k,:) with, D having one row per Queue
    % node. The rates passed below must therefore be in the NON-DELAY space
    % too: slicing sn.sched==FCFS gives one row per FCFS station instead, and
    % the two coincide only when every non-delay station is FCFS. On
    % Delay+PS+FCFS that made fcfsNodes=2 index a 1-row matrix and pfqn_stdf
    % died with "Index in position 1 exceeds array bounds".
    % T is the time scale of a sojourn (sum(N) mean services at the slowest
    % FCFS station; a Delay's own mean when longer, since its CDF uses the same
    % grid). The grid spans two decades below T to one above it: the former
    % logspace(0,2*log10(T)) started at t=1 whatever the scale, so a fast system
    % was already at CDF~1 on its first point, and for T<1 it ran DOWN to T^2.
    T = max(sum(N) * mean(1./sn.rates(fcfsNodeIds,:), 2, 'omitnan'));
    if ~isempty(delayNodeIds)
        T = max([T; max(1./sn.rates(delayNodeIds,:), [], 2)]);
    end
    tset = logspace(log10(T)-2, log10(T)+1, 100);
    rates = sn.rates(sn.sched ~= SchedStrategy.INF,:);
    switch config.algorithm
        case 'exact'
            RDout = pfqn_stdf(D,N,Z,S,fcfsNodes,rates,tset);
        case 'rd'
            RDout = pfqn_stdf_heur(D,N,Z,S,fcfsNodes,rates,tset);
    end
    % RDout rows are in the NON-DELAY space (pfqn_stdf fills row fcfsNodes(x)),
    % while RD rows are in the STATION space. Walk the two lists together:
    % iterating over size(RDout,1) and indexing fcfsNodeIds with that counter
    % mixes the spaces again and overruns as soon as some non-delay station is
    % not FCFS, which is the same Delay+PS+FCFS model as above.
    for idx=1:length(fcfsNodes)
        for j=1:size(RDout,2)
            RD{fcfsNodeIds(idx),j} = real(RDout{fcfsNodes(idx),j}); % drop complex round-offs
        end
    end
    for i=1:length(delayNodeIds)
        for j=1:size(RDout,2)
            RD{delayNodeIds(i),j} = [map_cdf(sn.proc{delayNodeIds(i)}{j}, tset(:))' tset(:)];
        end
    end
    runtime = toc(T0);
    self.setDistribResults(RD, runtime);
else
    line_warning(mfilename, 'getCdfRespT applies only to FCFS nodes.\n');
    return
end
end