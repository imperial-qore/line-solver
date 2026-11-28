function [Q,U,R,T,C,X,lG,runtime,totiter,actualmethod] = solver_mva_polling_analyzer(sn, options)
% [Q,U,R,T,C,X,LG,RUNTIME,ITER,ACTUALMETHOD] = SOLVER_MVA_POLLING_ANALYZER(QN, OPTIONS)

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

T0=tic;
Q = []; U = [];
R = []; T = [];
C = []; X = [];
totiter = 1;

method = options.method;

line_debug('MVA polling analyzer starting: method=%s, nclasses=%d', method, sn.nclasses);

source_ist = sn.nodeToStation(sn.nodetype == NodeType.Source);
queue_ind = find(sn.nodetype == NodeType.Queue); % nodeparam is indexed by node, not station
queue_ist = sn.nodeToStation(queue_ind);
lambda = sn.rates(source_ist,:)*sn.visits{source_ist}(sn.stationToStateful(queue_ist));
k = sn.nservers(queue_ist);
mu = sn.rates(queue_ist,:);
ca = sqrt(sn.scv(source_ist,:));
scvS = sn.scv(queue_ist,:);

% The station-time formulas of Takagi (1988) read only the arrival rate, the
% first two service moments and the switchover mean and variance, so they are
% passed as moments (see api/polling/private/polling_moments.m). Building MAPs
% instead would either fail on a law that has none (a Det switchover's
% getProcess is {t}) or replace it with a surrogate of the wrong variance.
%
% The server visits only the buffers whose class has an enabled service, as
% in State.pollingInfo; a disabled class is dropped from the cyclic order.
polled = find(~isnan(mu));
nP = numel(polled);
polling_type = NaN(1,sn.nclasses);
arv = cell(1,nP); svc = cell(1,nP); sw = cell(1,nP);
for jj=1:nP
    r = polled(jj);
    polling_type(r) = PollingType.toId(sn.nodeparam{queue_ind}{r}.pollingType);
    arv{jj} = lambda(r);
    svc{jj} = [1/mu(r), (1+scvS(r))/mu(r)^2];
    sw{jj} = switchoverLeg(sn.nodeparam{queue_ind}{r});
end

if strcmpi(method,'exact')
    ptype = polling_type(polled); % NaN at a disabled class would fail every test
    if all(ca(polled) == 1) && k==1 && (all(ptype == PollingType.EXHAUSTIVE) || all(ptype == PollingType.GATED))
        method = 'stationtime';
    else
        line_error('LINE:unsupported:Method', mfilename,'MVA exact method unavailable for this model.');
    end
end

switch method
    case {'default','stationtime'}
        if strcmpi(method, 'default')
            line_debug('Default method: using stationtime analysis for polling\n');
            % The station-time formulas assume Poisson arrivals; with any other
            % arrival law only the arrival rate is used, so warn rather than
            % silently return the Poisson answer. method='exact' refuses.
            if any(abs(ca(polled).^2 - 1) > 1e-8)
                line_warning(mfilename, ['The MVA polling analyzer assumes Poisson arrivals, but some ' ...
                    'classes have a non-exponential arrival process (SCV ~= 1). The result treats ' ...
                    'them as Poisson with the same rate; use SolverCTMC, SolverSSA or SolverLDES ' ...
                    'for an accurate solution.\n']);
            end
        end
        line_debug('Using stationtime method for polling analysis');
        npq = sn.nodeparam{queue_ind}{polled(1)};
        if isfield(npq,'pollingTable') && ~isempty(npq.pollingTable)
            % Polling table (supportsPolling admits it for exhaustive and
            % gated service only): exact buffer-occupancy solution, with the
            % legs read per table position.
            tab = npq.pollingTable;
            tabjj = zeros(1,numel(tab));
            swtab = cell(1,numel(tab));
            for t=1:numel(tab)
                tabjj(t) = find(polled == tab(t), 1);
                if isfield(npq,'pollingTableSwMoments') && ~isnan(npq.pollingTableSwMoments(t,1))
                    swtab{t} = npq.pollingTableSwMoments(t,:);
                    if swtab{t}(1) == 0
                        swtab{t} = [1/GlobalConstants.Immediate, 1/GlobalConstants.Immediate^2];
                    end
                else
                    swtab{t} = switchoverLeg(sn.nodeparam{queue_ind}{tab(t)});
                end
            end
            Wp = polling_qsys_table(arv,svc,swtab,tabjj,max(polling_type,[], 'omitnan'));
        else
        switch max(polling_type,[], 'omitnan') % supportsPolling guarantees one type
            case PollingType.EXHAUSTIVE
                Wp = polling_qsys_exhaustive(arv,svc,sw);
            case PollingType.GATED
                Wp = polling_qsys_gated(arv,svc,sw);
            case PollingType.GLIMITED
                % supportsPolling admits K=1 only, where G-limited and
                % 1-limited service coincide.
                Wp = polling_qsys_1limited(arv,svc,sw);
            case PollingType.KLIMITED
                K = round(sn.nodeparam{queue_ind}{polled(1)}.pollingPar);
                if K==1
                    Wp = polling_qsys_1limited(arv,svc,sw);
                else
                    % Fuhrmann's k-limited bound (Haverkort eq. 9.27)
                    Wp = polling_qsys_klimited(arv,svc,sw,K);
                end
            case PollingType.DECREMENTING
                Wp = polling_qsys_decrementing(arv,svc,sw);
            otherwise
                line_error('LINE:unsupported:SchedStrategy_POLLING', mfilename,'Unsupported polling type.');
        end
        end
    otherwise
        line_error('LINE:unsupported:SchedStrategy_POLLING', mfilename,'Unsupported polling solution method.');
end
W = zeros(1,sn.nclasses);
W(polled) = Wp;
actualmethod = 'stationtime';

R = zeros(1,sn.nclasses);
for r=polled(:)'
    R(r) = W(r) + 1/mu(r);
end

R(queue_ist,1:sn.nclasses) = R .*sn.visits{1}(sn.stationToStateful(queue_ist));
C(queue_ist,1:sn.nclasses) = R(1,:);
X(queue_ist,1:sn.nclasses) = lambda;
U(queue_ist,1:sn.nclasses) = lambda./mu/k;
T(source_ist,1:sn.nclasses) = lambda;
T(queue_ist,1:sn.nclasses) = lambda;
Q(queue_ist,1:sn.nclasses) = X(queue_ist,1:sn.nclasses) .* R(queue_ist,1:sn.nclasses);
lG = 0;
runtime=toc(T0);
end

function mv = switchoverLeg(np)
% MV = SWITCHOVERLEG(NP) - [mean, variance] of the switchover the server walks
% after leaving the buffer whose nodeparam is NP (Takagi's r_i). Queue
% refuses the pairwise (from,to) form at a polling queue, so this is the one
% leg out of the buffer. An undeclared or Immediate leg is
% charged as Immediate.getProcess(), the exponential of rate
% GlobalConstants.Immediate, because the station-time equations divide by the
% total switchover time and have no R = 0 limit in this form.
mv = [0, 0];
if isfield(np,'switchoverMoments') && ~isempty(np.switchoverMoments)
    mv = np.switchoverMoments(1,:);
end
if mv(1) == 0
    mv = [1/GlobalConstants.Immediate, 1/GlobalConstants.Immediate^2];
end
end
