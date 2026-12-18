function reason = ba_spnlp_refusal(sn, method)
% REASON = BA_SPNLP_REFUSAL(SN, METHOD)
%
% The structural premises of the 'spnlp' family, in one place: the reason the
% resolved METHOD cannot bound the net SN, or '' when it can. Empty for every
% name outside the family.
%
% ONE PREDICATE, TWO CALLERS. solver_ba_spnlp_analyzer asks it before building
% the polytope and raises what it returns; BA_METHOD_REFUSAL asks it so that
% supportsModelMethod, findSolver and listValidMethods report the same
% sentence. Until it existed the mode rules lived in SPN_LPBND alone, so on a
% net with an Erlang mode model.help called 'spnlp2.upper' runnable and the run
% raised; and with no rule at all a queueing network answered
% supportsModelMethod('spnlp2.upper') with yes.
%
% THE RULES ARE SPN_LPBND'S OWN, restated over sn.nodeparam so that a
% predicate can answer them without assembling an LP: the model must hold
% Transition and Place nodes; a Place must not carry an embedded queue (the
% relaxation has one variable per (place, class) marking and no notion of a
% local queue); and every firing mode must be timed with a finite constant
% rate -- an IMMEDIATE mode and a marking-dependent rate (setFiringRateDependence)
% are each refused by name, as is a firing law that is not phase-type at all. A
% MULTI-SERVER mode is expanded into K single-server copies (the reference's
% Section 7 K-fold transitions), which needs a finite bound on its enabling
% degree and an exponential firing time: an infinite-server mode whose input
% levels no P-invariant bounds, and a multi-server phase-type mode, are refused. A PHASE-TYPE law with more than one phase is where the
% two variants part: the operational pair 'spnlp1.*' reads only its mean and
% admits it as it is; the Markovian pair 'spnlp2.upper'/'spnlp2.lower' expands
% it into the state machine of its phases (the reference's Section 7), which
% LINE's restart-on-disable semantics matches only when no other mode can
% disable it before it fires, so a phase-type mode that another mode can
% disable (by removing tokens from one of its input levels or adding tokens to
% one of its inhibitor levels) is refused there. SPN_LPBND keeps its own copies
% of these tests as the library's guard; the sentences here are the same ones
% it raises.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

reason = '';
switch method
    case {'spnlp2.upper','spnlp2.lower'}
        markovian = true;
    case {'spnlp1.upper','spnlp1.lower'}
        markovian = false;
    otherwise
        return
end

if ~any(sn.nodetype == NodeType.Transition)
    reason = sprintf(['Method ''%s'' bounds a stochastic Petri net; this model has no ' ...
        'Transition node. Use the queueing-network bound families, or SolverMVA/SolverNC.'], ...
        method);
    return
end
places = find(sn.nodetype == NodeType.Place);
if isempty(places)
    reason = sprintf('Method ''%s'' cannot bound this net: the model holds no Place node.', method);
    return
end
for pp = places(:)'
    ist = sn.nodeToStation(pp);
    if ist >= 1 && sn.sched(ist) ~= SchedStrategy.INF
        reason = sprintf(['Method ''%s'' does not support queueing places: place %s serves under ' ...
            '%s, and the relaxation carries one variable per (place, class) marking with no ' ...
            'notion of an embedded queue.'], method, sn.nodenames{pp}, ...
            SchedStrategy.toText(sn.sched(ist)));
        return
    end
end

nmodes = 0;
R = sn.nclasses;
L = numel(places) * R;
PI = zeros(0, L); NET = zeros(0, L); ETA = zeros(0, L);
nphs = zeros(1, 0); srvs = zeros(1, 0); who = zeros(2, 0);
transitions = find(sn.nodetype == NodeType.Transition);
for ind = transitions(:)'
    param = sn.nodeparam{ind};
    if ~isstruct(param) || ~isfield(param,'nmodes')
        continue
    end
    for m = 1:param.nmodes
        nmodes = nmodes + 1;
        if isfield(param,'timing') && numel(param.timing) >= m && ...
                param.timing(m) == TimingStrategy.IMMEDIATE
            reason = sprintf(['Method ''%s'' cannot bound this net: mode %d of node %d is ' ...
                'IMMEDIATE; the moment relaxation is written for a net whose transitions all ' ...
                'have finite rates, so vanishing states must be eliminated first.'], method, m, ind);
            return
        end
        if isfield(param,'firingdep') && numel(param.firingdep) >= m && ~isempty(param.firingdep{m})
            reason = sprintf(['Method ''%s'' cannot bound this net: mode %d of node %d has a ' ...
                'marking-dependent firing rate; the uniformization step needs one rate per mode.'], ...
                method, m, ind);
            return
        end
        servers = 1;
        if isfield(param,'nmodeservers') && numel(param.nmodeservers) >= m
            servers = param.nmodeservers(m);
        end
        proc = [];
        if isfield(param,'firingproc') && numel(param.firingproc) >= m
            proc = param.firingproc{m};
        end
        if ~iscell(proc) || numel(proc) < 2 || ~isnumeric(proc{1}) || ~ismatrix(proc{1}) || ...
                size(proc{1},1) ~= size(proc{1},2)
            reason = sprintf(['Method ''%s'' cannot bound this net: mode %d of node %d has a ' ...
                'firing law that is not phase-type, so neither the Markovian nor the operational ' ...
                'bound can read a mean firing rate from it. Use a phase-type law, or an exact ' ...
                'solver.'], method, m, ind);
            return
        end
        D0 = full(proc{1}); D1 = full(proc{2});
        nph = size(D0,1);
        if servers ~= 1 && nph > 1
            reason = sprintf(['Method ''%s'' cannot bound this net: mode %d of node %d has %g ' ...
                'servers and a phase-type firing time; the K-fold expansion is written for ' ...
                'exponential servers, and the state-machine expansion for a single server.'], ...
                method, m, ind, servers);
            return
        end
        if nph == 1
            rate = D1(1);
        else
            pv = [];
            if isfield(param,'firingpie') && numel(param.firingpie) >= m
                pv = param.firingpie{m};
            end
            if isempty(pv), pv = [1, zeros(1, nph-1)]; end
            pv = pv(:)' / sum(pv);
            rate = 1 / (pv * ((-D0) \ ones(nph,1)));
        end
        if ~(rate > 0) || ~isfinite(rate)
            reason = sprintf(['Method ''%s'' cannot bound this net: mode %d of node %d has mean ' ...
                'firing rate %g; a bound needs a finite positive one.'], method, m, ind, rate);
            return
        end
        pin = i_arcvec(param, 'enabling', m, places, R, sn.nnodes, 0);
        PI(end+1,:) = pin; %#ok<AGROW>
        NET(end+1,:) = i_arcvec(param, 'firing', m, places, R, sn.nnodes, 0) - pin; %#ok<AGROW>
        ETA(end+1,:) = i_arcvec(param, 'inhibiting', m, places, R, sn.nnodes, Inf); %#ok<AGROW>
        nphs(end+1) = nph; %#ok<AGROW>
        srvs(end+1) = servers; %#ok<AGROW>
        who(:,end+1) = [m; ind]; %#ok<AGROW>
    end
end
if nmodes == 0
    reason = sprintf('Method ''%s'' cannot bound this net: the net has no firing mode.', method);
    return
end
% The K-fold expansion of an infinite-server mode needs a finite bound on its
% enabling degree, read off the P-invariants as in SPN_LPBND (a level is bounded
% exactly when some invariant covers it, whatever the initial marking).
if any(isinf(srvs))
    inv = spn_sinvariants(sn, zeros(1, L));
    covered = false(1, L);
    if ~isempty(inv.S), covered = any(inv.S > 0, 1); end
    for e = find(isinf(srvs))
        if any(PI(e,:) > 0) && ~any(covered(PI(e,:) > 0)) || ~any(PI(e,:) > 0)
            reason = sprintf(['Method ''%s'' cannot bound this net: mode %d of node %d has ' ...
                'infinitely many servers and no finite bound on its enabling degree; the ' ...
                'K-fold expansion needs bounded markings.'], method, who(1,e), who(2,e));
            return
        end
    end
end
% The Markovian side's state-machine expansion of a phase-type mode, as in
% SPN_LPBND's I_EXPAND: exact only for a mode no other mode can disable.
if markovian
    E = size(PI, 1);
    for e = find(nphs > 1)
        others = [1:e-1, e+1:E];
        for l = 1:L
            if (PI(e,l) > 0 && any(NET(others,l) < 0)) || ...
                    (isfinite(ETA(e,l)) && any(NET(others,l) > 0))
                reason = sprintf(['Method ''%s'' cannot bound this net: mode %d of node %d has ' ...
                    'a phase-type firing time and another mode can disable it before it fires; ' ...
                    'LINE restarts a disabled firing, while the state-machine expansion of the ' ...
                    'Markovian relaxation keeps its phase. Use ''spnlp1.upper''/''spnlp1.lower'', ' ...
                    'which need only the mean.'], method, who(1,e), who(2,e));
                return
            end
        end
    end
end
end

% -------------------------------------------------------------------------
function v = i_arcvec(param, field, m, places, R, nnodes, fillval)
% One mode's arc as a 1 x (P*R) place-major level vector, as SPN_LPBND's
% I_ARCVEC reads it: FILLVAL is 0 for enabling and firing and Inf for
% inhibiting, where Inf means "no arc".
P = numel(places);
v = fillval * ones(1, P * R);
if ~isfield(param, field) || numel(param.(field)) < m || isempty(param.(field){m})
    return
end
mat = reshape(param.(field){m}, nnodes, R);
for pp = 1:P
    for k = 1:R
        x = mat(places(pp), k);
        if isfinite(fillval) && fillval == 0, x = max(0, x); end
        v((pp - 1) * R + k) = x;
    end
end
end
