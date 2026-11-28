function [QN, RN, CN, marked] = fluid_mark_overloaded(sn, QN, UN, RN, TN, AN, CN)
% FLUID_MARK_OVERLOADED Report an overloaded open station as non-stationary.
%
% [QN, RN, CN, MARKED] = FLUID_MARK_OVERLOADED(SN, QN, UN, RN, TN, AN, CN)
%
% A steady-state fluid solve integrates the drift to a finite horizon. At an
% open station whose offered load exceeds its capacity there is no fixed point
% to reach: the queue grows for as long as the integration runs, so the value at
% the end of the horizon is a property of the horizon (and of the ODE solver's
% step control), not of the model. It used to be reported as the mean, and the
% four codebases reported four different horizons.
%
% The test is the solve's own flow balance, read after the fact: a finite-server
% station that is saturated (total utilization within CoarseTol of 1) and at
% which an OPEN class departs more slowly than it arrives is not stationary.
% Such a station-class entry gets QLen = RespT = Inf, the marker SolverMVA and
% SolverNC use for an unstable open station, and the system response time of
% its chain follows. Util (1) and Tput (the saturated departure rate) are the
% two quantities the horizon does not move, and are left as computed.
%
% Reading the balance rather than the traffic equations is deliberate: a station
% downstream of a saturated one is fed at the saturated station's departure
% rate, not at the rate the traffic equations assign it, and may well be stable.

M = sn.nstations;
K = sn.nclasses;
marked = false(M, K);
if isempty(QN) || isempty(TN) || isempty(AN)
    return
end
tol = GlobalConstants.CoarseTol;
for ist = 1:M
    ind = sn.stationToNode(ist);
    if sn.nodetype(ind) == NodeType.Source || isinf(sn.nservers(ist))
        continue
    end
    if sum(UN(ist, :), 'omitnan') < 1 - tol
        continue
    end
    for r = 1:K
        if ~isinf(sn.njobs(r))
            continue
        end
        if AN(ist, r) > 0 && TN(ist, r) < AN(ist, r) * (1 - tol)
            marked(ist, r) = true;
            QN(ist, r) = Inf;
            RN(ist, r) = Inf;
            if numel(CN) == K
                CN(r) = Inf;
            else
                c = find(sn.chains(:, r), 1);
                if ~isempty(c) && c <= numel(CN)
                    CN(c) = Inf;
                end
            end
        end
    end
end
end
