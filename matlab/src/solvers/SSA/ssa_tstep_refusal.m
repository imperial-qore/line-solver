function [ok, reason] = ssa_tstep_refusal(sn)
% [OK, REASON] = SSA_TSTEP_REFUSAL(SN)
%
% Structural rules of the SSA 'tstep' method that SSA_TSTEP_FEATURE_SET cannot
% express. The method keeps only the per-(station, class) job counts, so:
%   - an FCFS or SIRO station must serve at most one class: with two or more,
%     which jobs are in service depends on the arrival order (FCFS) or on past
%     draws (SIRO), and neither is a function of the counts;
%   - every visited (station, class) pair needs a finite positive rate, and
%     every station other than a Delay needs a finite server count.
% PS stations may serve any number of classes (the per-class departure
% probability uses the frozen PS share mu_r*min(n,c)/n over the step).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ok = true;
reason = '';
M = sn.nstations;
K = sn.nclasses;
[~, Vst] = sn_rt_stations(sn);
for ist = 1:M
    ind = sn.stationToNode(ist);
    if sn.nodetype(ind) == NodeType.Source
        continue
    end
    active = find(Vst(ist,:) > 0);
    % the engine knows Delay, PS, FCFS and SIRO only; refuse the rest here too,
    % so a direct call that skipped the featset gate cannot misread them
    if ~any(sn.sched(ist) == [SchedStrategy.INF, SchedStrategy.PS, SchedStrategy.FCFS, SchedStrategy.SIRO])
        ok = false;
        reason = sprintf('The ''tstep'' method supports INF, PS, FCFS and SIRO stations only; station %s uses %s.', ...
            sn.nodenames{ind}, SchedStrategy.toText(sn.sched(ist)));
        return
    end
    for r = active
        if ~isempty(sn.phases) && sn.phases(ist, r) > 1
            ok = false;
            reason = sprintf(['The ''tstep'' method needs exponential service; station %s, ' ...
                'class %s has a %d-phase distribution.'], sn.nodenames{ind}, sn.classnames{r}, sn.phases(ist, r));
            return
        end
        rate = sn.rates(ist, r);
        if ~(isfinite(rate) && rate > 0)
            ok = false;
            reason = sprintf(['The ''tstep'' method needs a finite positive exponential rate ' ...
                'for every visited station and class; station %s, class %s has %g.'], ...
                sn.nodenames{ind}, sn.classnames{r}, rate);
            return
        end
    end
    switch sn.sched(ist)
        case {SchedStrategy.FCFS, SchedStrategy.SIRO}
            if numel(active) > 1
                ok = false;
                reason = sprintf(['The ''tstep'' method keeps per-class job counts only, so a %s ' ...
                    'station must serve a single class; station %s serves %d classes. ' ...
                    'Use PS or another SSA method.'], SchedStrategy.toText(sn.sched(ist)), ...
                    sn.nodenames{ind}, numel(active));
                return
            end
            if ~isfinite(sn.nservers(ist))
                ok = false;
                reason = sprintf('The ''tstep'' method needs a finite server count at station %s.', sn.nodenames{ind});
                return
            end
        case SchedStrategy.PS
            if ~isfinite(sn.nservers(ist))
                ok = false;
                reason = sprintf('The ''tstep'' method needs a finite server count at station %s.', sn.nodenames{ind});
                return
            end
    end
end
end
