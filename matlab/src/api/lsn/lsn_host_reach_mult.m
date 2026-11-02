function m = lsn_host_reach_mult(lsn, idx)
% M = LSN_HOST_REACH_MULT(LSN, IDX) Servers of the host of element IDX that its work can reach.
%
% The divisor of every LQN Util column (SolverLN, SolverLQNS, SolverLDES):
% lsn.maxmult capped by the declared multiplicity, and 1 at an infinite
% server, whose stored multiplicity is finite but meaningless, or where the
% element has no host. IDX is a 1-based absolute element index.
m = 1;
cur = idx;
for hops = 0:lsn.nidx
    if cur < 1 || cur > lsn.nidx
        return
    end
    if lsn.type(cur) == LayeredNetworkElement.HOST
        if cur <= numel(lsn.sched) && lsn.sched(cur) == SchedStrategy.INF
            return
        end
        h = lsn.mult(cur);
        if isfield(lsn, 'maxmult') && cur <= numel(lsn.maxmult) && lsn.maxmult(cur) > 0 && lsn.maxmult(cur) < h
            h = lsn.maxmult(cur);
        end
        if h > 0 && isfinite(h) && h < GlobalConstants.MaxInt
            m = h;
        end
        return
    end
    if cur > numel(lsn.parent) || lsn.parent(cur) < 1 || lsn.parent(cur) == cur
        return
    end
    cur = lsn.parent(cur);
end
end
